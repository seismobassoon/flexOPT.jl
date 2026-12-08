# dev/paleoCMT/lib/paleoData.jl
#
# Event description (TOML), digitised traces, instruments, zero-phase filters and
# ak135 travel times.  Pure Julia + stdlib (TOML, Printf, LinearAlgebra): no FFT package.

using TOML, Printf, LinearAlgebra

# ---------------------------------------------------------------------------
# ak135 travel times, source depth 15 km (TauP), for the window predictions
# ---------------------------------------------------------------------------
const TT_DELTA = collect(28.0:0.5:61.5)
const TT_P = [350.21, 354.67, 359.12, 363.55, 367.97, 372.39, 376.81, 381.21, 385.61, 390.00, 394.37, 398.74, 403.09, 407.42, 411.74, 416.05, 420.34, 424.61, 428.87, 433.11, 437.34, 441.55, 445.74, 449.92, 454.08, 458.23, 462.35, 466.46, 470.55, 474.63, 478.69, 482.73, 486.75, 490.76, 494.74, 498.71, 502.66, 506.60, 510.51, 514.41, 518.29, 522.15, 525.99, 529.81, 533.62, 537.41, 541.18, 544.93, 548.66, 552.37, 556.07, 559.75, 563.41, 567.05, 570.68, 574.28, 577.87, 581.44, 584.99, 588.52, 592.03, 595.53, 599.00, 602.46, 605.90, 609.33, 612.73, 616.12]
const TT_S = [633.90, 641.77, 649.64, 657.49, 665.35, 673.19, 681.02, 688.84, 696.64, 704.44, 712.22, 719.98, 727.72, 735.45, 743.15, 750.84, 758.50, 766.15, 773.78, 781.38, 788.97, 796.53, 804.07, 811.59, 819.08, 826.55, 834.00, 841.43, 848.83, 856.21, 863.56, 870.89, 878.19, 885.47, 892.72, 899.95, 907.15, 914.33, 921.48, 928.60, 935.70, 942.77, 949.81, 956.83, 963.81, 970.78, 977.71, 984.62, 991.50, 998.35, 1005.18, 1011.98, 1018.75, 1025.50, 1032.22, 1038.91, 1045.58, 1052.21, 1058.82, 1065.41, 1071.96, 1078.48, 1084.98, 1091.45, 1097.89, 1104.31, 1110.70, 1117.06]

"Linear interpolation (clamped at the ends)."
function interp1(x::AbstractVector, xs::AbstractVector, ys::AbstractVector)
    out = similar(x, Float64)
    for (i, xi) in enumerate(x)
        if xi <= xs[1]
            out[i] = ys[1]
        elseif xi >= xs[end]
            out[i] = ys[end]
        else
            j = searchsortedlast(xs, xi)
            w = (xi - xs[j]) / (xs[j+1] - xs[j])
            out[i] = (1 - w) * ys[j] + w * ys[j+1]
        end
    end
    return out
end
interp1(x::Real, xs, ys) = interp1([x], xs, ys)[1]

"ak135 travel time (s) of `phase` (\"P\" or \"S\") at Δ (degrees), source at 15 km."
travelTime(phase::AbstractString, Δ) = interp1(Δ, TT_DELTA, phase == "P" ? TT_P : TT_S)

"Epicentral distance and azimuth source→station (degrees)."
function distAz(la1, lo1, la2, lo2)
    a1, o1, a2, o2 = deg2rad.((la1, lo1, la2, lo2))
    Δ = acos(clamp(sin(a1) * sin(a2) + cos(a1) * cos(a2) * cos(o2 - o1), -1, 1))
    az = atan(sin(o2 - o1) * cos(a2), cos(a1) * sin(a2) - sin(a1) * cos(a2) * cos(o2 - o1))
    return rad2deg(Δ), mod(rad2deg(az), 360)
end

# ---------------------------------------------------------------------------
# zero-phase Butterworth band-pass (biquads, forward-backward): same filter on data and synthetics
# ---------------------------------------------------------------------------
function _biquad(kind::Symbol, fc, dt)
    K = tan(π * fc * dt); q = 1 / sqrt(2); n = 1 / (1 + K / q + K^2)
    if kind === :low
        b = (K^2 * n, 2K^2 * n, K^2 * n)
    else
        b = (n, -2n, n)
    end
    a = (2 * (K^2 - 1) * n, (1 - K / q + K^2) * n)
    return b, a
end
function _filt(b, a, x)
    y = similar(x); x1 = x2 = y1 = y2 = 0.0
    for i in eachindex(x)
        yi = b[1] * x[i] + b[2] * x1 + b[3] * x2 - a[1] * y1 - a[2] * y2
        x2 = x1; x1 = x[i]; y2 = y1; y1 = yi; y[i] = yi
    end
    return y
end
"Zero-phase band-pass fmin–fmax (Hz): 2nd-order high- and low-pass, applied forward and backward."
function bandpass(x::AbstractVector, dt; fmin, fmax)
    n = length(x); p = min(n - 1, round(Int, 2 / (fmin * dt)))
    xm = x .- sum(x) / n
    xp = vcat(reverse(xm[2:p+1]), xm, reverse(xm[end-p:end-1]))      # reflection padding
    for (kind, fc) in ((:high, fmin), (:low, fmax))
        b, a = _biquad(kind, fc, dt)
        xp = reverse(_filt(b, a, reverse(_filt(b, a, xp))))
    end
    return xp[p+1:p+n]
end

# ---------------------------------------------------------------------------
# instruments
# ---------------------------------------------------------------------------
"Damping constant h from the Wiechert damping ratio ε (ratio of successive swings)."
hFromEpsilon(ε) = log(ε) / sqrt(π^2 + log(ε)^2)

"Mechanical pendulum: pen displacement / ground displacement at angular frequency ω (V = magnification)."
pendulumResponse(ω, T0, h, V) = V * (-ω^2) / ((2π / T0)^2 - ω^2 + 2im * h * (2π / T0) * ω)

# ---------------------------------------------------------------------------
# traces
# ---------------------------------------------------------------------------
"""
One digitised trace.  `t` (s) and `x` are uniformly sampled; `units` is "mm" (amplitude on the
paper, usable for the moment), "px" or "rel" (shape only).  Timing: the scans carry no absolute
time, so the phase `phase` is assumed `phaseOffset` s after the first sample and a free shift of
±`lag` s is searched.
"""
Base.@kwdef struct PaleoTrace
    name::String
    station::String
    lat::Float64
    lon::Float64
    comp::Symbol                 # :Z, :N, :E
    t::Vector{Float64}
    x::Vector{Float64}           # raw (detrended) samples, data units
    units::String
    scale::Float64 = 1.0         # data units -> mm on the paper (for units = "px")
    T0::Float64
    h::Float64
    V::Float64
    phase::String
    phaseOffset::Float64
    lag::Float64
    weight::Float64 = 1.0
    polarityFree::Bool = false
end

"Read a CSV of numbers (comment lines with '#', a header line allowed, empty field = NaN)."
function readNumericCSV(file)
    rows = Vector{Vector{Float64}}()
    for ln in eachline(file)
        s = strip(ln)
        (isempty(s) || startswith(s, "#")) && continue
        f = split(s, ',')
        v = [isempty(strip(q)) ? NaN : something(tryparse(Float64, strip(q)), NaN) for q in f]
        all(isnan, v) && continue                     # header
        push!(rows, v)
    end
    return permutedims(hcat(rows...))
end

"Resample (t, x) on a uniform grid of step dt, skipping NaN gaps (they are filled linearly, then flagged)."
function uniform(t, x; dt=1.0)
    ok = .!isnan.(x)
    tt = collect(t[findfirst(ok)]:dt:t[findlast(ok)])
    return tt, interp1(tt, t[ok], x[ok])
end

"""
    loadTrace(spec, dataDir; stations) -> PaleoTrace

`spec` is one [[trace]] table of the event TOML.  Formats:
  "t_amp"       : columns t_s, amp (Schlupp & Cisternas extractions)
  "x_y_base"    : columns x_px, y_px, baseline_px (scan tracks); time = (x - x0) * 60 / px_per_min,
                  amplitude = -(y - baseline) (up positive), optional x range [xmin, xmax]
"""
function loadTrace(spec, dataDir; stations)
    st = stations[spec["station"]]
    A = readNumericCSV(joinpath(dataDir, spec["file"]))
    fmt = get(spec, "format", "t_amp")
    if fmt == "t_amp"
        t, x = A[:, 1], A[:, 2]
    elseif fmt == "x_y_base"
        xr = get(spec, "x_range", [-Inf, Inf])
        m = (A[:, 1] .>= xr[1]) .& (A[:, 1] .<= xr[2])
        x0 = get(spec, "x0", A[findfirst(m), 1])
        t = (A[m, 1] .- x0) .* 60 ./ spec["px_per_min"]
        x = -(A[m, 2] .- A[m, 3])
    else
        error("unknown trace format $fmt")
    end
    tt, xx = uniform(t, x; dt=1.0)
    xx .-= sum(xx) / length(xx)
    inst = spec["instrument"]
    h = haskey(inst, "h") ? inst["h"] : hFromEpsilon(inst["epsilon"])
    return PaleoTrace(name=spec["name"], station=spec["station"], lat=st["lat"], lon=st["lon"],
                      comp=Symbol(spec["comp"]), t=tt, x=xx, units=spec["units"],
                      scale=get(spec, "mm_per_unit", 1.0), T0=inst["T0"], h=h, V=get(inst, "V", 1.0),
                      phase=spec["phase"], phaseOffset=spec["phase_offset"], lag=get(spec, "lag", 150.0),
                      weight=get(spec, "weight", 1.0), polarityFree=get(spec, "polarity_free", false))
end

"Read the event file: (cfg, traces)."
function loadEvent(file; dataDir=nothing)
    cfg = TOML.parsefile(file)
    dd = something(dataDir, get(ENV, "PALEO_DIR", expanduser(cfg["paths"]["data_dir"])))
    trs = PaleoTrace[]
    for spec in cfg["trace"]
        get(spec, "use", true) || continue
        f = joinpath(dd, spec["file"])
        if !isfile(f)
            @warn "missing data file, trace skipped" f
            continue
        end
        push!(trs, loadTrace(spec, dd; stations=cfg["station"]))
    end
    return cfg, trs, dd
end
