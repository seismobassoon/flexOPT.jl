# dev/new_Paul_models/opt5_theory_times.jl -- arrival times of OPT5 PREM synthetics against PREM ray theory
# (τ–p of dev/raytheory: in a disk with v(r) the rays and their times are those of the sphere's great-circle plane).
# The source pulse delay (moment-rate Gaussian centred at 1.5 × period) is removed by measuring DIFFERENTIAL times:
# the phase window at Δ is cross-correlated with the same phase at Δref and compared with T(Δ) − T(Δref).
# Also reports an absolute check: the cross-correlation lag of the phase window with the source moment rate placed at T.
#   julia --project=. dev/new_Paul_models/opt5_theory_times.jl [file.jld2 ...]   (default: every opt5_PREM_north run)
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
import Pkg; Pkg.activate(flexopt_root; io = devnull)
using JLD2, Printf
include(joinpath(flexopt_root, "dev", "raytheory", "lib", "rayTheory.jl"))
prem = readDSMModel(joinpath(flexopt_root, "dataInput", "model", "earth", "PREM.psv.model"))
dir = joinpath(flexopt_root, "data", "dev", "new_Paul_models")
files = isempty(ARGS) ? [joinpath(dir, f) for f in readdir(dir) if startswith(f, "opt5_PREM_north_")] : ARGS
const period = 30.0
gauss(t) = exp(-((t - 1.5period) / (period / π))^2)          # moment rate of momentFunction (erf step)
function xcorr(a, b, dt, maxlag)                               # lag of b relative to a (>0: b late)
    nL = round(Int, maxlag / dt); best = -Inf; bl = 0
    for l in -nL:nL
        s = 0.0
        for i in eachindex(a); j = i + l; 1 <= j <= length(b) && (s += a[i] * b[j]); end
        s > best && (best = s; bl = l)
    end
    return bl * dt, best / sqrt(sum(abs2, a) * sum(abs2, b))
end
# absolute check: onset picker (first |u| above 5 % of the window maximum) on the record and on the analytic 2-D pulse
# (moment rate ⊛ t^(−1/2), the line-source far field) placed at the PREM time; deviation = onset_record − onset_pulse
const τ = 0.0:0.25:400.0
pulse2D = let g = gauss.(τ), k = [s > 0 ? 1 / sqrt(s) : 2 / sqrt(0.25) for s in τ]
    c = [sum(g[1:n] .* reverse(k[1:n])) for n in eachindex(τ)]; c ./ maximum(c)
end
function onset(t, u, T; thr = 0.05)
    i = findall(x -> T - 20 <= x <= T + 50, t); a = abs.(u[i]); m = maximum(a); m > 0 || return NaN
    j = findfirst(>(thr * m), a); return t[i[j]] - T
end
const onsetPulse = onset(collect(τ), pulse2D, 0.0)
# second picker, robust to energy ahead of the phase (S behind the P coda): time of the maximum of |u| in [T − 10, T + 70]
peakpick(t, u, T) = (i = findall(x -> T - 10 <= x <= T + 70, t); isempty(i) ? NaN : t[i[argmax(abs.(u[i]))]] - T)
const peakPulse = peakpick(collect(τ), pulse2D, 0.0)
@printf("analytic 2-D pulse: onset %.1f s after the PREM time\n", onsetPulse)
for f in files
    r = JLD2.load(f); haskey(r, "time") || continue
    t = r["time"]; dt = t[2] - t[1]
    @printf("\n%s  surface %s  dx %.0f km  k %d  (%.0f s)\n", basename(f), get(r, "surface", "?"), get(r, "dx", 0) / 1e3,
        get(r, "corrections", 0), t[end])
    for (ph, comp, how, Δs) in (("P", "uVert", :onset, 10.0:10.0:90.0), ("P", "uVert", :peak, 10.0:10.0:90.0),
                                ("S", "uHoriz", :peak, 10.0:10.0:90.0), ("ScS", "uHoriz", :peak, 10.0:5.0:30.0),
                                ("PcP", "uVert", :peak, 10.0:5.0:30.0))
        devs = Float64[]; line = IOBuffer()
        for Δ in Δs
            a = try taupArrivals(prem, ph, 200.0, Δ) catch; [] end
            isempty(a) && continue; T = a[1].time; T + 70 <= t[end] || continue
            u = r[comp][:, round(Int, Δ / 2) + 1]
            d = how === :onset ? onset(t, u, T) - onsetPulse : peakpick(t, u, T) - peakPulse
            push!(devs, d); @printf(line, " %.0f°:%+.1f", Δ, d)
        end
        isempty(devs) || @printf("  %-3s %-5s − PREM (s):%s   | median %+.1f s\n", ph, how, String(take!(line)), sort(devs)[cld(length(devs), 2)])
    end
end
