# section_event.jl — record section of one event: data (black) vs synthetics (red), all stations.
# Uses the SAC reader / filter / pairing of cc_event.jl; needs CairoMakie (flexOPT env).
#
#   julia --project=. dev/VsQsCMBglobal/section_event.jl DATA_EVENT_DIR SYNTH_EVENT_DIR [options]
#   (on stella through slurm_julia.sh)
# Options:
#   --comp T            component letter (T for SHdiff, Z or R for Pdiff)
#   --fmin 0.01 --fmax 0.0333   band-pass (Hz)
#   --p 8.3             reduction slowness (s/deg); 8.3 ≈ Sdiff, 4.6 ≈ Pdiff
#   --twin -60,120      time window (s) around the median synthetic peak, reduced time
#   --norm synth        each pair scaled by the synthetic max (keeps data/synth amplitude ratio);
#                       'each' scales data and synthetic separately
#   --scale 1.5         trace half-height in units of the median station spacing
#   --stf file.sac      convolve synthetics with this STF (see cc_event.jl, A5)
#   --out file.png      default dev/VsQsCMBglobal/outputs/section/<event>_<comp>.png
# Time: t - O - p·Δ, with O the synthetic's origin header (reference time if O is unset).

include(joinpath(@__DIR__, "cc_event.jl"))
using CairoMakie, Statistics
# epicentral distance: synthetic header, else data header (GCARC unset = -12345)
gc(pr) = pr[2].gcarc > -1000 ? pr[2].gcarc : pr[1].gcarc

function section(args)
    pos, o = parseargs(args)
    length(pos) == 2 || (println("usage: julia section_event.jl DATA_DIR SYNTH_DIR [opts]"); return)
    comp = uppercase(o["comp"]); fmin = parse(Float64, o["fmin"]); fmax = parse(Float64, o["fmax"])
    p = parse(Float64, get(o, "p", comp == "T" ? "8.3" : "4.6"))
    tw = parse.(Float64, split(get(o, "twin", "-60,120"), ","))
    norm = get(o, "norm", "synth"); scale = parse(Float64, get(o, "scale", "1.5"))
    ev = basename(normpath(pos[1]))
    out = get(o, "out", joinpath(@__DIR__, "outputs", "section", "$(ev)_$(comp).png"))
    D = loaddir(pos[1], comp); S = loaddir(pos[2], comp)
    @printf("data %d, synth %d (comp %s)\n", length(D), length(S), comp)
    P = pairtraces(D, S); keys_ = sort(collect(keys(P)); by=k -> gc(P[k]))
    isempty(keys_) && return
    stf = haskey(o, "stf") ? readsac(o["stf"]) : nothing
    dt = 0.5
    tr = Dict{String,Any}()
    for k in keys_
        d, s = P[k]; sx = s.x
        if stf !== nothing
            g = interp(stf.x, 0.0, stf.delta, 0:s.delta:(length(stf.x)-1)*stf.delta); g ./= sum(g); sx = convolve(sx, g)
        end
        yd = bandpass(d.x, d.delta, fmin, fmax); ys = bandpass(sx, s.delta, fmin, fmax)
        oabs = tabs(s, "o"); isnan(oabs) && (oabs = tabs(s, "b") - s.b)
        t0 = oabs + p * gc(P[k])                       # reduced-time zero (absolute)
        tpk = tstart(s) + (argmax(abs.(ys)) - 1) * s.delta - t0
        tr[k] = (yd=yd, ys=ys, d=d, s=s, t0=t0, tpk=tpk)
    end
    tc = median([v.tpk for v in values(tr)])
    t = collect((tc + tw[1]):dt:(tc + tw[2]))
    Δs = [gc(P[k]) for k in keys_]
    sp = length(Δs) > 1 ? max(median(diff(Δs)), 0.2) : 1.0
    fig = Figure(size=(900, max(600, 14 * length(keys_))))
    ax = Axis(fig[1, 1]; xlabel="t - O - $(p)·Δ (s)", ylabel="Δ (°)",
        title="$(ev)  comp $(comp)  $(round(1/fmax; digits=1))–$(round(1/fmin; digits=1)) s   data (black) / synthetic (red)")
    for k in keys_
        v = tr[k]
        a = interp(v.yd, tstart(v.d), v.d.delta, t .+ v.t0); b = interp(v.ys, tstart(v.s), v.s.delta, t .+ v.t0)
        ns = maximum(abs, b) + eps(); nd = norm == "each" ? maximum(abs, a) + eps() : ns
        y0 = gc(P[k])
        lines!(ax, t, y0 .+ scale * sp .* a ./ nd; color=:black, linewidth=0.8)
        lines!(ax, t, y0 .+ scale * sp .* b ./ ns; color=:red, linewidth=0.8)
        text!(ax, t[end], y0; text=k, fontsize=7, align=(:left, :center))
    end
    xlims!(ax, t[1], t[end] + 0.12 * (t[end] - t[1]))
    mkpath(dirname(out)); save(out, fig); println("wrote ", out)
end
section(ARGS)
