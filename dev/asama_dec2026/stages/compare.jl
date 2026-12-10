# dev/asama_dec2026/stages/compare.jl -- STEP 6: flexOPT (OPT3 cut cells) vs SPECFEM3D, raw traces
#
# Same medium, surface, sheet forces and receivers (specfem.jl). SPECFEM3D seismograms are
# linearly interpolated onto the OPT times; nothing is normalised, shifted or fitted.
# Misfit per receiver = ‖u_OPT − u_SEM‖ / ‖u_SEM‖ over the 3 components and the whole trace.
#   compare_<P|S>_lines   E-W and N-S record sections, SPECFEM black, OPT red, one scale
#   compare_hinet         Z N E at the Hi-net sensors, P and S
#   compare_misfit.csv    the misfit of every receiver

include(joinpath(ASAMA_STAGES, "wiggles.jl"))
kEW = [k for (k, r) in enumerate(receivers) if r.kind === :lineEW]
kNS = [k for (k, r) in enumerate(receivers) if r.kind === :lineNS]
kHi = [k for (k, r) in enumerate(receivers) if r.kind === :hinet]
compNames = ("vertical (z)", "north (y)", "east (x)")
resample(tsrc, u, t) = (f = extrapolate(interpolate((tsrc,), u, Gridded(Linear())), 0.0); f.(t))

misfitRows = Any[]
semOnOPT = Dict{String,Array{Float64,3}}()
for pw in PLANE_WAVES
    res = waveResult[pw.name]; sem = specfemResults[pw.name]
    t = res["times"]
    S = zeros(length(t), 3, nReceivers)
    for k in 1:nReceivers, c in 1:3
        S[:, c, k] .= resample(sem.times, sem.U[:, c, k], t)
    end
    semOnOPT[pw.name] = S
    O = Float64.(res["recU"])
    for (k, r) in enumerate(receivers)
        m = norm(O[:, :, k] .- S[:, :, k]) / max(norm(S[:, :, k]), eps())
        push!(misfitRows, (pw.name, r.name, String(r.kind), m, waveResult["receiverShift"][k]))
    end
    let
    fig = Figure(size=(1500, 950))
    Label(fig[0, 1:3], "$(pw.name) plane wave: SPECFEM3D (black) vs flexOPT OPT3 cut cells (red), raw displacement, one scale"; fontsize=16)
    secs = [receiverComponent(X, ks, c) for X in (O, S) for ks in (kEW, kNS) for c in 1:3]
    sc = wiggleScale(cfg.lineStep / 1e3, secs...)
    for (row, (ks, lab, coord)) in enumerate(((kEW, "E-W line", r -> r.x), (kNS, "N-S line", r -> r.y)))
        offs = [coord(receivers[k]) / 1e3 for k in ks]
        for c in 1:3
            ax = Axis(fig[row, c]; title="$lab, $(compNames[c])", xlabel="time (s)", ylabel=(c == 1 ? "offset (km)" : ""))
            wiggles!(ax, t, receiverComponent(S, ks, c), offs; scale=sc, color=:black, linewidth=1.2)
            wiggles!(ax, t, receiverComponent(O, ks, c), offs; scale=sc, color=:red, linewidth=0.8)
            xlims!(ax, 0, cfg.duration)
        end
    end
    devSave(fig, "compare_$(pw.name)_lines")
    end
end

let
fig = Figure(size=(1500, 800))
for (row, pw) in enumerate(PLANE_WAVES)
    O = Float64.(waveResult[pw.name]["recU"]); S = semOnOPT[pw.name]; t = waveResult[pw.name]["times"]
    secs = [receiverComponent(X, kHi, c) for X in (O, S) for c in 1:3]
    sc = wiggleScale(1.0, secs...)
    for c in 1:3
        ax = Axis(fig[row, c]; title="$(pw.name), $(("Z (up)", "N", "E")[c])", xlabel="time (s)",
            yticks=(1:length(kHi), [receivers[k].name for k in kHi]))
        wiggles!(ax, t, receiverComponent(S, kHi, c), 1:length(kHi); scale=sc, color=:black, linewidth=1.2)
        wiggles!(ax, t, receiverComponent(O, kHi, c), 1:length(kHi); scale=sc, color=:red, linewidth=0.8)
        xlims!(ax, 0, cfg.duration)
    end
end
Label(fig[0, 1:3], "Hi-net sensors, ZNE: SPECFEM3D (black) vs flexOPT (red), raw"; fontsize=16)
devSave(fig, "compare_hinet")
end

mkpath(joinpath(DEV_OUTPUT_DIR[], DEV_STEP[]))
open(joinpath(DEV_OUTPUT_DIR[], DEV_STEP[], "compare_misfit.csv"), "w") do io
    println(io, "wave,receiver,kind,relative_misfit,opt_receiver_shift_m")
    for r in misfitRows
        @printf(io, "%s,%s,%s,%.4f,%.1f\n", r...)
    end
end
for pw in PLANE_WAVES, kind in ("hinet", "lineEW", "lineNS")
    ms = [r[4] for r in misfitRows if r[1] == pw.name && r[3] == kind]
    isempty(ms) || @printf("misfit %s %-6s: median %.3f, max %.3f (%d receivers)\n", pw.name, kind, median(ms), maximum(ms), length(ms))
end
