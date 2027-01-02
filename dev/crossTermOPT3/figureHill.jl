# dev/crossTermOPT3/figureHill.jl   (Claude-authored, Jan 2027)
#   CROSS=none [Q=50] FLEXOPT_PKG=1 julia --project=. dev/crossTermOPT3/figureHill.jl out.png
# Raw traces of hill3D.jl (receivers 1 km deep), one amplitude scale for every trace of the figure.
include(joinpath(@__DIR__, "hill3D.jl"))
using CairoMakie
D = [load(outputFile(c)) for c in (false, true)]
fig = Figure(size=(1000, 760), fontsize=16)
top = maximum(maximum(abs, expected["traces"]["shallow_$i"].un) for i in 1:9)
for (p, (c, k, name)) in enumerate(((1, :u1, "Displacement along x"), (3, :un, "Vertical displacement")))
    ax = Axis(fig[1, p]; xlabel="time (s)", ylabel="offset (km)", title=name, xgridvisible=false, ygridvisible=false, limits=(1.2, 5, 2.3, 9.9))
    for i in 1:9
        x = GC3.lineOffsets[i] / 1e3; R = expected["traces"]["shallow_$i"]; z = 0.9 / top; last = windowEnd(case3DReceivers(case)[:shallow][i].r)
        I = expected["times"] .<= last
        lines!(ax, expected["times"][I], x .+ z .* getproperty(R, k)[I]; color=:black, linewidth=2.6, label="SPECFEM3D" * (isfinite(Q) ? " with Q = $(round(Int, Q))" : ""))
        for (d, color, label, style) in ((D[1], "#D55E00", "OPT3, $(round(Int, h)) m", :dash), (D[2], "#56B4E9", "OPT3 + cross terms, $(round(Int, h)) m", :solid))
            J = d["times"] .<= last; lines!(ax, d["times"][J], x .+ z .* d["traces"]["shallow_$i"][J, c]; color, linewidth=1.5, label, linestyle=style)
        end
    end
    p == 1 && Legend(fig[2, 1:2], ax; merge=true, orientation=:horizontal, framevisible=false)
end
save(ARGS[1], fig; px_per_unit=2)
