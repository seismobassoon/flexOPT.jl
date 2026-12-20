# helpers/cmame/paper_figures/make_flatWaves.jl   (Claude-authored, 20 Dec 2026)
# fig_flatWaves: what the errors of Table 7 look like. Flat free surface, raw wiggles of u_n, deep and shallow lines;
# reference SPECFEM2D 0.5 km elements (black), SPECFEM2D 2 km (grey), flexOPT OPT3 500 m (green), OPT5 500 m (blue),
# OPT5 250 m (red, dashed); bottom row: receiver 3 of each line, with the differences to the reference magnified ×10 below.
# Same runs as Table 7 (σ·n = 0 ghosts, cubic receivers, corrected source moments, k = 2, CFL 0.6). One gain per line.
import Pkg
const ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
Pkg.activate(ROOT)
using CairoMakie, JLD2, Printf
CairoMakie.activate!()
const HERE = @__DIR__
const CM = 72 / 2.54
const W2 = 17.5CM
const FS = 8
set_theme!(Theme(fontsize=FS, font="Helvetica",
    Axis=(xgridvisible=false, ygridvisible=false, xticklabelsize=FS, yticklabelsize=FS,
          xlabelsize=FS, ylabelsize=FS, spinewidth=0.6),
    Lines=(linewidth=0.9,), Legend=(framevisible=false, labelsize=FS, patchsize=(14, 6))))
const REFS = joinpath(ROOT, "dev", "cutCells", "outputs", "references")
const COST = joinpath(ROOT, "helpers", "cmame", "outputs", "cost")
flex(s, h) = load(joinpath(COST, "flex_$(s)_tilt0_dx$(h)_t8_lumped2_cubic_ghost_srcmom_cfl0.6.jld2"))
R = load(joinpath(REFS, "specfem_tilt0_el500m.jld2")); S = load(joinpath(REFS, "specfem_tilt0.jld2"))
runs = [(S, "SPECFEM2D 2 km elements", :gray60), (flex("OPT3", 500), "flexOPT OPT3, 500 m", colorant"#009E73"),
        (flex("OPT5", 500), "flexOPT OPT5, 500 m", colorant"#0072B2"), (flex("OPT5", 250), "flexOPT OPT5, 250 m", colorant"#D55E00")]
const DASH = Dict(4 => :dash)
interp(t, u, tq) = [begin i = clamp(searchsortedlast(t, x), 1, length(t) - 1); w = (x - t[i]) / (t[i+1] - t[i]); (1 - w) * u[i] + w * u[i+1] end for x in tq]
fig = Figure(size=(W2, 1.0W2))
for (j, line) in enumerate(("deep", "shallow"))
    ks = ["$(line)_$(k)" for k in 1:5]
    gain = 0.42 / maximum(maximum(abs, R["traces"][k].un) for k in ks)
    ax = Axis(fig[1, j]; xlabel="time (s)", ylabel=j == 1 ? "receiver" : "", yreversed=true, yticks=1:5,
        title="$(line) line", titlesize=FS, titlefont=:regular)
    for (y, k) in enumerate(ks)
        lines!(ax, R["times"], y .- gain .* R["traces"][k].un; color=:black, linewidth=1.6, label=y == 1 ? "SPECFEM2D 0.5 km elements (reference)" : nothing)
        for (i, (D, lab, c)) in enumerate(runs)
            lines!(ax, D["times"], y .- gain .* D["traces"][k].un; color=c, linestyle=get(DASH, i, :solid), label=y == 1 ? lab : nothing)
        end
    end
    xlims!(ax, 0, 9)
    j == 1 && Legend(fig[3, 1:2], ax; orientation=:horizontal, tellwidth=false, nbanks=2)
    Label(fig[1, j, TopLeft()], "($('a' + j - 1))"; fontsize=FS + 1, font=:bold, padding=(0, 4, 2, 0), halign=:left)
    # zoom: receiver 3, traces (top) and differences to the reference ×10 (bottom)
    k = "$(line)_3"; tq = collect(runs[2][1]["times"]);   # differences at the output samples of flexOPT (0.1 s)
    ur = interp(R["times"], R["traces"][k].un, tq)
    g = 0.42 / maximum(abs, ur)
    az = Axis(fig[2, j]; xlabel="time (s)", ylabel=j == 1 ? "receiver 3" : "", yreversed=true, yticks=([1, 2], ["trace", "diff. ×10"]))
    lines!(az, R["times"], 1 .- g .* R["traces"][k].un; color=:black, linewidth=1.6)
    for (i, (D, lab, c)) in enumerate(runs)
        u = interp(D["times"], D["traces"][k].un, tq)
        lines!(az, D["times"], 1 .- g .* D["traces"][k].un; color=c, linestyle=get(DASH, i, :solid))
        lines!(az, tq, 2 .- 10g .* (u .- ur); color=c)
    end
    hlines!(az, [2]; color=:black, linewidth=0.4)
    xlims!(az, 0, 9)
    Label(fig[2, j, TopLeft()], "($('c' + j - 1))"; fontsize=FS + 1, font=:bold, padding=(0, 4, 2, 0), halign=:left)
end
rowsize!(fig.layout, 2, Relative(0.3)); rowgap!(fig.layout, 6); colgap!(fig.layout, 8)
save(joinpath(HERE, "fig_flatWaves.pdf"), fig; pt_per_unit=1)
save(joinpath(HERE, "fig_flatWaves.png"), fig; px_per_unit=600 / 72)
println("saved fig_flatWaves")
