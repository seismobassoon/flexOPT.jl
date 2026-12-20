# helpers/cmame/paper_figures/make_topo2D.jl   (Claude-authored, 17 Dec 2026)
# fig_topo2D: 2-D elastic half-space with topography, raw wiggles (u_n, then u_t) of the deep and
# shallow lines for the tilted planes (10, 20, 30 deg) and the Gaussian hill.
# Reference (black): tilted planes, the flat SPECFEM2D run with 0.5 km elements (the exact answer
# rotated: same receivers in the flat frame); hill, SPECFEM2D 0.5 km on the mesh following the hill.
# Grey: SPECFEM2D 2 km elements on the case mesh. flexOPT OPT3 (green) and OPT5 (blue) cut cell,
# Δx = 500 m, lumped explicit march (two corrections), CFL 0.6. One gain per line for every code;
# tick: end of the comparison window (first possible return from flexOPT's grid edge).
# Inputs: helpers/cmame/outputs/cost/flex_<scheme>_<case>_dx500_t8_lumped2_cfl0.6.jld2 and
#   dev/cutCells/outputs/references/specfem_*.jld2.  Errors: helpers/cmame/outputs/cost/cost_table.csv.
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
# 20 Dec 2026: σ·n = 0 ghosts, cubic receivers, corrected source moments
flex(s, c) = load(joinpath(COST, "flex_$(s)_$(c)_dx500_t8_lumped2_cubic_ghost_srcmom_cfl0.6.jld2"))
ref(c) = load(joinpath(REFS, startswith(c, "tilt") ? "specfem_tilt0_el500m.jld2" : "specfem_$(c)_el500m.jld2"))
sp2(c) = load(joinpath(REFS, "specfem_$(c).jld2"))
cases = ["tilt10", "tilt20", "tilt30", "hill"]
title = Dict("tilt10" => "plane 10°", "tilt20" => "plane 20°", "tilt30" => "plane 30°", "hill" => "Gaussian hill")
fig = Figure(size=(W2, 1.05W2))
for (i, line) in enumerate(("deep", "shallow")), (j, c) in enumerate(cases)
    R = ref(c); S = sp2(c); O3 = flex("OPT3", c); O5 = flex("OPT5", c)
    keys_ = ["$(line)_$(k)" for k in 1:5 if haskey(O5["traces"], "$(line)_$(k)")]
    gain = 0.42 / maximum(maximum(abs, R["traces"][k].un) for k in keys_)
    ax = Axis(fig[i, j]; xlabel=i == 2 ? "time (s)" : "", ylabel=j == 1 ? "$(line) line, receiver" : "",
        yreversed=true, yticks=1:length(keys_), title=i == 1 ? title[c] : "", titlesize=FS, titlefont=:regular)
    for (y, k) in enumerate(keys_)
        lines!(ax, R["times"], y .- gain .* R["traces"][k].un; color=:black, linewidth=1.6,
            label=y == 1 ? "SPECFEM2D 0.5 km (reference)" : nothing)
        lines!(ax, S["times"], y .- gain .* S["traces"][k].un; color=:gray60,
            label=y == 1 ? "SPECFEM2D 2 km, case mesh" : nothing)
        lines!(ax, O3["times"], y .- gain .* O3["traces"][k].un; color=colorant"#009E73",
            label=y == 1 ? "flexOPT OPT3, 500 m" : nothing)
        lines!(ax, O5["times"], y .- gain .* O5["traces"][k].un; color=colorant"#0072B2",
            label=y == 1 ? "flexOPT OPT5, 500 m" : nothing)
        tr = O5["traces"][k].tReturn
        tr < 9 && scatter!(ax, [tr], [y]; marker=:vline, markersize=8, color=:gray30)
    end
    xlims!(ax, 0, 9)
    (i, j) == (1, 1) && Legend(fig[3, 1:4], ax; orientation=:horizontal, tellwidth=false, nbanks=2)
    Label(fig[i, j, TopLeft()], "($('a' + 4(i - 1) + j - 1))"; fontsize=FS + 1, font=:bold, padding=(0, 4, 2, 0), halign=:left)
end
rowgap!(fig.layout, 6); colgap!(fig.layout, 6)
save(joinpath(HERE, "fig_topo2D.pdf"), fig; pt_per_unit=1)
save(joinpath(HERE, "fig_topo2D.png"), fig; px_per_unit=600 / 72)
println("saved fig_topo2D")
