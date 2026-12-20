# helpers/cmame/paper_figures/make_cost3D.jl   (Claude-authored, 17 Dec 2026)
# fig_cost3D: 3-D cost study (flat3D), flexOPT OPT3 cut-cell (lumped explicit, CFL 0.3, ghosts) vs
# SPECFEM3D_Cartesian (NGLL 5).
#   (a) error vs total wall time (construction + march), (b) error vs time-marching wall time,
#   (c, d) raw u_n wiggles of the deep and shallow lines, reference SPECFEM3D 0.5 km (black).
# Inputs: helpers/cmame/outputs/cost3D/cost3D_table.csv (cost3DAnalysis.jl), the flexOPT runs
#   data/dev/cutCells/run3D_*.jld2 (file column of the table) and the SPECFEM3D traces in
#   dev/cutCells/outputs/references/.
# Run: julia --project=. helpers/cmame/paper_figures/make_cost3D.jl
import Pkg
const ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
Pkg.activate(ROOT)
using CairoMakie, Printf, Statistics, JLD2
CairoMakie.activate!()
const HERE = @__DIR__
const CM = 72 / 2.54
const W2 = 17.5CM
const FS = 8
set_theme!(Theme(fontsize=FS, font="Helvetica",
    Axis=(xgridvisible=false, ygridvisible=false, xticklabelsize=FS, yticklabelsize=FS,
          xlabelsize=FS, ylabelsize=FS, spinewidth=0.6, xtickwidth=0.6, ytickwidth=0.6),
    Lines=(linewidth=1.0,), Scatter=(markersize=5,), Legend=(framevisible=false, labelsize=FS,
          patchsize=(14, 6), rowgap=0, padding=(2, 2, 2, 2))))
letter!(fig, pos, s) = Label(fig[pos..., TopLeft()], "($s)"; fontsize=FS + 1, font=:bold,
    padding=(0, 4, 2, 0), halign=:left)
include(joinpath(ROOT, "dev", "cutCells", "geometryCases3D.jl"))
# ENV CMAME_CASE3D = flat3D (default, fig_cost3D) | layer3D (fig_cost3D_layer3D)
const CASE = get(ENV, "CMAME_CASE3D", "flat3D")
const TABTAG = CASE == "flat3D" ? "" : "_$(CASE)"

table = let lines = readlines(joinpath(ROOT, "helpers", "cmame", "outputs", "cost3D", "cost3D_table$(TABTAG).csv"))
    hdr = split(lines[1], ",")
    [Dict(zip(hdr, split(l, ","))) for l in lines[2:end]]
end
num(r, k) = parse(Float64, r[k])
# layer3D: the runs with the Backus (harmonic) average of the moduli over the cell of each node
# 18 Dec 2026: layer3D redone with the matrix-free operators and the march on the GPU (Metal, Float32)
# 18 Dec 2026 (morning): flat3D too, with the velocity sponge (cost3DAnalysis drops the older matrix-free runs)
# 20 Dec 2026: σ·n = 0 ghosts (band 5), CFL 0.3 for OPT3 and OPT5
keepMat(r) = occursin("[matrix-free/metal]", r["code"]) && occursin("ghosts", r["code"]) &&
    (CASE == "layer3D" ? occursin("(harmonic)", r["code"]) : !occursin("(", r["code"]))
const DEVLAB = "matrix-free, GPU march"
err(r) = (num(r, "err_deep") + num(r, "err_shallow")) / 2
flexRows = sort(filter(r -> startswith(r["code"], "flexOPT OPT3") && keepMat(r) && num(r, "cfl") ≈ 0.3, table); by=r -> -num(r, "h_m"))
# 17 Dec 2026: OPT5 cut-cell, 500 m, CFL 0.3, lumped march with the near27 predictor, cut-cell rows
# once per configuration (dev/cutCells/cutRowsDedup.jl)
opt5Rows = filter(r -> startswith(r["code"], "flexOPT OPT5") && keepMat(r), table)
# flexOPT: construction (volume operator, cut-cell geometry and rows) + march, without loading/compilation of the
# code and the dimensionless recipe (once per equation and scheme); SPECFEM3D: whole run (mesher + solver)
tot(r) = startswith(r["code"], "flexOPT") ? num(r, "prep_s") + num(r, "march_s") : num(r, "total_s")
const ORANGE = colorant"#D55E00"
specRows = sort(filter(r -> startswith(r["code"], "SPECFEM") && err(r) > 0, table); by=r -> -num(r, "h_m"))

const GREEN = colorant"#009E73"
fig = Figure(size=(W2, 0.75W2))
for (j, (col, xlab)) in enumerate((("total_s", "construction + march wall time (s)"), ("march_s", "time-marching wall time (s)")))
    ax = Axis(fig[1, j]; xscale=log10, yscale=log10, xlabel=xlab, ylabel=j == 1 ? "rel. L2 error" : "")
    scatterlines!(ax, [col == "total_s" ? tot(r) : num(r, col) for r in flexRows], err.(flexRows); color=GREEN, marker=:circle,
        label="flexOPT OPT3 cut-cell, $(DEVLAB)")
    for (k, r) in enumerate(flexRows)
        1 < k < length(flexRows) && continue
        text!(ax, col == "total_s" ? tot(r) : num(r, col), err(r); text="$(round(Int, num(r, "h_m"))) m ", fontsize=FS - 1,
            align=k == 1 ? (:right, :center) : (:left, :bottom))
    end
    o5 = sort(opt5Rows; by=r -> -num(r, "h_m"))
    scatterlines!(ax, [col == "total_s" ? tot(r) : num(r, col) for r in o5], err.(o5); color=ORANGE, marker=:diamond,
        markersize=7, label="flexOPT OPT5 cut-cell, $(DEVLAB)")
    for (k, r) in enumerate(o5)
        x = col == "total_s" ? tot(r) : num(r, col)
        text!(ax, x, err(r); text="$(round(Int, num(r, "h_m"))) m", fontsize=FS - 1,
            align=k == 1 ? (:right, :top) : (:left, :bottom))
    end
    scatterlines!(ax, [num(r, col) for r in specRows], err.(specRows); color=:gray35, marker=:rect,
        label="SPECFEM3D (NGLL 5), 1 core")
    for r in specRows
        text!(ax, num(r, col), err(r); text=" " * replace(r["resolution"], "element " => ""), fontsize=FS - 1,
            align=(:left, :center))
    end
    ref = only(filter(r -> r["resolution"] == "element 0.5 km", table))
    vlines!(ax, [num(ref, col)]; color=:black, linestyle=:dash, linewidth=0.8, label="reference SPECFEM3D 0.5 km, 8 MPI")
    j == 2 && Legend(fig[0, 1:2], ax; orientation=:horizontal, tellwidth=false, nbanks=2, framevisible=false)
    # 18 Dec 2026: layer3D flexOPT runs are matrix-free with the march on the GPU (fast: OPT3 500 m in 38 s)
    xlims!(ax, j == 1 ? 5 : 0.5, 1.5e4); ylims!(ax, 5e-6, 0.08)
    letter!(fig, (1, j), 'a' + j - 1)
end

# wiggles of u_n (raw: one gain per trace, the same for every code; reference peak printed at the right)
refD = load(joinpath(ROOT, "dev", "cutCells", "outputs", "references", "specfem3d_$(CASE)_el500m_np8.jld2"))
sp2 = load(joinpath(ROOT, "dev", "cutCells", "outputs", "references", "specfem3d_$(CASE)_el2000m.jld2"))
loadRun(f) = (d = load(joinpath(ROOT, "data", "dev", "cutCells", f)); haskey(d, "traces") ? d : first(values(d)))
flex = [(r, loadRun(r["file"])) for r in flexRows]
opt5 = [(r, loadRun(r["file"])) for r in opt5Rows]
function windowEnd(key)
    g = case3DGrid(CASE); s = case3DSource(CASE)
    line, i = split(key, "_")
    r = case3DReceivers(CASE)[Symbol(line)][parse(Int, i)].r
    mirrors = [[2g.x[1] - r[1], r[2], r[3]], [2g.x[end] - r[1], r[2], r[3]],
               [r[1], 2g.y[1] - r[2], r[3]], [r[1], 2g.y[end] - r[2], r[3]], [r[1], r[2], 2g.z[1] - r[3]]]
    min(GC3.duration, minimum(sqrt(sum(abs2, m .- s)) for m in mirrors) / GC3.vp + gc3Delay() - 1 / gc3Frequency())
end
for (j, line) in enumerate(("deep", "shallow"))
    ax = Axis(fig[2, j]; xlabel="time (s)", ylabel=j == 1 ? "receiver" : "", yticks=1:9, yreversed=true,
        title="u_n, $(line) line ($(line == "deep" ? 3 : 1) km depth)", titlesize=FS, titlefont=:regular)
    for i in 1:9
        key = "$(line)_$(i)"
        pk = maximum(abs, refD["traces"][key].un)
        gain = 0.48 / pk
        text!(ax, GC3.duration, i - 0.15; text=@sprintf("%.1e", pk), align=(:right, :bottom), fontsize=FS - 2, color=:gray30)
        lines!(ax, refD["times"], i .- gain .* refD["traces"][key].un; color=:black, linewidth=1.6,
            label=i == 1 ? "SPECFEM3D 0.5 km (reference)" : nothing)
        lines!(ax, sp2["times"], i .- gain .* sp2["traces"][key].un; color=:gray55, linewidth=0.9,
            label=i == 1 ? "SPECFEM3D 2 km" : nothing)
        for (k, (r, d)) in enumerate(flex)
            lines!(ax, d["times"], i .- gain .* d["traces"][key].un; color=GREEN, linewidth=0.9,
                linestyle=k == length(flex) ? :solid : (k == 1 ? :dash : :dot),
                label=i == 1 ? "flexOPT OPT3 $(round(Int, num(r, "h_m"))) m" : nothing)
        end
        for (k, (r, d)) in enumerate(sort(opt5; by=t -> -num(t[1], "h_m")))
            lines!(ax, d["times"], i .- gain .* d["traces"][key].un; color=ORANGE, linewidth=0.9,
                linestyle=k == 1 && length(opt5) > 1 ? :dash : :solid,
                label=i == 1 ? "flexOPT OPT5 $(round(Int, num(r, "h_m"))) m" : nothing)
        end
        scatter!(ax, [windowEnd(key)], [i]; marker=:vline, markersize=8, color=:gray30)
    end
    xlims!(ax, 0, GC3.duration)
    j == 1 && Legend(fig[3, 1:2], ax; orientation=:horizontal, tellwidth=false, nbanks=3, framevisible=false)
    letter!(fig, (2, j), 'c' + j - 1)
end
rowsize!(fig.layout, 2, Relative(0.55))
rowgap!(fig.layout, 6); colgap!(fig.layout, 10)
save(joinpath(HERE, "fig_cost3D$(TABTAG).pdf"), fig; pt_per_unit=1)
save(joinpath(HERE, "fig_cost3D$(TABTAG).png"), fig; px_per_unit=600 / 72)
println("saved fig_cost3D$(TABTAG)")
