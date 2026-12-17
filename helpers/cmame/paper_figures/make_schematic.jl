# helpers/cmame/paper_figures/make_schematic.jl   (Claude-authored, 17 Dec 2026)
# fig_schematic: (a) Galerkin vs OPT on a 1-D grid: the Galerkin field is the hat-function
#   expansion of the nodal values (piecewise linear), the OPT field is the local Taylor
#   polynomial of the P nodal values of the stencil around the node; both are tested against
#   the same hat W centred on the node. (b) the hats h1 (3 nodes) and h2 (5 nodes) and the
#   mixture W = 4/15 h1 + 11/15 h2 for the five-point stencil (OPT5).
# Run: julia --project=. helpers/cmame/paper_figures/make_schematic.jl
import Pkg
Pkg.activate(normpath(joinpath(@__DIR__, "..", "..", "..")))
using CairoMakie
CairoMakie.activate!()
const HERE = @__DIR__
const CM = 72 / 2.54
const W2 = 17.5CM
const FS = 8
set_theme!(Theme(fontsize=FS, font="Helvetica",
    Axis=(xgridvisible=false, ygridvisible=false, xticklabelsize=FS, yticklabelsize=FS,
          xlabelsize=FS, ylabelsize=FS, spinewidth=0.6),
    Lines=(linewidth=1.2,), Legend=(framevisible=false, labelsize=FS, patchsize=(14, 6), rowgap=0)))
letter!(fig, pos, s) = Label(fig[pos..., TopLeft()], "($s)"; fontsize=FS + 1, font=:bold,
    padding=(0, 4, 2, 0), halign=:left)

hat(s, a) = max(0.0, 1 - abs(s) / a) / a          # unit integral, support [-a, a]
uTrue(s) = 0.55 + 0.35sin(0.9s + 0.4) + 0.08s      # a smooth field
nodes = -3:3
uN = uTrue.(nodes)
xs = range(-3, 3; length=601)
# Galerkin: piecewise-linear interpolation of the nodal values
galerkin(s) = (k = clamp(floor(Int, s), -3, 2); t = s - k; (1 - t) * uTrue(k) + t * uTrue(k + 1))
# OPT5: polynomial through the five nodal values around the centre node 0
lag(s, pts, vals) = sum(vals[i] * prod((s - pts[j]) / (pts[i] - pts[j]) for j in eachindex(pts) if j != i) for i in eachindex(pts))
opt5(s) = lag(s, collect(-2:2), uTrue.(-2:2))
opt3(s) = lag(s, collect(-1:1), uTrue.(-1:1))

fig = Figure(size=(W2, 0.36W2))
ax = Axis(fig[1, 1]; xlabel="y / Δy", ylabel="u", xticks=-3:3, yticksvisible=false, yticklabelsvisible=false,
    title="field seen by the weak form at node 0", titlesize=FS, titlefont=:regular)
band!(ax, xs, zeros(length(xs)), 0.45 .* hat.(xs, 1); color=(:gray70, 0.5), label="test function W (hat)")
lines!(ax, xs, uTrue.(xs); color=:black, linewidth=2.2, label="exact field")
lines!(ax, xs, galerkin.(xs); color=colorant"#D55E00", linestyle=:dash, label="Galerkin: hat expansion")
lines!(ax, range(-1, 1; length=201), opt3.(range(-1, 1; length=201)); color=colorant"#009E73", label="OPT3: Taylor on 3 nodes")
lines!(ax, range(-2, 2; length=201), opt5.(range(-2, 2; length=201)); color=colorant"#0072B2", label="OPT5: Taylor on 5 nodes")
scatter!(ax, nodes, uN; color=:black, markersize=6)
ylims!(ax, 0, 1.15)
axislegend(ax; position=:lt, labelsize=FS - 1)
letter!(fig, (1, 1), 'a')

ax2 = Axis(fig[1, 2]; xlabel="y / Δy", xticks=-3:3, yticksvisible=false, yticklabelsvisible=false,
    title="test functions for the five-point stencil", titlesize=FS, titlefont=:regular)
lines!(ax2, xs, hat.(xs, 1); color=colorant"#009E73", label="h₁ (3 nodes)")
lines!(ax2, xs, hat.(xs, 2); color=colorant"#CC79A7", label="h₂ (5 nodes)")
lines!(ax2, xs, 4 / 15 .* hat.(xs, 1) .+ 11 / 15 .* hat.(xs, 2); color=colorant"#0072B2", linewidth=2.2,
    label="W = 4/15 h₁ + 11/15 h₂")
scatter!(ax2, nodes, zeros(length(nodes)); color=:black, markersize=6)
ylims!(ax2, -0.03, 1.1)
axislegend(ax2; position=:rt, labelsize=FS - 1)
letter!(fig, (1, 2), 'b')
colgap!(fig.layout, 12)
save(joinpath(HERE, "fig_schematic.pdf"), fig; pt_per_unit=1)
save(joinpath(HERE, "fig_schematic.png"), fig; px_per_unit=600 / 72)
println("saved fig_schematic")
