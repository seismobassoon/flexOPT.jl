# helpers/cmame/paper_figures/make_schematic_W.jl (Claude-authored, 17 Dec 2026)
# Julia port of figures/make_fig_schematic_W.py of the Overleaf project (no numpy on this Mac):
# (a) hats h1, h2 and the OPT5 mixed test function; (b) Galerkin; (c) OPT. Writes fig_schematic_W.pdf.
import Pkg; Pkg.activate(normpath(joinpath(@__DIR__, "..", "..", "..")))
using CairoMakie
CairoMakie.activate!()
const CM = 72 / 2.54; const FS = 10   # 18 Dec 2026: was 8 (Tibo: fonts too small)
set_theme!(Theme(fontsize=FS, font="Helvetica", Axis=(xgridvisible=false, ygridvisible=false,
    topspinevisible=false, rightspinevisible=false, spinewidth=0.6, titlealign=:left, titlefont=:regular, titlesize=FS + 1),
    Legend=(framevisible=false, labelsize=FS - 1, patchsize=(14, 6), rowgap=0)))
hat(y, a) = max(0.0, 1 - abs(y) / a) / a
y = range(-2.6, 2.6; length=1201); nodes = -2:2; ys = range(-2, 2; length=801)
W(s) = 4 / 15 * hat(s, 1) + 11 / 15 * hat(s, 2)
u(s) = sin(1.1s + 0.4) + 0.35cos(2.3s)
un = u.(nodes)
lag(s) = sum(un[i] * prod((s - nodes[j]) / (nodes[i] - nodes[j]) for j in 1:5 if j != i) for i in 1:5)
lin(s) = (k = clamp(floor(Int, s), -2, 1); t = s - k; (1 - t) * u(k) + t * u(k + 1))
xl = (collect(nodes), ["ν−2", "ν−1", "ν", "ν+1", "ν+2"])
fig = Figure(size=(18CM, 7.2CM))
ax = Axis(fig[1, 1]; xticks=xl, yticks=[0, 0.5, 1], ylabel="test function (Δy = 1)", title="Mixed test function")
lines!(ax, y, hat.(y, 1); color=:gray45, linestyle=:dash, label="h₁")
lines!(ax, y, hat.(y, 2); color=:gray45, linestyle=:dot, linewidth=1.4, label="h₂")
lines!(ax, y, W.(y); color=colorant"#1f5fa8", linewidth=2.2, label="W = 4/15 h₁ + 11/15 h₂")
scatter!(ax, nodes, zeros(5); color=:black, markersize=5)
ylims!(ax, 0, 1.5); axislegend(ax; position=:lt)
for (k, name) in enumerate(("Galerkin", "OPT"))
    a = Axis(fig[1, k + 1]; xticks=xl, yticksvisible=false, yticklabelsvisible=false, leftspinevisible=false, title=name)
    Wt = k == 1 ? (s -> hat(s, 1)) : W
    base = -2.3
    band!(a, y, fill(base, length(y)), base .+ 0.8 .* Wt.(y); color=(colorant"#1f5fa8", 0.2), label="test function " * (k == 1 ? "h₁" : "W"))
    lines!(a, y, base .+ 0.8 .* Wt.(y); color=colorant"#1f5fa8", linewidth=1)
    lines!(a, y, u.(y); color=:black, linewidth=1, label="field u")
    lines!(a, ys, (k == 1 ? lin : lag).(ys); color=colorant"#c0392b", linewidth=1.8, linestyle=k == 1 ? :dash : :solid,
        label=k == 1 ? "expansion on hats" : "local Taylor polynomial")
    scatter!(a, nodes, un; color=:black, markersize=5, label="nodal values")
    ylims!(a, -2.35, 3.6); axislegend(a; position=:lt)
end
for (i, l) in enumerate("abc")
    Label(fig[1, i, TopLeft()], string(l); font=:bold, fontsize=FS + 2, padding=(0, 6, 2, 0), halign=:right)
end
out = length(ARGS) > 0 ? ARGS[1] : joinpath(@__DIR__, "fig_schematic_W.pdf")
save(out, fig; pt_per_unit=1); save(replace(out, ".pdf" => ".png"), fig; px_per_unit=600 / 72)
println("saved ", out)
