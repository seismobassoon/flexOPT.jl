# Figure of slopeRun.jl: julia --project=. dev/enzyme_jan2027/slopeFigure.jl 25      (25 = 10 Δ, file slope_25.jld2)
using CairoMakie, JLD2
tag = isempty(ARGS) ? get(ENV, "SLOPE_TAG", "25") : ARGS[1]
o = load(joinpath(@__DIR__, "slope_$tag.jld2")); nx, nz = o["shape"]; x = o["x"]; z = o["zl"] .+ 1225; hs = o["hs"] .+ 1225
ground = falses(nx * nz); ground[o["own"]] .= true
S(t) = reshape([g ? (v - 0.05) / 0.30 : NaN for (v, g) in zip(o["theta"][t], ground)], nx, nz)
head(t) = (v = fill(NaN, nx * nz); v[o["own"]] = o["snaps"][t] .- repeat(o["zl"]; inner=nx)[o["own"]]; reshape(v, nx, nz))
fig = Figure(size=(600, 760), fontsize=12)
for (r, t, title) in ((1, 0.0, "Avant l'orage : équilibre sous 0,5 mm/h"), (2, 48.0, "Après 48 h d'orage à 20 mm/h"))
    ax = Axis(fig[r, 1]; title, titlefont=:regular, titlealign=:left, aspect=DataAspect(), ylabel="Altitude (m)", xlabel=r == 2 ? "Distance depuis le sommet (m)" : "", xticks=0:200:1000)
    global hm = heatmap!(ax, x, z, S(t); colormap=Reverse(:viridis), colorrange=(0, 1))
    lines!(ax, x, hs; color=:black, linewidth=1)
    contour!(ax, x, z, head(t); levels=[0.0], color=:white, linewidth=2)
    limits!(ax, 0, 1100, 1225, 1700)
    r == 1 && text!(ax, 600, 1285; text="nappe", color=:white)
end
Colorbar(fig[1:2, 2], hm; label="Saturation (trait blanc : surface de la nappe)", width=10)
s = o["series"]; ax = Axis(fig[3, 1:2]; title="Eau qui tombe et eau qui ressort par la surface", titlefont=:regular, titlealign=:left, xlabel="Temps (h)", ylabel="Débit (m² par heure)", xticks=0:48:288)
stairs!(ax, [0; first.(s)], [s[1][2]; getindex.(s, 2)]; step=:pre, color=:steelblue, linewidth=2, label="pluie")
lines!(ax, [0; first.(s)], [0.55; getindex.(s, 3)]; color=:firebrick, linewidth=2, linestyle=:dash, label="sortie par la surface")
axislegend(ax; position=:rt, framevisible=false); limits!(ax, 0, 288, 0, 24)
rowsize!(fig.layout, 3, Relative(0.25))
save(joinpath(@__DIR__, "slope_karakuni.png"), fig; px_per_unit=2)
