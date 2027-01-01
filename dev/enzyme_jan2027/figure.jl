# Figure of run.jl (reads out.jld2): water in the section, permeability, gradient.
using CairoMakie, JLD2
o = load(joinpath(@__DIR__, "out.jld2")); nx, nz = o["shape"]; Δ = o["Δ"]; x = (0:nx-1) .* Δ; z = (0:nz-1) .* Δ
θr, θs, α, n = o["soil"]; sat(h) = h >= 0 ? 1.0 : (1 + (-α * h)^n)^(-(1 - 1 / n)); H = o["H"]
g(v) = reshape(v, nx, nz); last = size(H, 2)
fig = Figure(size=(620, 560), fontsize=12)
function panel(r, c, title, v; kw...)
    ax = Axis(fig[r, 2c-1]; title, titlefont=:regular, titlealign=:left, aspect=DataAspect(), xlabel=r == 2 ? "x (m)" : "", ylabel=c == 1 ? "z (m)" : "")
    hm = heatmap!(ax, x, z, g(v); kw...); Colorbar(fig[r, 2c], hm; width=10)
    return ax
end
panel(1, 1, "Saturation après 1 h de pluie", sat.(H[:, 11]); colormap=:viridis, colorrange=(0, 1))
panel(1, 2, "Saturation après $(round(Int, (last - 1) * o["dt"])) h", sat.(H[:, last]); colormap=:viridis, colorrange=(0, 1))
panel(2, 1, "Perméabilité Ks (m/h)", o["Ks"]; colormap=:cividis)
m = maximum(abs, o["g"])
ax = panel(2, 2, "Gradient pour log Ks", o["g"]; colormap=:balance, colorrange=(-m, m))
I = CartesianIndices((nx, nz))[o["sensors"]]
scatter!(ax, [x[i[1]] for i in I], [z[i[2]] for i in I]; color=:white, strokecolor=:black, strokewidth=1, markersize=7, label="capteurs")
axislegend(ax; position=:rb, labelsize=11)
save(joinpath(@__DIR__, "richards_enzyme.png"), fig; px_per_unit=3)
