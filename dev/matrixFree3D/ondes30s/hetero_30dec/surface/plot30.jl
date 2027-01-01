# Record section, raw traces (one common scale): 3-D box h = 7 km and sphere.
using CairoMakie, Serialization
b = deserialize(joinpath(@__DIR__, "outputs", "box30_h7.0.jls")); m = maximum(abs, b.sphere); f = Figure(size=(1000, 600))
ax = Axis(f[1, 1]; xlabel="time (s), source peak at 80 s", ylabel="distance (deg)", title="SH, PREM, torque at 138.5 km, Ricker 40 s: raw traces, one scale"); xlims!(ax, 80, 850)
for j in 1:4; lines!(ax, b.ts, b.deg[j] .+ 1.8 .* b.sphere[:, j] ./ m; color=:black, linewidth=2.5, label="sphere"); lines!(ax, b.ts, b.deg[j] .+ 1.8 .* b.box[:, j] ./ m; color=:red, linewidth=1, label="3-D box, 7 km"); end
axislegend(ax; unique=true); save(joinpath(@__DIR__, "outputs", "section30_h7.png"), f; px_per_unit=2)
