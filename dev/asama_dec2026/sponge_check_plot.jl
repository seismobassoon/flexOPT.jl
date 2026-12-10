# dev/asama_dec2026/sponge_check_plot.jl -- figure of sponge_check.jl (reads outputs/sponge_check{,_off}.log)
using CairoMakie
out = joinpath(@__DIR__, "outputs")
function tab(f)
    rows = [split(l) for l in eachline(joinpath(out, f)) if occursin(r"^\s+\d+\.\d\d\s+\d", l)]
    [parse(Float64, r[i]) for r in rows, i in 1:3]
end
a = tab("sponge_check.log")[2:end, :]; b = tab("sponge_check_off.log")[2:end, :]
fig = Figure(size=(760, 440))
ax = Axis(fig[1, 1]; yscale=log10, xlabel="time (s)", ylabel="max |u| inside the physical box",
    title="8 km OPT3 box, point force (Ricker 1 Hz), 8-cell absorbing layer on all faces", titlesize=13)
vspan!(ax, 0, 1.6; color=(:gray, 0.15)); ylims!(ax, 1e-9, 1e-6)
text!(ax, 0.1, 3e-9; text="direct wave\n(identical)", fontsize=11)
scatterlines!(ax, a[:, 1], a[:, 2]; label="velocity sponge (new default)")
scatterlines!(ax, a[:, 1], a[:, 3]; marker=:rect, label="Cerjan on displacement (old)")
lines!(ax, b[:, 1], b[:, 2]; color=:gray, linestyle=:dash, label="no absorber")
axislegend(ax; position=:rt, labelsize=11)
save(joinpath(out, "sponge_check.png"), fig; px_per_unit=2)
