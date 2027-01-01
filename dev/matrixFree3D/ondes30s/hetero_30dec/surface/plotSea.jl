# Seafloor traces of sea3D.jl: raw, one scale per component; flat seafloor and ridge
using CairoMakie, Serialization
d = deserialize(joinpath(@__DIR__, "outputs", "sea3D.jls")); f = Figure(size=(1300, 900)); t = (1:size(d.out[("flat", :none)], 3)) .* d.dt
for (r, nm) in enumerate(("flat", "ridge")), (c, (k, C)) in enumerate(((3, "Z"), (1, "R"), (2, "T")))
    ax = Axis(f[r, c]; title="$nm seafloor, $C", xlabel="time (s), source peak at 30 s", ylabel="distance (km)"); m = maximum(abs, d.out[("flat", :none)][k, :, :])
    for (md, co, lw) in ((:none, :black, 1.6), (:mass, :dodgerblue, 1.2), (:osc, :red, 1.2)), (j, I) in enumerate(d.recs); lines!(ax, t, (I[1] - d.sx) * d.h .+ 45 .* d.out[(nm, md)][k, j, :] ./ m; color=co, linewidth=lw, label=Dict(:none => "no water", :mass => "mass load", :osc => "oscillator")[md]); end
    r == 1 && c == 3 && axislegend(ax; unique=true, position=:rt); xlims!(ax, 40, 230)
end
save(joinpath(@__DIR__, "outputs", "sea3D.png"), f; px_per_unit=2)
