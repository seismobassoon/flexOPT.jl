# ScS window: 14 km boxes against the sphere (PREM filled), raw traces of the whole band low-passed at 30 s, one scale.   plotScS.jl
using CairoMakie, Serialization, LinearAlgebra, Printf; src = read(joinpath(@__DIR__, "edges.jl"), String); empty!(ARGS); include_string(Main, src[1:findfirst("@printf(\"%-14s ScS, scheme", src)[1]-1], joinpath(@__DIR__, "edges.jl"))
f = Figure(size=(1200, 800)); sc = 1.6 / maximum(maximum(abs, S[j][w]) for j in 1:4)
for (n, (tag, nm)) in enumerate((("_sponge600", "sponge, 600 km (13.4 M nodes)"), ("_pml600small", "PML, 600 km (7.2 M nodes)"))); b = o("boxCMB_h14.0$tag.jls")
    ax = Axis(f[1, n]; title=nm, xlabel="time (s), source peak at 80 s", ylabel="distance (deg)", yticks=[8, 12, 16, 20]); for j in 1:4; lines!(ax, t, b.deg[j] .+ sc .* S[j]; color=:black, linewidth=2.2, label="sphere"); lines!(ax, t, b.deg[j] .+ sc .* lp(b.box[:, j]); color=:red, linewidth=1.3, label="3-D box"); end; xlims!(ax, 900, 1170); ylims!(ax, 5.5, 22.5); axislegend(ax; unique=true, position=:rt); end
Label(f[0, :], "SH, ScS and sScS, T ≥ 30 s, 14 km grid"); save(joinpath(@__DIR__, "outputs", "ScS_edges.png"), f; px_per_unit=2)
