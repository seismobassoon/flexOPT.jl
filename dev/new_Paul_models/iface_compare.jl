# dev/new_Paul_models/iface_compare.jl -- OPT5 seismograms with the surface/CMB cut on the PREM circles vs on the
# StagYY topography (PAUL_STAGYY_IFACE=1), same model and source: raw vertical traces, wiggles, no normalisation.
#   julia --project=. dev/new_Paul_models/iface_compare.jl <circle.jld2> <iface.jld2> <tag>
using JLD2, CairoMakie, Printf, LinearAlgebra
fa, fb, tag = ARGS[1], ARGS[2], get(ARGS, 3, "cmp")
A = JLD2.load(fa); B = JLD2.load(fb)
t = A["time"]; ua = Float64.(A["uVert"]); ub = Float64.(B["uVert"])
@assert size(ua) == size(ub)
nst = size(ua, 2); ang = 2.0 .* (0:nst-1)
@printf("whole section: |u_iface − u_circle| / |u_circle| = %.4f\n", norm(ub .- ua) / norm(ua))
for a in 10:20:170
    j = findfirst(==(a), ang); j === nothing && continue
    @printf("  %3d°: relative difference %.4f, max |Δu| / max |u| = %.4f\n", a, norm(ub[:, j] .- ua[:, j]) / norm(ua[:, j]),
        maximum(abs.(ub[:, j] .- ua[:, j])) / maximum(abs.(ua[:, j])))
end
sel = [findfirst(==(a), ang) for a in 0:10:180 if findfirst(==(a), ang) !== nothing]
g = 5.0 / maximum(abs.(ua[:, sel[2:end]]))   # one common gain for every trace from 10° (raw amplitudes kept; 0° clipped)
sel0 = sel
fig = Figure(size = (900, 1100))
ax = Axis(fig[1, 1], xlabel = "time (s)", ylabel = "angle from the station 0 (°)",
    title = "OPT5 vertical ($tag): black circles cut, red StagYY topography cut, blue 5 × difference")
for j in sel[2:end]
    lines!(ax, t, ang[j] .+ g .* ua[:, j], color = :black, linewidth = 0.8)
    lines!(ax, t, ang[j] .+ g .* ub[:, j], color = (:red, 0.8), linewidth = 0.6)
    lines!(ax, t, ang[j] .- 4 .+ 5g .* (ub[:, j] .- ua[:, j]), color = (:blue, 0.7), linewidth = 0.5)
end
out = joinpath(@__DIR__, "outputs", "synthetics", "iface_vs_circle_$(tag).png"); mkpath(dirname(out))
save(out, fig; px_per_unit = 2); println("saved ", out)
