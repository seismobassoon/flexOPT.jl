# The 10 scalar kernels against src: rows of the 21-constant recipe (volume), random ρ, A, C, F, L, N at every node.
# The src recipe comes from the cache of dev/tiWaves_dec2026 (1.4 GB, minutes to build if absent).
include(joinpath(@__DIR__, "env.jl"))
t = @elapsed k = kernels(); @printf("kernels ready in %.0f s, %.2f MB\n", t, sizeof(k.full.G[1]) * 10 / 1e6)
recipe, ch, _ = elasticSetup(3)
Random.seed!(1); n = 7; sh = (n, n, n); r(a) = a .* (1 .+ 0.3 .* (rand(sh...) .- 0.5)); axis = (0.3, 0.5, 0.81)
p = (A=r(9.0), C=r(6.0), F=r(1.8), L=r(1.6), N=r(2.6)); ρ = r(1.0)
ref = tiAssemble(recipe, tiModels(ch.vars; p..., axis, inertia=ρ))
sys = regionalSystem(k, [tiRegion(sh, axis; p..., ρ)], [nothing])
NP = n^3; inner = [I for I in CartesianIndices(sh) if all(2 .<= Tuple(I) .<= n - 1)]; LI = LinearIndices(sh)
mine = [LI[I] + (e - 1) * NP for I in inner for e in 1:3]; theirs = [(LI[I] - 1) * 3 + e for I in inner for e in 1:3]
b = sys.blocks[1]; d(a, b) = maximum(abs, a - b) / maximum(abs, b)
@printf("difference with src: level n+1 %.1e, n %.1e, n-1 %.1e\n", d(b[3][mine, :], ref.A_unknown[theirs, :]),
    d(b[2][mine, :], ref.L_known[theirs, 3NP+1:6NP]), d(b[1][mine, :], ref.L_known[theirs, 1:3NP]))
@printf("force: %.1e\n", d(sys.force[mine, :], ref.R_force[theirs, :]))
