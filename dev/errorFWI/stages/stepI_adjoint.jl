# Step I1 -- discrete adjoint on a small box: water, flat sea floor, two dipping interfaces (contrasts of Marmousi), μ = μ_true (1 + Φ m), against
# finite differences of the misfit and the dot-product test. No inversion here.
include(joinpath(EF_DIR, "stages", "stepH_marmousi.jl")); include(joinpath(EF_DIR, "stages", "stepH_water.jl")); include(joinpath(EF_DIR, "lib", "adjointSH.jl")); using Random
const I_OUT = mkpath(joinpath(EF_OUT, "stepI"))
function smallCase(; T=60.0, spacing=8.0)
    S = Setup(72.0, 54.0, 0.1, 15.0, T, [(36.0, 18.0)], [[(12.0 + 8i, 8.0) for i in 0:6]; [(12.0 + 8i, 46.0) for i in 0:6]]); φ1(x, z) = cosd(4) * (z - 26.37) - sind(4) * (x - 36); φ2(x, z) = φ1(x, z) - 9.0
    vals = ((1.0, 1.0), (3.2, 1.1), (1.4, 1.05)); reg(x, z) = z < 6 - 1e-9 ? 0 : 1 + (φ1(x, z) > 0) + (φ2(x, z) > 0); v(x, z) = 1 + 0.05sin(x / 9) * cos(z / 7)
    G(D) = [(μ=gridOf(D, (x, z) -> a * v(x, z)), ρ=gridOf(D, (x, z) -> b)) for (a, b) in vals]; return S, Function[φ1, φ2], reg, G, Basis(S, spacing)
end
# the default for OPT5 + Nitsche keeps the run below 30 min: 2 single parameters, no frozen-continuation comparison
function adjointTest(s, kind; q=s === :OPT5w ? 4 : 2, T=60.0, nsingle=s === :OPT5w && kind === :ref ? 2 : 5, frozen=!(s === :OPT5w))
    S, φs, reg, G, B = smallCase(; T); D = lightDisc(efRecipe(N_EQ, s, N_Δ), S, 1.0; C=0.2); Φ = basisMatrix(B, D); K = size(Φ, 2); R = gridOf(D, reg); g0 = G(D)
    system(f; factor=false) = operatorSystem(D, 6.0, φs, R, [(μ=a.μ .* f, ρ=a.ρ) for a in g0], (μ=0.0, ρ=0.47, slow=0.1), s, kind, q; factor)
    src = gammaSource(D, S, S.src[1]); at(m) = (t = system(reshape(1 .+ Φ * m, D.g.nx, D.g.nz); factor=true); (t, forwardStore(t, srcRHS(t, src), freeIndex(t, [node(D, r) for r in S.rec]))...))
    rng = MersenneTwister(1); inner = [k for k in 1:K if 6 <= B.xs[mod1(k, length(B.xs))] <= 66 && 2 <= B.zs[fld1(k, length(B.xs))] <= 50]; m0 = zeros(K); m0[inner] = 0.05 .* randn(rng, length(inner)); d = at(zeros(K))[2]
    T0, u, U = at(m0); ir = freeIndex(T0, [node(D, r) for r in S.rec]); r = u - d; J(m) = 0.5sum(abs2, at(m)[2] - d); ta = @elapsed dAs = colourDerivatives(system, B, D, Φ, m0, T0.free); Λ = adjointStore(T0, r, ir); g = adjointGradient(dAs, U, Λ, K); println("cheap gradient against the direct one: ", norm(correlationGradient(dAs, U, Λ, K) - g) / norm(g))
    v = zeros(K); v[inner] = randn(rng, length(inner)); w = randn(rng, size(r)); w[:, 1:2] .= 0; Jv = linearised(T0, dAs, U, v, ir); Jw = adjointGradient(dAs, U, adjointStore(T0, w, ir), K); dot_ = abs(dot(Jv, w) - dot(v, Jw)) / abs(dot(v, Jw))
    fd(p; e=1e-3) = (8 * (J(m0 + e * p) - J(m0 - e * p)) - (J(m0 + 2e * p) - J(m0 - 2e * p))) / 12e; p1 = normalize(v); err1 = abs(fd(p1) / dot(g, p1) - 1); ks = shuffle(rng, inner)[1:nsingle]; E = [(p = zeros(K); p[k] = 1.0; fd(p)) for k in ks]; err2 = maximum(abs, E - g[ks]) / maximum(abs, E)
    fro = NaN
    if frozen && kind === :ref      # gradient with the continuation X frozen (∂X/∂μ dropped): X₀' ∂M X₀
        N0 = nitscheSim(D, φs, [(μ=a.μ .* reshape(1 .+ Φ * m0, D.g.nx, D.g.nz), ρ=a.ρ) for a in g0], s; opt=NOpt(; q), sea=(x, z) -> z - 6 + 1e-13); X0 = N0.sim.E
        sf(f) = (n = nitscheSim(D, φs, [(μ=a.μ .* f, ρ=a.ρ) for a in g0], s; opt=NOpt(; q), sea=(x, z) -> z - 6 + 1e-13, factor=false); a = [X0' * M * X0 for M in n.Mt]; (Ap=a[1], A0=a[2], Am=a[3])); gf = adjointGradient(colourDerivatives(sf, B, D, Φ, m0, T0.free), U, Λ, K); fro = norm(gf[inner] - g[inner]) / norm(g[inner])
    end
    row = (; scheme=s, kind, steps=D.nt, parameters=K, dot_product=dot_, fd_random_direction=err1, fd_single_parameters=err2, frozen_continuation=fro, misfit=J(m0) / (0.5sum(abs2, d)), derivative_matrices_s=ta)
    println(@sprintf("adj %-8s %-5s dot product %.1e  FD random direction %.1e  FD %d parameters %.1e  frozen X %.1e  relative misfit %.2e  dA %.0f s", s, kind, dot_, err1, nsingle, err2, fro, row.misfit, ta)); flush(stdout); return row
end
function adjointTests(cases=((:CONVcons, :none), (:CONVcons, :cond), (:OPT3w, :none), (:OPT3w, :cond), (:OPT3w, :ref), (:OPT5w, :none), (:OPT5w, :cond), (:OPT5w, :ref)))
    rows = [adjointTest(c...) for c in cases]; open(io -> (println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows)), joinpath(I_OUT, length(cases) == 8 ? "adjoint_tests.csv" : "adjoint_tests_" * join(join.(cases, "_"), "-") * ".csv"), "w")
end
