# Tilted interface: derivative with respect to ln σ of single nodes, adjoint (transposed matrix) against finite differences.
#   julia adjoint_tilted.jl <θ in degrees>
include("plane.jl"); using Random
θ = deg2rad(parse(Float64, length(ARGS) > 0 ? ARGS[1] : "15")); S = tiltedSchemes(); n = (13, 13); nv = (-sin(θ), 0.0, cos(θ)); rng = MersenneTwister(2)
d0 = nv[1]*6 + nv[3]*6.37; s0 = 0.01; φ = [nv[1]*(i-1) + nv[3]*(k-1) - d0 for i in 1:13, k in 1:13]
m1 = s0 .* exp.(0.5 .* randn(rng, n)); m2 = 320s0 .* exp.(0.1 .* randn(rng, n)); ref = (s0, 320s0)
build(a, b) = nitscheTilted(S, n, planeInterface(nv, d0), a, b; ref); Q = build(m1, m2)
pin(p) = (c = CartesianIndices(n)[p]; min(c[1]-1, 13-c[1], c[2]-1, 13-c[2]) < 3); fr = findall(.!vcat(repeat(pin.(Q.i1), 4), repeat(pin.(Q.i2), 4)))
A(q) = (q.K + im*q.M)[fr, fr]; B = A(Q); b = randn(rng, length(fr)); x = B\b; rec = randperm(rng, length(fr))[1:12]; d = 0.8x[rec]
g = zeros(ComplexF64, length(fr)); g[rec] = conj.(x[rec] - d); λ = transpose(B)\g; λs = B\g; J(C) = 0.5sum(abs2, (C\b)[rec] - d); K0 = A(build(zero(m1), zero(m2)))
@printf("asymetrie %.1e, %d inconnues\n", norm(B - transpose(B))/norm(B), length(fr))
for (side, target) in ((1, -0.5), (1, -2.5), (2, 0.5), (2, 2.5))
    I = argmin([4 < i < 10 && 4 < k < 10 ? abs(φ[i, k] - target) + 0.01i : Inf for i in 1:13, k in 1:13]); e = zeros(n); e[I] = (m1, m2)[side][I]
    dA = (side == 1 ? A(build(e, zero(m2))) : A(build(zero(m1), e))) - K0; h = 1e-3
    ga = -real(transpose(λ)*(dA*x)); gs = -real(transpose(λs)*(dA*x)); gf = (J(B + h*dA) - J(B - h*dA))/2h
    pert = side == 1 ? build(m1 + h*e, m2) : build(m1, m2 + h*e); lin = norm(A(pert) - B - h*dA)/norm(h*dA)
    @printf("theta=%.0f cote %d, noeud a %.1f maille de l'interface : adjoint %.6e, differences finies %.6e, ecart %.1e ; meme matrice %.2e ; linearite %.1e\n", rad2deg(θ), side, φ[I], ga, gf, abs(ga/gf-1), gs, lin); flush(stdout)
end
