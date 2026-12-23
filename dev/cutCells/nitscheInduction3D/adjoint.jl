# Symmetry of the matrix, reciprocity and derivative with respect to ln σ of 6 nodes: adjoint against finite differences.
include("nitscheInduction.jl"); using Random
S = inductionSchemes(); n = (7, 7, 7); a = 3.37; Np = prod(n); sc = 0.02; rng = MersenneTwister(1)
Q = nitscheInduction(S, n, a, sc, 320sc); B = Q.K + im*Q.M
inner(idx, o) = [o + (f-1)*49*length(idx) + (kk-1)*49 + (j-1)*7 + i for f in 1:4 for (kk, k) in enumerate(idx) if 1<k<7 for j in 2:6 for i in 2:6]
fr = vcat(inner(Q.i1, 0), inner(Q.i2, 196length(Q.i1))); B = B[fr, fr]
@printf("asymetrie : %.1e\n", norm(B - transpose(B))/norm(B))
sys(s1, s2) = (P = nitscheInduction(S, n, a, s1, s2); (P.K + im*P.M)[fr, fr])
b = randn(rng, length(fr)); x = B\b; rec = [5, 60, 90]; d = 0.8x[rec]; J(A) = 0.5sum(abs2, (A\b)[rec] - d)
g = zeros(ComplexF64, length(fr)); g[rec] = conj.(x[rec] - d); λ = transpose(B)\g; λs = B\g
for side in 1:2                      # σ of a whole side: M is not linear in σ through the weights, so dA by differences
    h = 1e-4; s(t) = side == 1 ? sys(sc*(1+t), 320sc) : sys(sc, 320sc*(1+t)); Ap, Am = s(h), s(-h); dA = (Ap - Am)/2h
    ga = -real(transpose(λ)*(dA*x)); gs = -real(transpose(λs)*(dA*x)); gf = (J(Ap) - J(Am))/2h
    @printf("dJ/dln sigma cote %d : adjoint %.6e, meme matrice %.6e, differences finies %.6e\n", side, ga, gs, gf)
end
