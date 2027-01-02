# dev/crossTermOPT3/contacts.jl [patch] [eigen] [march]   (Claude-authored, Jan 2027)
#   FLEXOPT_PKG=1 julia --project=. dev/crossTermOPT3/contacts.jl
#
# helpers/cellOPT3Interfaces.jl, 2-D and 3-D:
#   patch  sloping interface, fields that the scheme must give exactly: linear displacement with continuous traction (welded);
#          constant pressure on a strained solid, and a translation against a linear χ (water). Largest residual of the inner rows.
#   eigen  eigenvalues ω² of the whole system: real and >= 0, hence no growth; largest Courant number (on the fastest Vp)
#   march  (ENV DIMENSION, CASE: only this one) 12,000 steps from noise at Courant 0.4, relief on the contact
using flexOPT, LinearAlgebra, SparseArrays, Printf, Random
for f in ("cellOPT3.jl", "cellOPT3Interfaces.jl", "ghostFreeSurface.jl"); include(joinpath(@__DIR__, "..", "..", "helpers", f)); end
const rock, soft, sea = (2.7, 1.732, 1.0), (1.8, 1.7, 0.4), (1.0, 1.5, 0.0)
arrays(m, n) = m[3] == 0 ? (fill(m[1], n), fill(m[1] * m[2]^2, n)) : (fill(m[1], n), fill(m[1] * (m[2]^2 - 2m[3]^2), n), fill(m[1] * m[3]^2, n))
function build(below, above, n, φ; cross=true, top=false, wobble=0.0, kw...)
    D = length(n); axes = ntuple(d -> collect(1.0:n[d]), D); vary(m) = (rng = MersenneTwister(2); Tuple(a .* (1 .+ wobble .* rand(rng, n...)) for a in arrays(m, n)))
    a = (; kind=:solid, material=vary(below), level=φ); free(p...) = p[end] - (n[end] - 2.3)
    b = above[3] == 0 ? (; kind=:water, material=vary(above), level=(p...) -> -φ(p...)) : (; kind=:solid, material=vary(above), level=(p...) -> -φ(p...))
    top && above[3] == 0 && (b = (; b..., surface=[c[D] == n[D] for c in CartesianIndices(n)]))
    top && above[3] > 0 && (b = (; b..., level=(p...) -> max(-φ(p...), free(p...)), free, foot=(p, h) -> _ghostFootPoint(free, p, h)))
    CellOPT3.coupled(axes, [a, b], [(1, 2, φ)]; cross, kw...)
end
tasks = isempty(ARGS) ? ["patch", "eigen", "march"] : ARGS
if "patch" in tasks
    for D in (2, 3)
        n = ntuple(_ -> D == 2 ? 24 : 17, D); nn = D == 2 ? [-0.3, 1.0] : [-0.3, 0.2, 1.0]; nn ./= norm(nn); at = D == 2 ? [12.3, 12.1] : [9.1, 9.2, 9.3]
        φ(p...) = dot(nn, collect(p) .- at); X = [collect(float.(Tuple(c))) .- at for c in CartesianIndices(n)][:]; N = length(X)
        inner(s, b) = (w = vec([all(6 <= c[d] <= n[d] - 5 for d in 1:D) for c in CartesianIndices(n)])[vec(s.own[b])]; length(s.range[b]) == length(w) ? s.range[b][w] : s.range[b][repeat(w, D)])
        stress(m, G) = (μ = m[1] * m[3]^2; λ = m[1] * m[2]^2 - 2μ; λ * tr(G) * I(D) + μ * (G + G')); H = randn(MersenneTwister(4), D, D)
        vectors(G) = vcat([[dot(G[i, :], x) for x in X] for i in 1:D]...)
        # G_above = G + a nnᵀ with continuous traction
        a = hcat([stress(soft, e * nn') * nn for e in eachcol(Matrix(1.0I, D, D))]...) \ (stress(rock, H) * nn - stress(soft, H) * nn)
        s = build(rock, soft, n, φ; cross=false); x = s.unknown([vectors(H), vectors(H + a * nn')]); r = s.K * x; I1 = [inner(s, 1); inner(s, 2)]
        @printf("PATCH %dD welded: residual %.1e (single terms %.1e)\n", D, maximum(abs, r[I1]), maximum(abs, x) * maximum(abs, s.K))
        s = build(rock, sea, n, φ; cross=false); G = -I(D) / (rock[1] * (D * (rock[2]^2 - 2rock[3]^2) + 2rock[3]^2))              # σ = -1: pressure 1
        C = s.M[s.range[1], s.range[2]]; x = s.unknown([vectors(G), ones(N)]); r = s.K[s.range[1], s.range[1]] * x[s.range[1]] - C * x[s.range[2]]
        t = randn(MersenneTwister(5), D); x2 = s.unknown([vcat([fill(t[d], N) for d in 1:D]...), [sea[1] * dot(t, nn) * dot(nn, y) for y in X]]); r2 = s.K * x2
        @printf("PATCH %dD water: residual of the solid %.1e, of the water %.1e\n", D, maximum(abs, r[inner(s, 1)]), maximum(abs, r2[inner(s, 2)]))
    end
end
if "eigen" in tasks
    for D in (2, 3), (below, above, name) in ((rock, soft, "rock-soft"), (soft, sea, "soft-water"), (rock, sea, "rock-water")), cross in (false, true), (slope, offset) in ((0.0, 0.0), (0.0, 0.02), (0.0, 0.5), (0.25, 0.3)), top in (false, true)
        D == 3 && slope == 0 && offset in (0.0, 0.02) && !top && continue
        n = D == 2 ? (14, 14) : (7, 7, 9); mid = D == 2 ? 7 : 4; φ(p...) = p[end] - mid - offset - slope * (p[1] - n[1] / 2)
        s = build(below, above, n, φ; cross, top, wobble=0.3); w = eigvals(Matrix(s.M) \ Matrix(s.K)); big = maximum(abs, w)
        @printf("EIGEN %dD %-10s slope %.2f offset %.2f top %d cross %d: smallest Re ω² %8.1e, largest |Im ω²| %.1e (over the largest), stable up to Courant %.2f\n", D, name,
            slope, offset, top, cross, minimum(real, w) / big, maximum(abs ∘ imag, w) / big, sqrt(6 / big) * sqrt(1.3) * max(below[2], above[2])); flush(stdout)
    end
end
if "march" in tasks
    for (D, n) in ((2, (50, 36)), (3, (9, 9, 10))), (below, above, name) in ((soft, sea, "soft-water"), (rock, soft, "rock-soft"))
        get(ENV, "CASE", name) == name || continue
        get(ENV, "DIMENSION", string(D)) == string(D) || continue
        φ(p...) = p[end] - n[end] * 0.45 - (D == 2 ? 3sin(p[1] / 6) : 1.2sin(p[1] / 3) * cos(p[2] / 3))
        s = build(below, above, n, φ; top=true, wobble=0.1); u0 = randn(MersenneTwister(1), size(s.K, 1)); dt = 0.4 / 1.05 / max(below[2], above[2]); early = late = 0.0
        t0 = time(); r = CellOPT3.march(s, dt, 12_000; start=(u0, u0), tol=1e-9, each=(k, x) -> (p = norm(x); k <= 1000 && (early = max(early, p)); k > 11_000 && (late = max(late, p))))
        @printf("MARCH %dD %-10s 12000 steps: largest norm %.3e in the first 1000, %.3e in the last 1000; at most %d iterations, %.0f s\n", D, name, early, late, r.iterations, time() - t0); flush(stdout)
    end
end
