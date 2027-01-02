# dev/crossTermOPT3/growth.jl   (Claude-authored, Jan 2027)
#   FLEXOPT_PKG=1 julia --project=. dev/crossTermOPT3/growth.jl [rows] [cells] [calm] [march]
#
# Does anything grow over long marches in variable media (question of 1 Jan 2027)?
#   rows   growth per step of the OPT3 rows of src/, without and with CrossTermOPT3: they do grow, from the eigenvalues
#   cells  helpers/cellOPT3.jl on the same media: smallest eigenvalues of K and M, largest ω² (the march is stable if
#          K >= 0, M > 0 and ω² Δt² < 6, so up to the Courant number sqrt(6 / (ω² h²/Vp²)))
#   calm   the same in 3-D where the full correction touches the reduced one (correctedPart), 10³ nodes
#   march  (ENV DIMENSION=2|3: only these) 12,000 steps from noise at Courant 0.4, 2-D and 3-D: relief over a variable medium; water over soft sediment
using Printf, Random
include(joinpath(@__DIR__, "opt3.jl"))
for f in ("cellOPT3.jl", "ghostFreeSurface.jl"); include(joinpath(@__DIR__, "..", "..", "helpers", f)); end
const X = flexOPT.CrossTermOPT3
"Largest growth of one step of the (1,10,1)/12 march."
function growth(K, M, dt)
    maximum(eigvals(Matrix(M) \ Matrix(K))) do w
        q = w * dt^2; b = 2 - q / (1 + q / 12); r = sqrt(Complex(b^2 / 4 - 1)); max(abs(b / 2 + r), abs(b / 2 - r)) - 1
    end
end
"(ρ, λ, μ) and the largest Vp; the last axis is the vertical."
function media(name, n, r)
    rng = MersenneTwister(3); D = length(n); nodes = CartesianIndices(n); up(I) = I[D] > n[D] ÷ 2
    s(p) = sum(sin(2π * (p[d] - 1) / n[d] * (1 + d % 2) + d) for d in 1:D) / D
    vs = [1 + 0.3s(Tuple(I)) for I in nodes]; ρ = [1 + 0.2s(Tuple(I) .+ 3) for I in nodes]; vp = r .* vs
    name == "random" && (vs = 1 .+ 0.8rand(rng, n...); ρ = 1 .+ rand(rng, n...); vp = r .* vs)
    name == "jump" && (vs = [up(I) ? 0.4 : 1.0 for I in nodes]; vp = fill(r, n); ρ = ones(n))
    name == "water" && (vs = [up(I) ? 0.0 : 0.4 for I in nodes]; vp = [up(I) ? 1.5 : 1.7 for I in nodes]; ρ = [up(I) ? 1.0 : 1.8 for I in nodes])
    name == "steps" && (ρ = [1.24^(I[1] % 4 < 2 ? 1 : 0) for I in nodes]; vs = ones(n); vp = fill(r, n))         # just under the contrast of correctedPart
    name == "grain" && (ρ = ones(n); ρ[(n .÷ 2)...] = 0.2; vs = ones(n); vp = fill(r, n))
    (ρ, ρ .* (vp .^ 2 .- 2vs .^ 2), ρ .* vs .^ 2), maximum(vp)
end
cellSystem(m, n, surface; cross) = CellOPT3.system(m, surface, ntuple(d -> collect(1.0:n[d]), length(n)); cross, foot=(p, h) -> _ghostFootPoint(surface, p, h))
function report(D, r, name, n, surface)
    m, v = media(name, n, r)
    for cross in (false, true)
        s = cellSystem(m, n, surface; cross); K, M = Symmetric(Matrix(s.K)), Symmetric(Matrix(s.M)); k = eigvals(K); w = eigmax(Symmetric(Matrix(K)), Symmetric(Matrix(M))) 
        @printf("CELLS %dD Vp/Vs %.2f %-7s %-9s cross %d: K smallest/largest %8.1e, M smallest/ρ %.3f, stable up to Courant %.2f\n", D, r, name,
            surface === nothing ? "box" : "surface", cross, k[1] / k[end], eigmin(M) / minimum(m[1]), sqrt(6 / w) * v)
    end
end
eigmax(K::Symmetric, M::Symmetric) = maximum(eigvals(K, M)); eigmin(M) = LinearAlgebra.eigmin(M)
tasks = isempty(ARGS) ? ["rows", "cells", "calm", "march"] : ARGS
list = [(r, name) for r in (1.732, 4.33) for name in ("smooth", "random", "jump", "water") if !(name == "water" && r < 4)]
if "rows" in tasks
    for D in (2, 3), (r, name) in list
        n = ntuple(_ -> D == 2 ? 16 : 6, D); m, v = media(name, n, r); A = opt3Matrices(opt3Recipe(ntuple(_ -> 1.0, D)), m)
        C = X.correction(m, ntuple(_ -> 1.0, D); periodic=true); dt = 0.4 / v
        @printf("ROWS  %dD Vp/Vs %.2f %-7s growth per step at Courant 0.4: %.1e, with the cross terms %.1e\n", D, r, name, growth(A.K, A.M, dt), growth(A.K + C.K, A.M + C.M, dt))
    end
end
slope(D) = D == 2 ? ((a, b) -> b - 0.2a - 9.3) : ((a, b, c) -> c - 0.2a - 3.1)
"cells" in tasks && for D in (2, 3), (r, name) in list, surface in (nothing, slope(D))
    surface !== nothing && name == "water" && continue
    report(D, r, name, ntuple(_ -> D == 2 ? 16 : 6, D), surface)
end
"calm" in tasks && for name in ("steps", "grain"); report(3, 4.33, name, (9, 9, 9), nothing); end
"march" in tasks && for (D, name, n) in ((2, "smooth", (60, 40)), (2, "water", (60, 40)), (3, "smooth", (10, 10, 10)), (3, "water", (10, 10, 10)))
    isempty(get(ENV, "DIMENSION", "")) || D == parse(Int, ENV["DIMENSION"]) || continue
    m, v = media(name, n, 4.33); surface = name == "water" ? nothing : D == 2 ? ((a, b) -> b - 30.3 - 4sin(a / 7)) : ((a, b, c) -> c - 7.3 - 1.2sin(a / 3) * cos(b / 3))
    s = cellSystem(m, n, surface; cross=true); rng = MersenneTwister(1); u0 = randn(rng, size(s.K, 1)); dt = 0.4 / v
    early = late = 0.0
    CellOPT3.march(s, dt, 12_000; start=(u0, u0), tol=1e-9, each=(k, x) -> begin
        p = sqrt(dot(x, s.K * x)); k <= 1000 && (early = max(early, p)); k > 11_000 && (late = max(late, p))
    end)
    @printf("MARCH %dD %-7s 12000 steps: largest strain energy^½ %.4e in the first 1000 steps, %.4e in the last 1000\n", D, name, early, late)
    flush(stdout)
end
