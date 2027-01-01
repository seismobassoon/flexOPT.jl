#!/usr/bin/env julia
# dev/crossTermOPT3/test.jl -- tests of crossTermOPT3.jl against the OPT3 operator built by src/
#
#   julia --project=. dev/crossTermOPT3/test.jl          everything
#   julia --project=. dev/crossTermOPT3/test.jl 2 0      2-D P-SV only, supplementaryOrder = 0 only
#
# supplementaryOrder = 0: the plain operator is exactly the one of the derivation and the order must be 4.
# supplementaryOrder = 2 (most scripts of dev/ and helpers/): its weights differ slightly and depend on Δt, a small error of
# order 2 is left; only the gain is tested.
using Test, Printf, Random, LinearAlgebra, SparseArrays
include("crossTermOPT3.jl"); include("opt3.jl")
const X = CrossTermOPT3
const DIMS = isempty(ARGS) ? (2, 3) : (parse(Int, ARGS[1]),)
const SUPPLEMENTARY = length(ARGS) < 2 ? (0, 2) : (parse(Int, ARGS[2]),)
const RATIOS = (sqrt(3), 3.0, 4.33, 6.0)                                  # Vp/Vs

uniform(D, n, r) = (ones(ntuple(_ -> n, D)), fill(r^2 - 2, ntuple(_ -> n, D)), ones(ntuple(_ -> n, D)))    # ρ = μ = 1, λ

"D×D symbol of a translation-invariant matrix on an n^D grid (any phase θ per node, read from the row of the central node)."
function symbol(A, D, n, θ)
    L = LinearIndices(ntuple(_ -> n, D)); C = CartesianIndices(L); c = cld(n, 2); row = L[ntuple(_ -> c, D)...]
    At = sparse(A'); s = zeros(ComplexF64, D, D)
    for i in 1:D, p in nzrange(At, D * (row - 1) + i)
        k = mod1(rowvals(At)[p], D); o = Tuple(C[(rowvals(At)[p]-k)÷D+1]) .- c
        s[i, k] += nonzeros(At)[p] * cis(dot(o, θ))
    end
    return s
end
directions(D) = D == 2 ? [[cospi(t), sinpi(t)] for t in range(0, 1 / 2, 19)] :
    [[sinpi(p) * cospi(t), sinpi(p) * sinpi(t), cospi(p)] for p in range(0, 1 / 2, 9) for t in range(0, 1 / 2, 9)]

"Largest relative error of the S and P speeds over the directions, at Gs points per S wavelength on the coarsest axis."
function speedError(K, M, D, n, r, h, G)
    es = ep = 0.0
    for d in directions(D)
        k = 2π / (G * maximum(h)) .* d
        v = sqrt.(abs.(eigvals(Hermitian(symbol(K, D, n, k .* h)), Hermitian(symbol(M, D, n, k .* h))))) ./ norm(k)
        es = max(es, maximum(abs, v[1:D-1] .- 1)); ep = max(ep, abs(v[D] / r - 1))
    end
    return es, ep
end

"Relative error of the response to a force of wavenumber k at frequency ω (between the P and S resonances), worst direction."
function responseError(base, C, D, n, r, G; corrected=true, ends=true)
    worst = 0.0
    for d in directions(D), e in 1:D
        k = 2π / G .* d; ω² = 2.0 * dot(k, k); s(A) = symbol(A, D, n, k)
        exact = (r^2 - 1) .* k * k' + (dot(k, k) - ω²) * I
        f = ComplexF64.(1:D .== e); u = exact \ f
        A = s(base.K) - ω² * s(base.M) + (corrected ? s(C.K) - ω² * s(C.M) : zero(s(C.K)))
        g = s(base.G) * (ends ? f + s(C.S) * f : f); ũ = A \ g
        worst = max(worst, norm((ends ? ũ + s(C.S)' * ũ : ũ) - u) / norm(u))
    end
    return worst
end
"Exact periodic field u, force f = ρu - ∇·σ(u) (ω² = -1) and medium (ρ, λ, μ) on n^D nodes."
function manufactured(D, n)
    a = [(1, 2, 1), (2, -1, 1), (1, 1, -2)]; φ = (0.3, 1.1, 2.0); q = (1, 1, 1)[1:D]; s = ntuple(_ -> n, D)
    u, f = zeros(D, s...), zeros(D, s...); ρ, λ, μ = zeros(s), zeros(s), zeros(s)
    for I in CartesianIndices(s)
        x = [2π * (I[i] - 1) / n for i in 1:D]; c, t = cos(dot(q, x)), sin(dot(q, x))
        ρ[I] = 2 + 0.3c; μ[I] = 1 + 0.5c; λ[I] = 8 - 2c; dμ, dλ = -0.5t .* q, 2t .* q
        k = [collect(a[i][1:D]) for i in 1:D]; θ = [dot(k[i], x) + φ[i] for i in 1:D]
        du = [-k[i][j] * sin(θ[i]) for i in 1:D, j in 1:D]                     # ∂_j u_i
        ddu(i, j, l) = -k[i][j] * k[i][l] * cos(θ[i]); div = tr(du)
        for i in 1:D
            u[i, I] = cos(θ[i])
            f[i, I] = ρ[I] * u[i, I] - dλ[i] * div - sum(λ[I] * ddu(l, l, i) + dμ[l] * (du[i, l] + du[l, i]) + μ[I] * (ddu(i, l, l) + ddu(l, i, l)) for l in 1:D)
        end
    end
    return u, f, (ρ, λ, μ)
end
order(e) = log2(e[end-1] / e[end])
line(name, e) = @printf("   %-38s %s   order %.1f\n", name, join((@sprintf("%.2e", x) for x in e), "  "), order(e))

@testset "$(D)-D, supplementaryOrder $supplementary" for D in DIMS, supplementary in SUPPLEMENTARY
    println("== $D-D, supplementaryOrder = $supplementary"); flush(stdout); n = 5; h1 = ntuple(_ -> 1.0, D); exactOrder = supplementary == 0
    recipe = opt3Recipe(h1; supplementary, dt=exactOrder ? 1.0 : 0.1)

    @testset "coefficients of the 23 Dec prototype (crossFix.jl)" begin
        for r in RATIOS
            λ, μ, ρ = r^2 - 2, 1.0, 1.0; a, b, c = λ + 2μ, λ + μ, μ; α = X.alpha(λ, μ, 1, 1)
            @test -2α * b ≈ b^2 / (6 * (a + c))                 # g
            @test -2α * ρ ≈ ρ * b / (6 * (a + c))               # s
            @test -2α * (b + c) ≈ b * (b + c) / (6 * (a + c))   # t
        end
    end

    println("  speed errors at 10, 20, 40 points per wavelength, worst direction")
    @testset "homogeneous, Vp/Vs = $(round(r; digits=2))" for r in RATIOS
        m = uniform(D, n, r); base = opt3Matrices(recipe, m); C = X.correction(m, h1; periodic=true)
        @test norm(C.K - C.K') < 1e-12 * norm(C.K) && norm(C.M - C.M') < 1e-12 * norm(C.M)
        @test norm(C.K * ones(D * n^D), Inf) < 1e-12 && norm(C.M * ones(D * n^D), Inf) < 1e-12        # uniform translation
        Gs = (10, 20, 40)
        e0 = [speedError(base.K, base.M, D, n, r, h1, G) for G in Gs]; e1 = [speedError(base.K + C.K, base.M + C.M, D, n, r, h1, G) for G in Gs]
        @printf("  Vp/Vs = %.2f\n", r); line("S, OPT3", first.(e0)); line("S, corrected", first.(e1)); line("P, OPT3", last.(e0)); line("P, corrected", last.(e1))
        @test order(first.(e0)) < 2.2
        exactOrder && @test order(first.(e1)) > 3.8 && order(last.(e1)) > 3.8
        @test first(e1[1]) < first(e0[1]) / (D == 2 ? 30 : 15)
        q0 = [responseError(base, C, D, n, r, G; corrected=false, ends=false) for G in Gs]
        q1 = [responseError(base, C, D, n, r, G; ends=false) for G in Gs]; q2 = [responseError(base, C, D, n, r, G) for G in Gs]
        line("response to a force, OPT3", q0); line("... K and M corrected only", q1); line("... with source() and field()", q2)
        exactOrder ? (@test order(q1) < 2.2 && order(q2) > 3.8) : (@test q2[1] < q1[1] && q1[1] < q0[1])
    end

    exactOrder && @testset "different spacings" begin
        r = 4.33; h = D == 2 ? (1.0, 0.6) : (1.0, 0.8, 0.6)
        m = uniform(D, n, r); base = opt3Matrices(opt3Recipe(h; supplementary), m); C = X.correction(m, h; periodic=true)
        e0 = [first(speedError(base.K, base.M, D, n, r, h, G)) for G in (10, 20, 40)]; e1 = [first(speedError(base.K + C.K, base.M + C.M, D, n, r, h, G)) for G in (10, 20, 40)]
        println("  spacings $h, Vp/Vs = 4.33"); line("S, OPT3", e0); line("S, corrected", e1)
        @test order(e1) > 3.8
    end

    @testset "variable medium" begin
        # (K - ω²M) u = G f with ω² = -1 (no resonance), periodic box of side 2π, Vp/Vs between 2.4 and 4.7
        ns = D == 2 ? (16, 32, 64) : (8, 12, 16); e0, e1 = Float64[], Float64[]
        for n in ns
            h = ntuple(_ -> 2π / n, D); u, f, m = manufactured(D, n)
            base = opt3Matrices(recipe, m; spacing=h[1]); C = X.correction(m, h; periodic=true)
            push!(e0, norm((base.K + base.M) \ (base.G * vec(f)) - vec(u)) / norm(u))
            push!(e1, norm(X.field(C, (base.K + C.K + base.M + C.M) \ (base.G * X.source(C, vec(f)))) - vec(u)) / norm(u))
        end
        rate(e) = log(e[end-1] / e[end]) / log(ns[end] / ns[end-1])
        @printf("  variable medium, n = %s: OPT3 %s (order %.1f), corrected %s (order %.1f)\n", ns, join((@sprintf("%.1e", x) for x in e0), " "), rate(e0), join((@sprintf("%.1e", x) for x in e1), " "), rate(e1))
        @test e1[end] < e0[end] && rate(e1) > 1.7
    end

    exactOrder && @testset "stability, strong contrasts" begin
        # growth = max |Im ω| / max |ω| over the modes of -ω² M u + K u = 0. Plain OPT3 itself is not zero: its K is not symmetric in a variable medium
        n = D == 2 ? 14 : 6; s = ntuple(_ -> n, D); rng = MersenneTwister(1); vp(q, μ) = μ .* (q .^ 2 .- 2)
        growth(K, M) = (ω = sqrt.(complex.(eigvals(Matrix(M) \ Matrix(K)))); maximum(abs ∘ imag, ω) / maximum(abs, ω))
        layer = [n ÷ 3 < I[D] <= 2n ÷ 3 for I in CartesianIndices(s)]
        media = Any[]
        for σ in (0.5, 1.0); μ = exp.(σ .* randn(rng, s...)); push!(media, "random, σ(log μ) = $σ" => (1 .+ rand(rng, s...), vp(1.5 .+ 3.5rand(rng, s...), μ), μ)); end
        for (q1, q2, c) in ((1.8, 4.33, 4.0), (4.33, 4.33, 4.0), (6.0, 6.0, 4.0), (4.33, 1.8, 20.0), (6.0, 6.0, 20.0)); μ = ifelse.(layer, 1.0, c); push!(media, "layer, Vp/Vs $q2 in $q1, μ × $c outside" => (ifelse.(layer, 1.0, 1.3), vp(ifelse.(layer, q2, q1), μ), μ)); end
        for (name, m) in media
            base = opt3Matrices(recipe, m); C = X.correction(m, h1; periodic=true); sym(A) = Symmetric(Matrix(A + A') / 2)
            K0, K1, M1 = sym(base.K), sym(base.K + C.K), sym(base.M + C.M); g0, g1 = growth(base.K, base.M), growth(base.K + C.K, base.M + C.M)
            @printf("  %-44s growth %.0e -> %.0e, smallest eigenvalue: K/max %.0e -> %.0e, M %.2f\n", name, g0, g1, eigmin(K0) / eigmax(K0), eigmin(K1) / eigmax(K1), eigmin(M1))
            @test g1 < g0 + (occursin("× 20", name) ? 3e-2 : 5e-3) && eigmin(M1) > 0        # with mean moduli in K: 0.2. Jumps × 20 belong to cut cells
            @test eigmin(K1) / eigmax(K1) > eigmin(K0) / eigmax(K0) - 5e-3
        end
    end

    @testset "cells left out" begin
        m = uniform(D, 6, 2.0); μ = copy(m[3]); μ[ntuple(_ -> 3, D)...] = 0; C = X.correction((m[1], m[2], μ), h1)
        id = D * (LinearIndices(μ)[ntuple(_ -> 3, D)...] - 1)
        @test nnz(C.K[id+1:id+D, :]) == 0 && nnz(C.K) > 0                      # node in the fluid: plain OPT3
        @test nnz(X.correction(m, h1; active=_ -> false).K) == 0
        Cn = X.correction(m, h1)                                                # box with ends: symmetric, no force on a rigid translation
        @test norm(Cn.K - Cn.K') < 1e-12 && norm(Cn.K * ones(D * 6^D), Inf) < 1e-12
    end
end
