#!/usr/bin/env julia
# helpers/cmame/stability/spectrum.jl  (Claude, 19 Dec 2026; no src change)
#
# Spectral/stability check asked for in the ChatGPT review (section 5): for the three-level
# operators of 1DsismoTime (SH, 1-D) and 2DacousticTime, assembled on a periodic grid
# (homogeneous and heterogeneous media), write the scheme as
#     B₊ (u^{n+1} + u^{n-1}) + B₀ u^n = 0   (B₋ = B₊ checked),
# and, with the hat in time ((1,-2,1) on the mass, (1,10,1)/12 on the stiffness),
#     K = B₀ + 2B₊ ,  M = B₊ - K/12   (so that M ü + K u = 0 semi-discretely, up to Δt²).
# Reports: asymmetry of M and K, min eigenvalue of sym(M), spectrum of M⁻¹K (imaginary
# part, min real part), and the CFL limit implied by the spectrum
#     |ξ| = 1 ⇔ λ Δt²-scaled eigenvalues of B₊⁻¹B₀ in [-2, 2].
# Usage: julia --project=. -t 4 helpers/cmame/stability/spectrum.jl

include(joinpath(@__DIR__, "..", "cmame_common.jl"))
using LinearAlgebra, Printf

# mixtures: linear combination of affine coefficient recipes (recipes are affine since 17 Dec 2026)
const ACR = flexOPT.AffineCoefficientRecipe
Base.:*(a::Real, r::ACR) = ACR(r.vars, a .* r.weights, a * r.constant)
function Base.:+(a::ACR, b::ACR)
    d = Dict{Any,Float64}()
    for (v, w) in zip(a.vars, a.weights); d[v] = get(d, v, 0.0) + w; end
    for (v, w) in zip(b.vars, b.weights); d[v] = get(d, v, 0.0) + w; end
    ks = collect(keys(d)); ACR(Any[k for k in ks], [d[k] for k in ks], a.constant + b.constant)
end

cm_equation(id) = only(filter(e -> e.equation == id, EQUATIONS))
cm_scenario(name) = only(filter(s -> s.name == name, MATERIAL_SCENARIOS))

const SCHEMES = [cm_scheme("FD3", 3, :FD), cm_scheme("OPT3", 3, :OPT), cm_scheme("OPT5", 5, :OPT)]
mixScheme(d) = cm_scheme("OPT5mix", 5, :OPT; parts=cm_mixture_parts(5, d))

function blocks(numeric, equation, scenario, n, dx, dt)
    d = equation.space_dimension
    N = n^d
    lin(I) = 1 + sum((mod(I[j], n)) * n^(j - 1) for j in 1:d)
    B = Dict(τ => zeros(N, N) for τ in (-1, 0, 1))
    for I in Iterators.product(ntuple(_ -> 0:n-1, d)...)
        centre = vcat(collect(I) .* dx, 0.0)
        mapping = cm_mapping(numeric, equation, scenario, centre, dx, dt)
        row = lin(I)
        for li in eachindex(numeric.offsets)
            off = numeric.offsets[li]
            c = real(evaluate_coefficient(numeric.lhs[li, 1, 1, 1], mapping))
            col = lin(ntuple(j -> I[j] + Int(off[j]), d))
            B[Int(off[end])][row, col] += c
        end
    end
    B
end

asym(A) = norm(A - A') / norm(A)

function analyse(eqid, scen, scheme, n; cfl=0.3)
    equation = cm_equation(eqid); scenario = cm_scenario(scen)
    # recipe on the dimensionless grid (Δx = 1, Δt = CFL/c; a recipe built at a small physical spacing is
    # ill-conditioned, Section 2.1.7 of the paper), material sampled on the periodic domain [0, 2π)^d
    c = characteristic_speed(equation); dx = 1.0; dt = cfl * dx / c; h = 2pi / n
    numeric = compile_recipe(cm_quiet(() -> cm_recipe(equation, scheme, dx; dt)))
    B = blocks(numeric, equation, scenario, n, h, dt * h)
    tsym = norm(B[1] - B[-1]) / norm(B[1])
    K = B[0] + 2B[1]; M = B[1] - K / 12
    λM = eigmin(Symmetric((M + M') / 2))
    ev = eigvals(M \ K)
    # three-level stability: ξ + 1/ξ = eigenvalue of -B₊⁻¹B₀ must be real in [-2, 2]
    s = eigvals(-(B[1] \ B[0]))
    stable = maximum(abs.(imag.(s))) < 1e-8 && maximum(abs.(real.(s))) <= 2 + 1e-8
    # growth per step: ξ = σ/2 ± sqrt(σ²/4 - 1) for each eigenvalue σ of -B₊⁻¹B₀
    ξmax = maximum(max(abs(σ / 2 + sqrt(complex(σ^2 / 4 - 1))), abs(σ / 2 - sqrt(complex(σ^2 / 4 - 1)))) for σ in s)
    # largest stable CFL from the spectrum at this CFL: dt² ω²_max ≤ 4/(1 - 4/12·...) is scheme
    # dependent; report max(ω² dt²) instead, with ω² = eig(M⁻¹K)/dt² (K, M scaled as built)
    @printf("%-16s %-22s %-8s  B₋=B₊ %.0e | asym M %.1e K %.1e | min eig sym(M) %+.2e | M⁻¹K: max|Im| %.1e, min Re %+.2e, max Re %.3f | ξ-test %s, max|ξ|-1 = %.1e\n",
        eqid, scen, scheme.name, tsym, asym(M), asym(K), λM, maximum(abs.(imag.(ev))), minimum(real.(ev)),
        maximum(real.(ev)), stable ? "stable" : "UNSTABLE", ξmax - 1)
    (; eqid, scen, scheme=scheme.name, tsym, asymM=asym(M), asymK=asym(K), minEigM=λM,
       maxImag=maximum(abs.(imag.(ev))), minRe=minimum(real.(ev)), maxRe=maximum(real.(ev)), stable, growth=ξmax - 1)
end

rows = []
for (eqid, n) in (("1DsismoTime", 64), ("2DacousticTime", 32)), scen in ("homogeneous", "same_wave_phase0", "short_material_phase0")
    d = cm_equation(eqid).space_dimension
    for scheme in vcat(SCHEMES, [mixScheme(d)])
        try
            push!(rows, analyse(eqid, scen, scheme, n))
        catch e
            println("$eqid $scen $(scheme.name): ", sprint(showerror, e)[1:min(end, 200)])
        end
    end
end
cm_write_csv(joinpath(CM_OUT, "stability_spectrum.csv"), rows)
