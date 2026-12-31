# Checks of the corrected FD3 (src/elasticWave2D.jl) against the version before (elasticWave2D_before.jl). flexOPT is not loaded.
#   julia -t4 dev/notebooksBoundaries/fd3Proposal/check.jl
# 1. exact Rayleigh packet over 3 wavelengths (as rayleigh2D.jl)  2. symmetry and positivity of the operator, CFL
# 3. long march without sponge on a rough surface  4. force on one node: decoupled nodes or not
using LinearAlgebra, Printf, Random
module Old; include(joinpath(@__DIR__, "elasticWave2D_before.jl")); end
module New; include(joinpath(@__DIR__, "..", "..", "..", "src", "elasticWave2D.jl")); end
const vp, vs, h = 6000.0, 3464.0, 500.0
uniform(n, m) = (o = ones(n, m); (ρ=2.7o, Vpv=vp / 1e3 .* o, Vsv=vs / 1e3 .* o))
prepare(M, model, solid; dt=nothing, cerjan=nothing) = M.elasticWave2D.prepare_elastic_wave_2d(model, (h, h);
    material_mask=solid, boundary_conditions=(; cerjan), dt, T=Float64)
march!(M, s, n) = (for _ in 1:n; M.elasticWave2D.step_elastic_wave_2d!(s); end; s)

rayleigh(ξ) = (2 - ξ)^2 - 4sqrt(1 - ξ) * sqrt(1 - ξ * (vs / vp)^2)
a, b = 0.5, 0.9999
for _ in 1:60; m = (a + b) / 2; rayleigh(m) < 0 ? (global a = m) : (global b = m); end
const c = vs * sqrt(a); const γp, γs = sqrt(1 - (c / vp)^2), sqrt(1 - (c / vs)^2)
function packetTest(M, name, res, θ, offset=0.0)
    Λ = 12res * h; dt = 0.2h / (sqrt(2) * vp); distance = 3Λ; half = 50res; k0 = 2π / Λ
    ks = k0 .* (0.3:0.025:2.0); w = exp.(-((ks ./ k0 .- 1) ./ 0.25) .^ 2 ./ 2); w ./= sum(w)
    x = (-half:half) .* h; n = (-sind(θ), cosd(θ)); τ = (cosd(θ), sind(θ))
    φ = [p * n[1] + q * n[2] - offset * h for p in x, q in x]; solid = φ .<= 1e-9h
    function packet(t)
        u = zeros(size(φ)..., 2)
        Threads.@threads for I in CartesianIndices(φ)
            -5Λ < φ[I] <= 1e-9h || continue
            r = x[I[1]] * τ[1] + x[I[2]] * τ[2] + distance / 2 - c * t; along = up = 0.0
            for j in eachindex(ks)
                ep, es = exp(γp * ks[j] * φ[I]), exp(γs * ks[j] * φ[I]); sn, cs = sincos(ks[j] * r)
                along += w[j] * (ep - 2γp * γs / (1 + γs^2) * es) * sn; up -= w[j] * γp * (ep - 2 / (1 + γs^2) * es) * cs
            end
            u[I, 1] = along * τ[1] + up * n[1]; u[I, 2] = along * τ[2] + up * n[2]
        end
        u
    end
    s = prepare(M, uniform(size(φ)...), solid; dt); now, before = packet(0.0), packet(-dt)
    s.ux .= now[:, :, 1]; s.uz .= now[:, :, 2]; s.ux_previous .= before[:, :, 1]; s.uz_previous .= before[:, :, 2]
    steps = ceil(Int, distance / c / dt); march!(M, s, steps); ex = packet(steps * dt); got = cat(s.ux, s.uz; dims=3)
    I = -Λ .<= φ .<= 1e-9h
    @printf("RAYLEIGH %s  %2d points per wavelength, tilt %4.1f, offset %.2f: %6.2f %% from the exact packet\n", name, 12res, θ, offset,
        100norm(got[I, :] - ex[I, :]) / norm(ex[I, :]))
end
for res in (1, 2, 4); packetTest(Old, "src", res, 0.0); packetTest(New, "new", res, 0.0); end
for θ in (20.0, 45.0), res in (1, 2, 4); packetTest(New, "new", res, θ); end
packetTest(Old, "src", 2, 20.0); packetTest(New, "new", 2, 0.0, 0.37)

# operator of one step, column by column, on a small rough random medium (contrasts up to 3, a fluid patch)
Random.seed!(1); N = 14; heights = [9 + round(Int, 2sin(i)) for i in 1:N]; solid = BitMatrix([k <= heights[i] for i in 1:N, k in 1:N])
model = (ρ=2 .+ rand(N, N), Vpv=3 .+ 6rand(N, N), Vsv=1 .+ rand(N, N)); model.Vsv[4:6, 3:5] .= 0
function operator(M)
    s = prepare(M, model, solid); A = zeros(2N^2, 2N^2); m = zeros(2N^2)
    for j in 1:2N^2
        i, q = mod1(j, N^2), (j - 1) ÷ N^2; I = CartesianIndices(solid)[i]
        solid[I] && 1 < I[1] < N && 1 < I[2] < N || continue
        frac = M === New ? New.elasticWave2D._nodal_fraction(solid, Tuple(I)...) : 1.0; frac > 0 || continue
        m[j] = s.ρ[I] * frac
        s.ux .= 0; s.uz .= 0; s.ux_previous .= 0; s.uz_previous .= 0; (q == 0 ? s.ux : s.uz)[I] = 1
        march!(M, s, 1); u = vcat(vec(s.ux), vec(s.uz)); u[j] -= 2; A[:, j] = -u ./ s.dt^2
    end
    J = findall(>(0), m); K = m[J] .* A[J, J]
    ω2 = eigvals(A[J, J]); norm(K - K') / norm(K), extrema(real, ω2), maximum(abs ∘ imag, ω2), maximum(real, ω2) * s.dt^2
end
for (M, name) in ((Old, "src"), (New, "new"))
    asym, (lo, hi), im, cfl = operator(M)
    @printf("OPERATOR %s: asymmetry %.1e, ω² from %.2e to %.2e, imaginary part %.1e, (ω dt)² = %.2f (stable below 4)\n", name, asym, lo, hi, im, cfl)
end

# closed box, rough surface, contrast of 2: must stay bounded over 20000 steps
function long(M, name)
    n = 80; solid = BitMatrix([k <= 55 + 8sin(i / 6) + 3sin(i) for i in 1:n, k in 1:n]); model = uniform(n, n); model.Vsv[:, 1:25] .*= 1.4; model.Vpv[:, 1:25] .*= 1.4
    s = prepare(M, model, solid); s.uz[40, 45:47] .= 1.0; s.uz_previous .= s.uz; peaks = Float64[]
    for _ in 1:4; p = 0.0; for _ in 1:5000; march!(M, s, 1); p = max(p, maximum(abs, s.uz)); end; push!(peaks, p); end
    @printf("LONG %s: %d steps, %.0f h/vs, maximum of |uz| by quarter %s\n", name, s.step, s.time * vs / h, join(round.(peaks; sigdigits=3), " / "))
end
long(Old, "src"); long(New, "new")

# force on one node inside: energy on the nodes of the other parities
for (M, name) in ((Old, "src"), (New, "new"))
    n = 121; s = prepare(M, uniform(n, n), trues(n, n)); f0 = vs / (16h)
    for _ in 1:round(Int, 2.5 / f0 / s.dt)
        M.elasticWave2D.add_ricker_source!(s, CartesianIndex(61, 61); f0, source_kind=:force, amplitude=1e10); march!(M, s, 1)
    end
    e = [sum(abs2, s.uz[i:2:end, k:2:end]) for i in 1:2, k in 1:2]
    @printf("ONE NODE %s: share of the energy of uz by node parity %s, peak %.3e m\n", name, join(round.(100vec(e) ./ sum(e); digits=1), " / "), maximum(abs, s.uz))
end
