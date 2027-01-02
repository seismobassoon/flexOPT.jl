# dev/crossTermOPT3/surface.jl   (Claude-authored, Jan 2027)
#   FLEXOPT_PKG=1 julia -t2 --project=. dev/crossTermOPT3/surface.jl
#
# Free surface of helpers/cellOPT3.jl against an exact solution, elastic or viscoelastic: a Rayleigh packet of a homogeneous
# half-space (sum of harmonics, real k and complex ω) starts from its exact values at two time levels; raw difference at the
# end, over the displacement down to one wavelength.
# ENV: RATIO (Vp/Vs), POINTS (per wavelength), CROSS="0,1", Q (of μ, none: elastic; the bulk modulus stays elastic),
# CASES="tilt:offset,..." (degrees, cells), PATH_LENGTH (wavelengths), LONG (then this many more steps: does anything grow?)
using flexOPT, LinearAlgebra, SparseArrays, Printf
const root = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(root, "helpers", "cellOPT3.jl")); include(joinpath(root, "helpers", "ghostFreeSurface.jl"))
include(joinpath(root, "helpers", "transverseIsotropy.jl"))
env(name, default) = parse(Float64, get(ENV, name, string(default)))
const ratio, points, Q = env("RATIO", 1.732), env("POINTS", 12), env("Q", Inf)
const vp = ratio                                                       # h = Vs = ρ = 1
const dt = 0.3 / (sqrt(2) * vp); const Λ = points; const path = env("PATH_LENGTH", 3) * Λ; const half = ceil(Int, 4.2Λ)
const k0 = 2π / Λ; const ks = k0 .* (0.3:0.025:2.0); const weights = exp.(-((ks ./ k0 .- 1) ./ 0.25) .^ 2 ./ 2)
const TI = TransverseIsotropy
const band = (0.3, 2.0) .* (0.9 / Λ)
const rates = isfinite(Q) ? TI.relaxationRates(3, band...) : Float64[]
const Δμ = isfinite(Q) ? TI.relaxationWeights(Q, rates, band...) : Float64[]
relaxed(ω) = sum(Δμ[l] * rates[l] / (rates[l] + im * ω) for l in eachindex(rates); init=0.0im)
"ω(k), γp, γs of the Rayleigh wave."
function mode(k)
    f(ω) = (d = relaxed(ω); μ = 1 - d; P = ratio^2 - 4d / 3; ξ = ω^2 / k^2 / μ; (2 - ξ)^2 - 4sqrt(1 - ξ) * sqrt(1 - ξ * μ / P))
    real0(c) = (ξ = c^2; (2 - ξ)^2 - 4sqrt(1 - ξ) * sqrt(1 - ξ / ratio^2))
    a, b = 0.5, 0.99999; for _ in 1:60; m = (a + b) / 2; real0(m) < 0 ? (a = m) : (b = m); end
    w0, w1 = k * a * 0.99 + 0im, k * a * (1 - (isfinite(Q) ? 1 / Q : 0)) + (isfinite(Q) ? k * a / 2Q : 0) * im
    f0, f1 = f(w0), f(w1)
    for _ in 1:50
        (abs(f1) < 1e-14 || f1 == f0) && break
        w0, w1, f0 = w1, w1 - f1 * (w1 - w0) / (f1 - f0), f1; f1 = f(w1)
    end
    d = relaxed(w1); (w1, sqrt(1 - w1^2 / k^2 / (ratio^2 - 4d / 3)), sqrt(1 - w1^2 / k^2 / (1 - d)))
end
const modes = mode.(ks); const c = real(modes[argmax(weights)][1]) / ks[argmax(weights)]
"Along the surface and upwards, at the abscissa s and the depth d (d < 0: continuation, for the ghosts); l: memory variable."
function exact(s, d, t, l)
    along = up = 0.0
    for (k, w, (ω, p, q)) in zip(ks, weights, modes)
        E = cis(ω * t - k * s) * w * (l == 0 ? 1.0 : rates[l] / (rates[l] + im * ω)); ep, es = exp(-p * k * d), exp(-q * k * d)
        along += real(im * (ep - 2p * q / (1 + q^2) * es) * E); up -= real(p * (ep - 2 / (1 + q^2) * es) * E)
    end
    along / sum(weights), up / sum(weights)
end
function run(θ, offset, cross)
    x = collect(-half:half) .* 1.0; n = (-sind(θ), cosd(θ)); τ = (cosd(θ), sind(θ)); φ(p, q) = p * n[1] + q * n[2] - offset
    o = ones(length(x), length(x)); relaxation = [(-2m / 3 .* o, m .* o) for m in Δμ]
    s = CellOPT3.system((o, (ratio^2 - 2) .* o, o), φ, (x, x); cross, relaxation, foot=(p, h) -> _ghostFootPoint(φ, p, h))
    nodes = vec([(p, q) for p in x, q in x]); N = s.Np
    field(t, l=0) = (u = zeros(2N); for (j, (p, q)) in enumerate(nodes)
        d = -φ(p, q); -6 < d < 4Λ || continue
        a, b = exact(p * τ[1] + q * τ[2] + path / 2, d, t, l); u[j] = a * τ[1] + b * n[1]; u[j+N] = a * τ[2] + b * n[2]
    end; u)
    steps = ceil(Int, path / c / dt); L = eachindex(rates)
    r = CellOPT3.march(s, dt, steps; rates, start=(s.unknown(field(-dt)), s.unknown(field(0.0))),
        memory=([s.unknown(field(-dt, l)) for l in L], [s.unknown(field(0.0, l)) for l in L]))
    u, ex = s.field(r.now), field(steps * dt); inside(top) = (I = [j for (j, (p, q)) in enumerate(nodes) if 0 <= -φ(p, q) <= top]; [I; I .+ N])
    e(I) = 100norm(u[I] - ex[I]) / norm(ex[I])
    @printf("SURFACE Vp/Vs %.2f Q %g points %g tilt %g offset %.2f cross %d: %.3f %% (at the surface %.3f %%)  energy left %.3f  %d iterations\n",
        ratio, Q, points, θ, offset, cross, e(inside(Λ)), e(inside(1.01)), norm(ex) / norm(field(0.0)), r.iterations)
    long = Int(env("LONG", 0)); long > 0 || return
    peak = maximum(abs, r.now); q = CellOPT3.march(s, dt, long; start=(r.old, r.now), rates, tol=1e-8)
    @printf("LONG    %d more steps: largest unknown %.2e, %.2e at the start\n", long, maximum(abs, q.now), peak)
end
for case in split(get(ENV, "CASES", "0:0,20:0,0:0.37"), ","), cross in split(get(ENV, "CROSS", "0,1"), ",")
    θ, offset = parse.(Float64, split(case, ":")); run(θ, offset, cross == "1"); flush(stdout)
end
