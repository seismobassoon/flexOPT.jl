# dev/spherical25D_dec2026/lame_check.jl -- exactness check of the welded cut (no 1-D reference needed):
# static (ω = 0) Lamé solution u = U(r) r̂, U = α r + β / r², in two homogeneous isotropic layers welded at
# r = Rw (U and σ_rr continuous). K applied to its nodal values must vanish up to truncation at every row away
# from the other boundaries; rows next to Rw show whether the welded ghosts/test side are consistent.
#   SPH25_DX (km, 50), SPH25_TEST (continuous | transposed), SPH25_JUMP (μ_B/μ_A, default 2; 1 = no jump)
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(flexopt_root, "dev", "cutCells", "env.jl"))
!@isdefined(planet1D) && include(joinpath(flexopt_root, "src", "planet1D.jl")); planet1D.configure_input!()
include(joinpath(@__DIR__, "lib", "spherical25DEquations.jl"))
include(joinpath(@__DIR__, "lib", "spherical25DSystem.jl"))
include(joinpath(@__DIR__, "lib", "spherical25DLayered.jl"))
using Printf, Statistics
dx = 1e3 * parse(Float64, get(ENV, "SPH25_DX", "50")); jump = parse(Float64, get(ENV, "SPH25_JUMP", "2"))
testSide = Symbol(get(ENV, "SPH25_TEST", "continuous"))
Rw = 5000e3
ρA, λA, μA = 4000.0, 2.0e11, 1.0e11
ρB, λB, μB = 4000.0 * jump, 2.0e11 * jump, 1.0e11 * jump
# SPH25_KEEPKAPPA = 1: same κ on both sides (only μ jumps) → β = 0 and u = α x in both layers: a LINEAR field,
# reproduced exactly by every Taylor reconstruction and ghost fit, so every row residual must be round-off
get(ENV, "SPH25_KEEPKAPPA", "0") == "1" && (λB = λA + 2μA / 3 - 2μB / 3)
step(a, b) = r -> r < Rw ? a : b
const_(v) = r -> v
fake = (ρ = step(ρA, ρB), κ = step(λA + 2μA / 3, λB + 2μB / 3), μ = step(μA, μB),
        A = step(λA + 2μA, λB + 2μB), C = step(λA + 2μA, λB + 2μB), F = step(λA, λB), L = step(μA, μB), N = step(μA, μB))
sys = build25DLayered(0; dx = dx, pts = 5, cuts = [Rw], ti = false, prem = fake, testSide = testSide,
                      weld = Symbol(get(ENV, "SPH25_WELD", "joint")), γN = parse(Float64, get(ENV, "SPH25_GAMMA", "20")),
                      fit = flexOPT.GhostFit(band = parse(Float64, get(ENV, "SPH25_BAND", "3.0"))))
# Lamé coefficients
αA = 1e-3; βA = 0.0
M = [Rw 1 / Rw^2; (3λB + 2μB) -4μB / Rw^3]; rhs = [αA * Rw; (3λA + 2μA) * αA]
αB, βB = M \ rhs
U(r, l) = l == 2 ? αA * r + βA / r^2 : αB * r + βB / r^2          # layer 2 = mantle below Rw, 3 = above
xe = zeros(sys.Ns); off = 0
for (r, un) in enumerate(sys.unk)
    n = length(un)
    if r >= 2
        for (k, lp) in enumerate(un)
            I = CartesianIndices(sys.shape)[lp]; s, z = sys.sC[I[1]] * dx, sys.zC[I[2]] * dx; rr = hypot(s, z)
            if get(ENV, "SPH25_FIELD", "lame") == "translation"
                xe[off + k + 2n] = 1.0                                     # rigid U_z = 1: K u = 0 exactly
            else
                u = U(rr, r) / dx                                          # ũ = u/dx
                xe[off + k] = u * s / rr; xe[off + k + 2n] = u * z / rr
            end
        end
    end
    global off += 3n
end
res = sys.KS * xe
# row scale: |K| x with |K| entrywise
scale = abs.(sys.KS) * abs.(xe) .+ eps()
rel = abs.(res) ./ scale
# classify rows by the radius of their node and the distance to Rw, R, Rcmb
off = 0; Rk, Rcm = 6371e3, 3480e3
bins = Dict{String,Vector{Float64}}()
for (r, un) in enumerate(sys.unk)
    n = length(un)
    if r >= 2
        for (k, lp) in enumerate(un), c in (1, 3)
            I = CartesianIndices(sys.shape)[lp]; rr = hypot(sys.sC[I[1]], sys.zC[I[2]]) * dx
            dW, dS, dC = abs(rr - Rw) / dx, abs(Rk - rr) / dx, abs(rr - Rcm) / dx
            if get(ENV, "SPH25_FIELD", "lame") == "translation"
                key = dS < 1 ? "R < 1 dx" : dS < 2 ? "R 1–2 dx" : dC < 2 ? "CMB < 2 dx" : dW < 1 ? "Rw < 1 dx" : dW < 2 ? "Rw 1–2 dx" : "interior"
                push!(get!(bins, key, Float64[]), rel[off + k + (c - 1) * n]); continue
            end
            (dS < 4 || dC < 4) && continue
            key = dW < 1 ? "Rw < 1 dx" : dW < 2 ? "Rw 1–2 dx" : dW < 4 ? "Rw 2–4 dx" : "interior"
            push!(get!(bins, key, Float64[]), rel[off + k + (c - 1) * n])
        end
    end
    global off += 3n
end
@printf("dx %.0f km, μ_B/μ_A = %.1f, test side %s: relative row residual |K u_exact| / (|K||u|)\n", dx / 1e3, jump, testSide)
for key in ("interior", "Rw 2–4 dx", "Rw 1–2 dx", "Rw < 1 dx", "R 1–2 dx", "R < 1 dx", "CMB < 2 dx")
    v = get(bins, key, Float64[]); isempty(v) && continue
    @printf("  %-10s rows %6d   median %.2e   90%% %.2e   max %.2e\n", key, length(v), median(v), quantile(v, 0.9), maximum(v))
end
if get(ENV, "SPH25_FIELD", "lame") == "translation"
    # mass of the translated layers (2, 3): Σ rows of M·u = ∫ s ρ̃ dA (cell units) over the mantle half-disk
    mass = sum(sys.MS * xe)
    Rk, Rcm = 6371e3 / dx, 3480e3 / dx; Rwc = Rw / dx
    # ∫∫_{s>0} s ρ dA over an annulus [a, b] = ρ ∫_a^b r² dr ∫_0^π sinθ dθ = 2ρ (b³ − a³)/3
    exact = 2 * (ρA / 5000) * (Rwc^3 - Rcm^3) / 3 + 2 * (ρB / 5000) * (Rk^3 - Rwc^3) / 3
    @printf("  mass Σ M u = %.6e, exact ∫ s ρ̃ dA = %.6e, relative difference %.2e\n", mass, exact, mass / exact - 1)
end
