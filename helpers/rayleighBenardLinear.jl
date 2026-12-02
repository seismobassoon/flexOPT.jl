# Exact reference for famousEquations "2DrayleighBenardLinear" (added 2026-12-02).
#
# Free-slip, isothermal top/bottom (θ = ψ = ω = 0 at z = 0, 1), periodic in x.
# Normal mode: θ = cos(kx) sin(πz) e^{σt}, ψ = Ψ sin(kx) sin(πz) e^{σt},
# ω = -∇²ψ, with Ψ = -Ra k / (k² + π²)².

const RA_CRITICAL_FREESLIP = 27π^4 / 4          # ≈ 657.51
const K_CRITICAL_FREESLIP = π / sqrt(2)          # aspect ratio 2√2

"Growth rate σ(k, Ra) of the linear Rayleigh–Bénard mode (diffusion-time units)."
rbGrowthRate(k, Ra) = Ra * k^2 / (k^2 + π^2)^2 - (k^2 + π^2)

"Critical Rayleigh number for horizontal wavenumber k."
rbCriticalRa(k) = (k^2 + π^2)^3 / k^2

"""
    rbMode(x, z, t; k, Ra, amp=1.0)

Exact (θ, ψ, ω) at a point, to initialise or check a flexOPT run.
"""
function rbMode(x, z, t; k=K_CRITICAL_FREESLIP, Ra=1000.0, amp=1.0)
    a2 = k^2 + π^2
    g = amp * exp(rbGrowthRate(k, Ra) * t)
    Ψ = -Ra * k / a2^2
    θ = g * cos(k * x) * sin(π * z)
    ψ = g * Ψ * sin(k * x) * sin(π * z)
    ω = a2 * ψ                      # ω = -∇²ψ
    return θ, ψ, ω
end

# Quick look:  for Ra in (500, 657.5, 1000, 2000) println(Ra, "  σ = ", rbGrowthRate(K_CRITICAL_FREESLIP, Ra)) end
