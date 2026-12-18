#!/usr/bin/env julia
# helpers/cmame/timeW/timeW_study.jl  (Claude-authored, 18 Dec 2026; does not modify src/)
#
# The test function W is a free choice also in TIME. Three-level space-time recipes built by
# flexOPT (strong form, 3 points per dimension, W = box or hat per dimension, timeW_equations.jl),
# marched on a periodic grid:
#   A. 1-D advection  ∂t u + c ∂x u = 0, Courant ν = 0.5, W ∈ {hat, box} in space × time
#   B. 2-D advection  ∂t u + c·∇u = 0, direction 30°, ν = 0.5, hat/hat vs box/box
#   C. telegraph (damped wave) ∂t²u + γ ∂t u = c² ∂x²u, W in space = hat, W in time =
#      (1−β) hat + β box (normalised), β from 0 (hat) to 1 (box), damping ratio ζ = γ/(2ck₀)
# Initial field: Gabor packet cos(k₀x) exp(−(x/λ)²) (2-D: along the direction of propagation,
# Gaussian across), ppw = λ/Δx. Constant coefficients and a periodic grid: the march is done mode
# by mode (u^{n+1} = −(P₀u^n + P₋₁u^{n−1})/P₁ with the symbols P_dt(θ) of the recipe), which is
# the implicit three-level march solved by Fourier transform; the reference is the exact solution
# of every Fourier mode of the initial data (u⁰, u⁻¹ exact). Error = max|u − u_exact| / max|u_exact|
# after the run (raw, no fitting).
# Output: timeW_results.csv, timeW_telegraph_beta.csv, timeW_traces.csv, recipes.log (≈ 5 min).

include(joinpath(@__DIR__, "timeW_equations.jl"))

const OUT = @__DIR__
logio = open(joinpath(OUT, "recipes.log"), "w")
say(xs...) = (println(xs...); println(logio, xs...); flush(logio))

# ------------------------------------------------------------------ recipes (exact fractions)
const Wc = (:hat, :box)
rec1 = Dict((ws, wt) => timeW_recipe("1DadvectionTime", 2; Wspace=ws, Wtime=wt) for ws in Wc, wt in Wc)
rec2 = Dict(w => timeW_recipe("2DadvectionTime", 3; Wspace=w, Wtime=w) for w in Wc)
recT = Dict(wt => timeW_recipe("1DtelegraphTime", 2; Wspace=:hat, Wtime=wt) for wt in Wc)
for ((ws, wt), r) in sort(collect(rec1); by=string)
    A0 = stencil(r, ["c" => 0]); A1 = stencil(r, ["c" => 1])
    say("1-D advection W space=$ws time=$wt   (rows: t−1, t, t+1; columns x−1, x, x+1)")
    say("   ∂t part     ", join([string([A0[(dx, dt)] for dx in -1:1]) for dt in -1:1], "  "))
    say("   c ∂x part   ", join([string([A1[(dx, dt)] - A0[(dx, dt)] for dx in -1:1]) for dt in -1:1], "  "))
end
for (wt, r) in recT
    a = stencil(r, ["γ" => 0, "c2" => 0]); v = stencil(r, ["γ" => 1, "c2" => 0]); s = stencil(r, ["γ" => 0, "c2" => 1])
    say("telegraph W space=hat time=$wt")
    say("   ∂t² part    ", join([string([a[(dx, dt)] for dx in -1:1]) for dt in -1:1], "  "))
    say("   γ ∂t part   ", join([string([v[(dx, dt)] - a[(dx, dt)] for dx in -1:1]) for dt in -1:1], "  "))
    say("   −c² ∂x² part", join([string([s[(dx, dt)] - a[(dx, dt)] for dx in -1:1]) for dt in -1:1], "  "))
end

"Float64 stencil dt => Dict(dx tuple => coef), normalised so that W integrates to one in every dimension"
function floatStencil(r, vals, Ws, Wt)
    S = stencil(r, vals)
    nrm = (Ws === :box ? 2.0 : 1.0)^(length(first(keys(S))) - 1) * (Wt === :box ? 2.0 : 1.0)
    Dict(k => Float64(v) / nrm for (k, v) in S)
end
"symbols P_dt(θ) on the grid of wavenumbers θ (array of tuples)"
function symbols(S, θs)
    [[sum(v * cis(sum(k[d] * θ[d] for d in 1:length(θ))) for (k, v) in S if k[end] == dt; init=0.0im) for θ in θs] for dt in -1:1]
end
function march(P, u0, um1, steps)
    Pm, P0, P1 = P
    a, b = copy(um1), copy(u0)
    for _ in 1:steps
        c = @. -(P0 * b + Pm * a) / P1
        a, b = b, c
    end
    b
end
dftmat(N) = [cis(-2π * (j - 1) * (k - 1) / N) for k in 1:N, j in 1:N]

# ------------------------------------------------------------------ A. 1-D advection
const ν = 0.5
res = open(joinpath(OUT, "timeW_results.csv"), "w"); println(res, "case,Wspace,Wtime,beta,zeta,ppw,error")
trc = open(joinpath(OUT, "timeW_traces.csv"), "w"); println(trc, "case,scheme,ppw,x_over_lambda,u,u_exact")
for ppw in (4, 5, 6, 8, 10, 12, 16, 24, 32, 48, 64)
    Nλ = 16; N = Nλ * ppw; λ = Float64(ppw); k0 = 2π / λ
    xs = collect(0:N-1) .- N / 2
    u0 = @. cos(k0 * xs) * exp(-(xs / λ)^2)
    F = dftmat(N); û0 = F * u0 / N
    θ = [2π * (m <= N ÷ 2 ? m : m - N) / N for m in 0:N-1]
    dist = 6λ; steps = round(Int, dist / ν); T = steps * ν       # c = 1, Δx = 1, Δt = ν
    exact(t) = real.(F' * (û0 .* cis.(-θ .* t)))
    for ws in Wc, wt in Wc
        S = floatStencil(rec1[(ws, wt)], ["c" => ν], ws, wt)
        P = symbols(S, [(q, 0.0) for q in θ])
        ûm1 = û0 .* cis.(θ .* ν)
        u = real.(F' * march(P, û0, ûm1, steps))
        ue = exact(T)
        err = maximum(abs.(u .- ue)) / maximum(abs.(ue))
        println(res, "adv1D,$ws,$wt,,,$ppw,$err")
        say(@sprintf("A  1-D advection  W space %-3s time %-3s  ppw %3d  error %.3e", ws, wt, ppw, err))
        if ppw == 6
            for j in 1:N
                println(trc, "adv1D,$(ws)_$(wt),$ppw,$(xs[j] / λ),$(u[j]),$(ue[j])")
            end
        end
    end
end
flush(res)

# ------------------------------------------------------------------ B. 2-D advection, 30°
φ = π / 6
for ppw in (4, 6, 8, 12, 16, 24)
    Nλ = 8; N = Nλ * ppw; λ = Float64(ppw); k0 = 2π / λ
    xs = collect(0:N-1) .- N / 2
    e = (cos(φ), sin(φ))
    u0 = [cos(k0 * (x * e[1] + y * e[2])) * exp(-((x * e[1] + y * e[2]) / λ)^2 - ((-x * e[2] + y * e[1]) / (1.5λ))^2) for x in xs, y in xs]
    F = dftmat(N); û0 = F * u0 * transpose(F) / N^2
    θ1 = [2π * (m <= N ÷ 2 ? m : m - N) / N for m in 0:N-1]
    θs = [(a, b, 0.0) for a in θ1, b in θ1]
    kc = [a * e[1] + b * e[2] for a in θ1, b in θ1]
    dist = 3λ; steps = round(Int, dist / ν); T = steps * ν
    ue = real.(F' * (û0 .* cis.(-kc .* T)) * conj(transpose(F)))
    for w in Wc
        S = floatStencil(rec2[w], ["cx" => ν * e[1], "cy" => ν * e[2]], w, w)
        P = symbols(S, θs)
        u = real.(F' * march(P, û0, û0 .* cis.(kc .* ν), steps) * conj(transpose(F)))
        err = maximum(abs.(u .- ue)) / maximum(abs.(ue))
        println(res, "adv2D,$w,$w,,,$ppw,$err")
        say(@sprintf("B  2-D advection 30°  W %-3s (space and time)  ppw %3d  error %.3e", w, ppw, err))
        if ppw == 6           # section along the direction of propagation through the packet centre
            for j in 1:N
                x = xs[j]; s = x / cos(φ); y = s * sin(φ)
                iy = clamp(round(Int, y + N / 2) + 1, 1, N)
                println(trc, "adv2D,$(w)_$(w),$ppw,$(s / λ),$(u[j, iy]),$(ue[j, iy])")
            end
        end
    end
end
flush(res)

# ------------------------------------------------------------------ C. telegraph, W in time = (1−β) hat + β box
bet = open(joinpath(OUT, "timeW_telegraph_beta.csv"), "w"); println(bet, "zeta,ppw,beta,error")
function telegraph(ppw, ζ, βs)
    Nλ = 16; N = Nλ * ppw; λ = Float64(ppw); k0 = 2π / λ
    xs = collect(0:N-1) .- N / 2
    u0 = @. cos(k0 * xs) * exp(-(xs / λ)^2)
    F = dftmat(N); û0 = F * u0 / N
    θ = [2π * (m <= N ÷ 2 ? m : m - N) / N for m in 0:N-1]
    γ = 2ζ * k0                                     # c = 1, Δx = 1
    dist = 4λ; steps = round(Int, dist / ν); T = steps * ν
    # exact per mode: s² + γ s + θ² = 0, u(0) = û0, u_t(0) = 0
    function modal(t)
        out = similar(û0)
        for (m, q) in enumerate(θ)
            d = sqrt(complex(γ^2 / 4 - q^2)); s1 = -γ / 2 + d; s2 = -γ / 2 - d
            out[m] = abs(d) < 1e-12 ? û0[m] * exp(-γ * t / 2) * (1 + γ * t / 2) :
                     û0[m] * (s1 * exp(s2 * t) - s2 * exp(s1 * t)) / (s1 - s2)
        end
        out
    end
    ue = real.(F' * modal(T))
    vals = ["γ" => γ * ν, "c2" => ν^2]               # dimensionless: γΔt, (cΔt/Δx)²
    Sh = floatStencil(recT[:hat], vals, :hat, :hat); Sb = floatStencil(recT[:box], vals, :hat, :box)
    errs = Float64[]
    for β in βs
        S = Dict(k => (1 - β) * Sh[k] + β * Sb[k] for k in keys(Sh))
        P = symbols(S, [(q, 0.0) for q in θ])
        u = real.(F' * march(P, û0, modal(-ν), steps))
        push!(errs, maximum(abs.(u .- ue)) / maximum(abs.(ue)))
    end
    errs
end
βs = collect(0:0.05:1)
for ζ in (0.0, 0.1, 0.3, 1.0, 3.0), ppw in (6, 8, 12, 16, 24, 32)
    errs = telegraph(ppw, ζ, βs)
    for (β, e) in zip(βs, errs)
        println(bet, "$ζ,$ppw,$β,$e")
    end
    ib = argmin(errs)
    for (lab, i) in (("hat", 1), ("box", length(βs)), ("best", ib))
        println(res, "telegraph,hat,$lab,$(βs[i]),$ζ,$ppw,$(errs[i])")
    end
    say(@sprintf("C  telegraph ζ = %.1f  ppw %3d  hat %.3e  box %.3e  best β = %.2f: %.3e", ζ, ppw, errs[1], errs[end], βs[ib], errs[ib]))
end
close(bet)

# ------------------------------------------------------------------ D. telegraph, dispersion of the least-damped mode vs β
# leading residual for e^{st}: R = s³/12 [γ − β (s + γ)]  (space hat, time W = (1−β) hat + β box);
# its modulus is smallest at β* = 2ζ² (underdamped), by the factor √(1−ζ²) only; overdamped: β = 1.
dsp = open(joinpath(OUT, "timeW_telegraph_dispersion.csv"), "w"); println(dsp, "zeta,ppw,beta,error")
for ζ in (0.0, 0.1, 0.3, 0.5, 0.7, 3.0), ppw in (8, 16, 32)
    k0 = 2π / ppw; γ = 2ζ * k0
    vals = ["γ" => γ * ν, "c2" => ν^2]
    Sh = floatStencil(recT[:hat], vals, :hat, :hat); Sb = floatStencil(recT[:box], vals, :hat, :box)
    d = sqrt(complex(γ^2 / 4 - k0^2)); se = (-γ / 2 + d) * ν          # least-damped exact root, sΔt
    for β in 0:0.02:1
        S = Dict(k => (1 - β) * Sh[k] + β * Sb[k] for k in keys(Sh))
        P = [sum(v * cis(k[1] * k0) for (k, v) in S if k[2] == dt) for dt in -1:1]
        z = [(-P[2] + sg * sqrt(P[2]^2 - 4P[3] * P[1])) / (2P[3]) for sg in (1, -1)]
        e = minimum(abs.(log.(complex.(z)) .- se)) / abs(se)
        println(dsp, "$ζ,$ppw,$β,$e")
    end
end
close(dsp); close(res); close(trc); close(logio)
