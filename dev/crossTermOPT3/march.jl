#!/usr/bin/env julia
# dev/crossTermOPT3/march.jl -- 2-D P-SV traces of a vertical force, Vp/Vs = 4.33, with and without the correction
#
#   julia --project=. dev/crossTermOPT3/march.jl         (about 1 minute once the recipe is in outputs/)
#
# Homogeneous periodic box, Vs = 1, Δx = 1, Ricker of central frequency 0.1: 10 points per S wavelength. Reference: exact solution,
# wavenumber by wavenumber. Implicit march, and explicit march with the lumped predictor and two corrections.
using LinearAlgebra, SparseArrays, Printf, DelimitedFiles
include("crossTermOPT3.jl"); include("opt3.jl")
const X = CrossTermOPT3

const N, RATIO, F0, T = 120, 4.33, 0.1, 75.0
const DT = 0.5 / RATIO
const T0 = 1.2 / F0
const TIMES = 0:DT:T
ricker(t) = (a = (π * F0 * (t - T0))^2; (1 - 2a) * exp(-a))
const SOURCE = (N ÷ 2 + 1, N ÷ 2 + 1)
const ANGLES = (0, 20, 45, 70, 90)
const RECEIVERS = [(SOURCE[1] + round(Int, 42 * cosd(a)), SOURCE[2] + round(Int, 42 * sind(a))) for a in ANGLES]
gaussian(i, j) = exp(-((i - SOURCE[1])^2 + (j - SOURCE[2])^2) / (2 * 1.5^2)) / (2π * 1.5^2)
index(p, c) = 2 * (p[1] - 1 + N * (p[2] - 1)) + c

function march(K, M, G, before, after; corrections=nothing)
    f = zeros(2, N, N); for j in 1:N, i in 1:N; f[2, i, j] = gaussian(i, j); end
    g = G * before(vec(f)); A1 = M / DT^2 + K / 12
    # the weights (1, 10, 1)/12 of K give  A1 δ = G f - K u  for δ = u⁺ - 2u + u⁻
    F = corrections === nothing ? lu(A1) : nothing; d = 1 / DT^2             # lumped predictor: ρ = 1
    solve(b) = F !== nothing ? F \ b : (x = b ./ d; for _ in 1:corrections; x = x .+ (b .- A1 * x) ./ d; end; x)
    um = zeros(2N^2); u = zeros(2N^2); out = zeros(length(TIMES), 2length(RECEIVERS))
    for (n, t) in pairs(TIMES)
        v = after(u); for (r, p) in pairs(RECEIVERS), c in 1:2; out[n, 2(r-1)+c] = v[index(p, c)]; end
        w = (ricker(t - DT) + 10ricker(t) + ricker(t + DT)) / 12
        um, u = u, 2u .- um .+ solve(w .* g .- K * u)
    end
    return out
end

"Exact solution: for each wavenumber, two oscillators (P, S) driven by the Ricker."
function exact()
    out = zeros(length(TIMES), 2length(RECEIVERS)); q = [(m <= N ÷ 2 ? m : m - N) * 2π / N for m in 0:N-1]; sub = 8; dt = DT / sub
    resp = Dict{Float64,Vector{Float64}}()
    oscillator(ω) = get!(resp, round(ω; digits=10)) do      # ∫ sin ω(t-s)/ω ricker(s) ds, trapezoid with dt = DT/8
        c = s = 0.0; v = zeros(length(TIMES)); prev = (ricker(0.0), 0.0)
        for n in 1:(length(TIMES)-1)*sub
            t = n * dt; now = ricker(t) .* (cos(ω * t), sin(ω * t)); c += dt * (prev[1] + now[1]) / 2; s += dt * (prev[2] + now[2]) / 2; prev = now
            n % sub == 0 && (v[n÷sub+1] = ω == 0 ? 0.0 : (sin(ω * t) * c - cos(ω * t) * s) / ω)
        end
        v
    end
    for (a, kx) in pairs(q), (b, kz) in pairs(q)
        k = hypot(kx, kz); (k == 0 || k * 1.5 > 7) && continue
        amp = exp(-k^2 * 1.5^2 / 2) / N^2; amp < 1e-13 && continue
        P, S = oscillator(k * RATIO), oscillator(k); e = (kx, kz) ./ k
        for (r, p) in pairs(RECEIVERS)
            ph = amp * cos(kx * (p[1] - SOURCE[1]) + kz * (p[2] - SOURCE[2]))
            for c in 1:2; l = e[c] * e[2]; @views out[:, 2(r-1)+c] .+= ph .* (l .* P .+ ((c == 2) - l) .* S); end
        end
    end
    return out
end


m = (ones(N, N), fill(RATIO^2 - 2, N, N), ones(N, N)); ref = exact(); results = Dict("exact" => ref)
for supplementary in (0, 2)
    base = opt3Matrices(opt3Recipe((1.0, 1.0); supplementary, dt=supplementary == 0 ? 1.0 : 0.1), m); C = X.correction(m, (1.0, 1.0); periodic=true)
    results["OPT3_s$supplementary"] = march(base.K, base.M, base.G, identity, identity)
    results["corrected_s$supplementary"] = march(base.K + C.K, base.M + C.M, base.G, f -> X.source(C, f), u -> X.field(C, u))
    results["matricesOnly_s$supplementary"] = march(base.K + C.K, base.M + C.M, base.G, identity, identity)
    results["explicit_s$supplementary"] = march(base.K + C.K, base.M + C.M, base.G, f -> X.source(C, f), u -> X.field(C, u); corrections=2)
end
println("L2 misfit of the traces to the exact ones (raw traces, all receivers and components)")
for name in sort(collect(keys(results))); name == "exact" && continue
    d = results[name] - ref; @printf("  %-18s %7.2f %%   by angle %s: %s\n", name, 100norm(d) / norm(ref), ANGLES, join((@sprintf("%.2f", 100norm(d[:, 2r-1:2r]) / norm(ref[:, 2r-1:2r])) for r in eachindex(ANGLES)), " "))
end
names = sort(collect(keys(results)))
open(joinpath(mkpath(joinpath(@__DIR__, "outputs")), "march_traces.csv"), "w") do io
    println(io, join(["t"; ["$(s)_$(a)_$c" for s in names for a in ANGLES for c in ("x", "z")]], ","))
    writedlm(io, hcat(collect(TIMES), (results[s] for s in names)...), ',')
end
