# application/SensitivityKernels/lib/setup.jl   (Claude-authored)
# Frequency band, filter, depth points, tables: everything that scales with the shortest period P (s).

"Filter: 0 below 3.5 mHz, 1 from 5 mHz to 1/P, 0 above 1.25/P, cosine edges."
filterGain(f, P) = f <= 0.0035 ? 0.0 : f < 0.005 ? 0.5 - 0.5cos(π * (f - 0.0035) / 0.0015) : f <= 1 / P ? 1.0 : f < 1.25 / P ? 0.5 + 0.5cos(π * (f - 1 / P) * 4P) : 0.0
"Spectrum of a triangle of half duration h at the complex frequency x = ω h / 2π."
sinc2(x) = abs(x) < 1e-8 ? one(x) : (sin(π * x) / (π * x))^2
"Frequencies k/T, damping exp(-ηT) = eps_, a little wider than the filter on both sides."
function frequencyBand(P; T=4096.0, eps_=1e-2, margin=1e-3)
    P >= 15 || error("period $P s: not tested below 20 s, and memory grows as 1/P^4")
    η = -log(eps_) / T; ks = [k for k in 1:ceil(Int, T * (1.25 / P + 2margin)) if 0.0035 - margin <= k / T <= 1.25 / P + margin]; ωs = 2π .* ks ./ T
    return (P=float(P), T=T, η=η, ωs=ωs, ωc=ωs .- im * η, lmax=round(Int, 22000 / P), θ=collect(range(0, 180; length=ceil(Int, 45000 / P) + 1)), deep=ceil(Int, 150 / P - 1e-9))
end
"""
    filteredWeights(ts, B; source)

c[j, k] with (filtered u)(t_j) = Re Σ_k c[j, k] u_k. The damping is removed first, then the signal is cut to 0-4096 s and filtered.
Filtering the damped spectrum instead costs 5 to 15 % in late windows: the edge at 3.5-5 mHz rings for minutes.
"""
function filteredWeights(ts, B; source=ones(length(B.ωs)), nt=2048, dt=2.0)
    t = (0:nt-1) .* dt; g(k) = filterGain(k / (2nt * dt), B.P); kf = [k for k in 0:nt if g(k) > 0]; F = [cis(-2π * k * i / 2nt) for k in kf, i in 0:nt-1]; H = [2 / 2nt * g(k) * cis(2π * k / (2nt * dt) * x) for x in ts, k in kf]
    E = [2 / B.T * exp(B.η * x) * cis(w * x) * z for x in t, (w, z) in zip(B.ωs, source)]
    return real.(H * F) * E
end
"Layer limits (km) of the output."
const LAYERS = [0, 100, 200, 300, 410, 530, 660, 800, 1000, 1200, 1450, 1700, 1950, 2200, 2450, 2670, 2891.0]
"Depth points, weights r² dr, layer. The layers above 300 km are cut at the discontinuities of PREM and at the source (`cuts`), 2 points per piece; `deep` points per layer below."
function depthPoints(deep; cuts=Float64[], n=2, layers=LAYERS)
    z = [15.0, 24.4, 80.0, 150.0, 220.0, 260.0]; z = [z; filter(c -> all(abs.(z .- c) .> 0.5), cuts)]; r = Float64[]; w = Float64[]; l = Int[]
    for i in 1:length(layers)-1
        up = layers[i] < 300; p = [layers[i]; sort(filter(c -> up && layers[i] < c < layers[i+1], z)); layers[i+1]]; x, g = gaussLegendre(up ? n : deep)
        for k in 1:length(p)-1, q in eachindex(x); a, b = p[k], p[k+1]; push!(r, RE - ((a + b) / 2 + (b - a) / 2 * x[q])); push!(w, g[q] * (b - a) / 2 * r[end]^2); push!(l, i); end
    end
    o = sortperm(r; rev=true); return r[o], w[o], l[o]
end
"Point at distance Δ and azimuth az (degrees) from (lat, lon)."
function away(la, lo, Δ, az)
    f = asind(clamp(sind(la) * cosd(Δ) + cosd(la) * sind(Δ) * cosd(az), -1, 1)); return unitv(f, lo + atand(sind(az) * sind(Δ) * cosd(la), cosd(Δ) - sind(la) * sind(f)))
end
"""
    sourceTables(sys, B, rad, TB; depth, kw...)      stationTables(sys, B, rad, TB; kw...)

Strain tables of a moment tensor at `depth` km, or of unit forces at the surface. `surfaceOnly=true` keeps the displacement at the last radius of `rad` only
(for a seismogram take rad = [RE]).
"""
function sourceTables(sys, B, rad, TB; depth, kw...)
    g = sourceGammaStencils(only(filter(c -> c.name == "OPT5", shConfigs)); verbose=false); f(; k...) = sgtTables(sys, :moment, RE - depth, rad, B.ωs, B.η, TB, B.θ; lmax=B.lmax, kw..., k...)
    try; return f(gamma=g); catch e; e isa ErrorException && occursin("stencil", e.msg) || rethrow(); return f(); end      # source too close to a discontinuity for the Γ stencil
end
stationTables(sys, B, rad, TB; kw...) = sgtTables(sys, :force, RE, rad, B.ωs, B.η, TB, B.θ; lmax=B.lmax, kw...)
