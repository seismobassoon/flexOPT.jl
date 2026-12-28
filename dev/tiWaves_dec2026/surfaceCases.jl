# Shared by check_surface.jl and check_surface_march.jl: medium, exact half-space solutions, cut system.
const base = (A=9.0, C=6.0, F=1.8, L=1.6, N=2.6); const Vs = sqrt(1.6); const Vp = 3.0
const relax = [(A=0.5, C=0.45, F=0.10, L=0.16, N=0.2), (A=0.45, C=0.4, F=0.12, L=0.13, N=0.24)]   # not proportional to C
# complex frequency: an elastic box with imposed sides resonates at real ω, which would hide the error of the surface
const ω = 2π * (1 - 0.05im); const bandF = (0.3, 3.0)
const ratesPhys = relaxationRates(2, bandF...)
const normal = N == 2 ? normalize([sind(20), cosd(20)]) : normalize([0.31, 0.17, 0.93])
const ax3 = N == 2 ? [1, 3] : [1, 2, 3]
lift(v) = (r = zeros(eltype(v), 3); r[ax3] .= v; r)

"Partial waves with tangential wavevector kt: (q, d) of u = d exp(-i (kt + q n)·x), decaying downwards first."
function partialWaves(c, kt)
    Γ(a, b) = [sum(c[_ANISO_VOIGT[ax3[i], j], _ANISO_VOIGT[ax3[k], l]] * a[j] * b[l] for j in 1:3, l in 1:3) for i in 1:N, k in 1:N]
    n, k = lift(normal), lift(kt)
    T = Γ(n, n); Rr = Γ(n, k) + Γ(k, n); Q = Γ(k, k) - ω^2 * I
    ev = eigen([zeros(N, N) I; -(T \ Q) -(T \ Rr)])
    [(ev.values[j], normalize(ev.vectors[1:N, j])) for j in 1:2N]
end
"waves bounded in depth (sorted with a little extra attenuation), and the others"
function sortedWaves(c, kt)
    w = partialWaves(c, kt); lossy = partialWaves(c * (1 + 1e-5im), kt)
    down = [(j = argmin([abs(l[1] - q) for l in lossy]); imag(lossy[j][1]) > 0) for (q, _) in w]
    w[down], w[.!down]
end
gradientOf(d, k) = vec([-im * k[l] * d[c] for l in 1:N, c in 1:N])
tract(c, kt, (q, d)) = tractionMatrix(c, normal) * gradientOf(d, kt .+ q .* normal)
"Incident wave number `inc` + reflected waves with zero traction."
function reflection(c, kt, inc)
    down, up = sortedWaves(c, kt); up = sort(up; by=w -> abs(imag(w[1])))
    a = -hcat([tract(c, kt, w) for w in down]...) \ tract(c, kt, up[inc])
    waves = [(up[inc][2], kt .+ up[inc][1] .* normal)]
    for j in eachindex(down); push!(waves, (a[j] .* down[j][2], kt .+ down[j][1] .* normal)); end
    waves
end
"Rayleigh wave along the unit tangent t: complex wavenumber by the secant method."
function rayleigh(c, t; v0=0.9Vs)
    f(k) = det(hcat([tract(c, k .* t, w) for w in sortedWaves(c, k .* t)[1]]...))
    best = argmin([abs(f(ω / v)) for v in range(0.6v0, 1.08v0; length=400)])
    k0 = ω / range(0.6v0, 1.08v0; length=400)[best]; k1 = k0 * (1 + 1e-4)
    for _ in 1:40
        f0, f1 = f(k0), f(k1); (f1 == f0 || abs(k1 - k0) < 1e-13abs(k1)) && break
        k0, k1 = k1, k1 - f1 * (k1 - k0) / (f1 - f0)
    end
    down = sortedWaves(c, k1 .* t)[1]
    M = hcat([tract(c, k1 .* t, w) for w in down]...); a = svd(M).V[:, end]
    @printf("    Rayleigh: velocity %.4f, residual traction %.1e\n", real(ω / k1), norm(M * a) / norm(M))
    [(a[j] .* down[j][2], k1 .* t .+ down[j][1] .* normal) for j in eachindex(down)]
end
field(waves, x) = sum(d .* exp(-im * sum(k .* x)) for (d, k) in waves)

const recipe, ch, scheme = elasticSetup(N)
println("recipe ready"); flush(stdout)

function build(G, axis, visco)
    h = Vs / G; dt = 0.3h / Vp; margin = 10
    n = 2margin + ceil(Int, (N == 2 ? 3.0 : 1.5) * G) + 1
    s = (dt / h)^2
    c = tiVoigt(base..., axis); D = visco ? [tiVoigt(r..., axis) for r in relax] : Matrix{Float64}[]
    rates = visco ? ratesPhys .* dt : Float64[]
    x0 = ntuple(i -> (n + 1) / 2 + 0.137i, N)                                  # a point of the plane, cell units
    φ(p) = sum(normal .* (p .- x0))
    ls = flexOPT.levelSetFromFunction(p -> φ(Tuple(p)), ntuple(_ -> collect(1.0:n), N))
    foot(p) = (d = φ(p); (p .- d .* Tuple(normal), Tuple(normal), d))
    shape = ntuple(_ -> n, N)
    t = @elapsed sys = anisotropicSystem(m -> tiAssemble(recipe, m), scheme, ls, fill(c * s, shape), [fill(d * s, shape) for d in D],
        rates, ones(shape), ch.vars; foot, stiffnessAt=_ -> c * s, relaxationAt=[(_ -> d * s) for d in D])
    @printf("  G = %.0f: %d^%d nodes, %d ghosts (%d dropped), self-check %.1e, %.0f s\n", G, n, N, length(sys.map.ghosts), sys.map.dropped, sys.selfCheck, t)
    CI = CartesianIndices(shape)
    isFixed = [any(i -> I[i] <= margin || I[i] > n - margin, 1:N) for I in CI[sys.map.ownIndex]]
    Nown = length(isFixed)
    fixed = [k + (f - 1) * Nown for f in 1:N for k in 1:Nown if isFixed[k]]
    position = [h .* (Tuple(I) .- x0) for I in CI]
    cω = complex(c) - sum(D[l] * ratesPhys[l] / (im * ω + ratesPhys[l]) for l in eachindex(D); init=zeros(6, 6))
    (; sys, h, dt, rates, fixed, free=setdiff(1:N*Nown, fixed), position, cω, D, s)
end
onNodes(waves, positions) = vec(permutedims(reduce(hcat, [field(waves, p) for p in positions])))

const tangent = N == 2 ? normalize([normal[2], -normal[1]]) : normalize(cross(normal, [0.2, 1.0, 0.1]))
