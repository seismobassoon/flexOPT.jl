# Two regions of different fixed axes separated by a TILTED plane, with or without a tilted free surface above.
# Exact solution of any such plane-layered medium, constant or variable along the normal: u = exp(-i kt·x) U(s), s the
# distance along the normal, with (U, traction) integrated from the surface or the interface (RK4).
const ω = 2π * (1 - 0.05im)                      # slightly complex: a box with imposed sides resonates at real ω
const upper0 = (axis=(0.3, 0.5, 0.81), p=(A=9.0, C=6.0, F=1.8, L=1.6, N=2.6), ρ=1.0,
    d=[(A=0.5, C=0.45, F=0.10, L=0.16, N=0.2), (A=0.45, C=0.4, F=0.12, L=0.13, N=0.24)])
const lower0 = (axis=(0.75, -0.4, 0.53), p=(A=15.0, C=17.5, F=5.5, L=4.6, N=3.7), ρ=1.25,
    d=[(A=0.3, C=0.4, F=0.05, L=0.12, N=0.1), (A=0.35, C=0.3, F=0.08, L=0.1, N=0.12)])
# PROPORTIONAL (set before the include): D^l = y_l D, the case of helpers/regionalMatrixFree.jl
const weights = (0.8, 1.3)
proportional(r) = (; r..., d=[map(v -> y * v, r.d[1]) for y in weights])
const upper, lower = @isdefined(PROPORTIONAL) ? (proportional(upper0), proportional(lower0)) : (upper0, lower0)
const Vs = sqrt(1.6); const Vp = sqrt(17.5 / 1.25)
const rates2 = relaxationRates(2, 0.3, 3.0)
const normal = SVector{3}(normalize([0.31, 0.17, 0.93])); const tangent = normalize(cross(normal, SVector(0.2, 1.0, 0.1)))
const depthOfSurface = parse(Float64, get(ENV, "DEPTH", "0.6")) * Vs                     # above the interface, in units of length

"Materials at distance s from the interface; `variable`: ±20 % over about one wavelength, another phase for each constant."
profile(region, s, variable) = variable ? map(((v, a),) -> v * (1 + 0.2 * sin(4.5s / Vs + a)), zip(values(region.p), (0.0, 0.7, 1.4, 2.1, 2.8))) : values(region.p)
density(region, s, variable) = region.ρ * (variable ? 1 + 0.1 * cos(4.0s / Vs) : 1.0)
tensorAt(region, s, variable) = tiVoigt(profile(region, s, variable)..., region.axis)
relaxAt(region, l, s, variable) = tiVoigt(values(region.d[l])..., region.axis) .* (variable ? 1 + 0.15 * sin(3.0s / Vs) : 1.0)

const V6_ = [1 6 5; 6 2 4; 5 4 3]
dirs(c, a, b) = [sum(c[V6_[i, j], V6_[k, l]] * a[j] * b[l] for j in 1:3, l in 1:3) for i in 1:3, k in 1:3]
"Exact field at the points `x` (relative to a point of the interface): start (U, traction) = y0 at distance s0."
function exactField(x, kt, y0, s0; visco, variable, same=false)
    below = same ? upper : lower
    c(s) = (r = s > 0 ? upper : below; complex(tensorAt(r, s, variable)) -
        (visco ? sum(relaxAt(r, l, s, variable) .* (rates2[l] / (im * ω + rates2[l])) for l in 1:2) : zeros(6, 6)))
    function rhs(s, y, above)
        s = above ? max(s, 1e-14) : min(s, 0.0); m = c(s); u, τ = y[1:3], y[4:6]
        du = dirs(m, normal, normal) \ (τ + im * dirs(m, normal, kt) * u)
        [du; -density(above ? upper : below, s, variable) * ω^2 * u + im * (dirs(m, kt, normal) * du - im * dirs(m, kt, kt) * u)]
    end
    s = [dot(normal, p) for p in x]; out = Matrix{ComplexF64}(undef, 3, length(x))
    matrixAt(z, above) = reduce(hcat, [rhs(z, ComplexF64.(1:6 .== j), above) for j in 1:6])
    "values and slopes on a regular grid from a to b, then cubic interpolation"
    function sweep(a, b, y, above)
        m = max(2, ceil(Int, abs(b - a) / (0.004Vs))); h = (b - a) / m; Y = zeros(ComplexF64, 6, m + 1); D = zero(Y); Y[:, 1] = y
        A0 = matrixAt(a, above); constant = !variable; D[:, 1] = A0 * y
        for i in 1:m
            z = a + (i - 1) * h
            Am, A1 = constant ? (A0, A0) : (matrixAt(z + h / 2, above), matrixAt(z + h, above))
            k1 = A0 * y; k2 = Am * (y + h / 2 * k1); k3 = Am * (y + h / 2 * k2); k4 = A1 * (y + h * k3)
            y = y + h / 6 * (k1 + 2k2 + 2k3 + k4); A0 = A1; Y[:, i+1] = y; D[:, i+1] = A1 * y
        end
        for i in eachindex(x)
            (s[i] > 0) == above || continue
            t = clamp((s[i] - a) / h, 0, m); j = min(floor(Int, t), m - 1); t -= j
            v = (1 + 2t) * (1 - t)^2 * Y[1:3, j+1] + t^2 * (3 - 2t) * Y[1:3, j+2] + h * t * (1 - t)^2 * D[1:3, j+1] + h * t^2 * (t - 1) * D[1:3, j+2]
            out[:, i] = exp(-im * sum(kt .* x[i])) .* v
        end
        return y
    end
    yI = s0 > 0 ? sweep(s0, 0.0, y0, true) : (sweep(0.0, max(maximum(s), 0.1Vs), y0, true); y0)
    sweep(0.0, min(minimum(s), -0.1Vs), yI, false)
    return out
end

"Cut system of the case; `same` puts the upper medium on both sides (no contrast, only the error of the volume)."
function build(k, G; visco=false, variable=false, surface=false, same=false, margin=9, opt=RegionalAnisotropy.Options(radius=parse(Float64, get(ENV, "RADIUS", "3.5"))), size_=1.0)
    h = Vs / G; dt = 0.3h / Vp; n = 2margin + ceil(Int, size_ * G) + 1; sh = (n, n, n); s = (dt / h)^2
    x0 = SVector{3}(ntuple(i -> (n + 1) / 2 + 0.137i, 3)) .- (surface ? 0.5 * depthOfSurface / h : 0.0) .* normal
    x = [h .* (SVector{3}(Tuple(I)) - x0) for I in CartesianIndices(sh)]; dist = [dot(normal, p) for p in x]
    region(r) = Region([s .* RegionalAnisotropy.M6(tensorAt(r, d, variable)) for d in dist],
        visco ? [[s .* RegionalAnisotropy.M6(relaxAt(r, l, d, variable)) for d in dist] for l in 1:2] : Array{RegionalAnisotropy.M6,3}[],
        [density(r, d, variable) for d in dist])
    top = surface ? Surface(Vector(x0 .+ depthOfSurface / h .* normal), Vector(normal)) : nothing
    imposed = [!all(margin .< Tuple(I) .<= n - margin) for I in CartesianIndices(sh)]
    sys = regionalSystem(k, [region(upper), region(same ? upper : lower)], [top, Surface(Vector(x0), Vector(normal))], visco ? rates2 .* dt : Float64[]; opt,
        imposed)
    CI = CartesianIndices(sh); own = sys.ownNodes; Nown = length(own)
    isFixed = [any(i -> CI[p][i] <= margin || CI[p][i] > n - margin, 1:3) for p in own]
    fixed = [q + (f - 1) * Nown for f in 1:3 for q in 1:Nown if isFixed[q]]
    return (; same, imposed, sys, h, dt, x, own, fixed, free=setdiff(1:3Nown, fixed), s, visco, variable, surface, dist)
end
"Exact values on the own unknowns for the starting vector `v` (traction 0 at the free surface)."
function exactOwn(b, slowness, v)
    kt = (ω * slowness) .* tangent
    y0 = b.surface ? ComplexF64[v[1:3]; 0; 0; 0] : ComplexF64[v[1:3]; 2π * 3 .* v[4:6]]
    vec(permutedims(exactField(b.x[b.own], kt, y0, b.surface ? depthOfSurface : 0.0; b.visco, b.variable, b.same)))
end
