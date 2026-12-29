# A fluid and the anisotropic solid on the two sides of a TILTED plane, in 1, 2 or 3 dimensions, with or without a tilted
# surface above (σ·n = 0 on the solid, p = 0 on the fluid). Exact solution of the layered medium: field = exp(-i kt·x) Y(s),
# s along the normal, Y integrated by RK4: (U, σ·n) in the solid, (φ, (1/ρ) ∂φ/∂n) in the fluid, with u = grad φ / ρ, p = ω²φ.
include(joinpath(@__DIR__, "cases.jl"))
const SM = SMatrix{3,3,ComplexF64}
const water = (ρ=0.4, c=0.95Vs)                  # above the solid `lower`: ρ ratio 0.32
const core = (ρ=1.8, c=1.2Vs)                    # below the solid `upper`
planeNormal(dim) = SVector{3}(dim == 3 ? normalize([0.31, 0.17, 0.93]) : dim == 2 ? normalize([0.31, 0.95, 0.0]) : [1.0, 0.0, 0.0])
planeTangent(dim) = dim == 3 ? normalize(cross(planeNormal(3), SVector(0.2, 1.0, 0.1))) : dim == 2 ? normalize(cross(planeNormal(2), SVector(0.0, 0, 1))) : SVector(0.0, 0, 0)
fluidDensity(f, s, variable) = f.ρ * (variable ? 1 + 0.15 * sin(3.0s / Vs) : 1.0)
fluidModulus(f, s, variable) = f.ρ * f.c^2 * (variable ? 1 + 0.2 * cos(4.0s / Vs) : 1.0)

"One integration from `a` to `b` of dy/ds = A(s) y; values at the distances `s` by cubic interpolation."
function transfer(A, a, b, y, s)
    m = max(2, ceil(Int, abs(b - a) / (0.004Vs))); h = (b - a) / m; Y = [y]; D = [A(a) * y]
    for i in 1:m
        z = a + (i - 1) * h; k1 = D[end]; Am = A(z + h / 2); k2 = Am * (y + h / 2 * k1); k3 = Am * (y + h / 2 * k2); A1 = A(z + h); k4 = A1 * (y + h * k3)
        y = y + h / 6 * (k1 + 2k2 + 2k3 + k4); push!(Y, y); push!(D, A1 * y)
    end
    at(x) = (t = clamp((x - a) / h, 0, m); j = min(floor(Int, t), m - 1); t -= j;
        (1 + 2t) * (1 - t)^2 * Y[j+1] + t^2 * (3 - 2t) * Y[j+2] + h * t * (1 - t)^2 * D[j+1] + h * t^2 * (t - 1) * D[j+2])
    return y, map(at, s)
end
"Exact own unknowns of `b` (3 components per node; φ / h in the fluid) for the starting vector `v`."
function exactFluid(b, slowness, v)
    n = b.normal; kt = (ω * slowness) .* b.tangent; k2 = sum(kt .^ 2)
    function solidA(s)
        c = complex(tensorAt(b.solid, s, b.variable)) - (b.visco ? sum(relaxAt(b.solid, l, s, b.variable) .* (rates2[l] / (im * ω + rates2[l])) for l in 1:2) : zeros(6, 6))
        nn, nk, kn, kk = SM(dirs(c, n, n)), SM(dirs(c, n, kt)), SM(dirs(c, kt, n)), SM(dirs(c, kt, kt))
        a, z = inv(nn), im * (inv(nn) * nk); ρ = density(b.solid, s, b.variable)
        [z a; (-ρ * ω^2 * I + im * kn * z + kk) im * kn * a]
    end
    fluidA(s) = (ρ = fluidDensity(b.fluid, s, b.variable); SMatrix{2,2,ComplexF64}(0, k2 / ρ - ω^2 / fluidModulus(b.fluid, s, b.variable), ρ, 0))
    s = b.dist[b.own]; up, down = findall(>(0), s), findall(<=(0), s); hi, lo = max(maximum(s), 0.1Vs), min(minimum(s), -0.1Vs)
    fluidStart = SVector{2,ComplexF64}(v[1] * b.fluid.ρ * b.fluid.c / ω, v[2])
    toSolid(f) = SVector{6,ComplexF64}((f[2] .* n .+ v[3] .* cross(n, SVector(0.3, 0.5, 0.8)) .+ v[4] .* cross(n, SVector(-0.7, 0.1, 0.4)))..., (-ω^2 * f[1] .* n)...)
    toFluid(y) = SVector{2,ComplexF64}(-sum(y[4:6] .* n) / ω^2, sum(y[1:3] .* n))
    topA, lowA = b.above ? (fluidA, solidA) : (solidA, fluidA)
    if !b.surface
        f = fluidStart; y = toSolid(f); t0, l0 = b.above ? (f, y) : (y, f)
        _, U = transfer(topA, 0.0, hi, t0, s[up])
    elseif b.above
        t0 = SVector{2,ComplexF64}(0, v[2]); f, U = transfer(topA, depthOfSurface, 0.0, t0, s[up]); l0 = toSolid(f)
    else                                                       # the combination of the three motions of the surface without shear at the fluid
        ends = [transfer(topA, depthOfSurface, 0.0, SVector{6,ComplexF64}(ntuple(i -> i == j, 6)), s[up]) for j in 1:3]
        shear = reduce(hcat, [collect(y[4:6] .- sum(y[4:6] .* n) .* n) for (y, _) in ends]); w = svd(shear).V[:, 3]
        y = sum(w[j] * ends[j][1] for j in 1:3); U = sum(w[j] .* ends[j][2] for j in 1:3); l0 = toFluid(y)
    end
    _, W = transfer(lowA, 0.0, lo, l0, s[down])
    out = zeros(ComplexF64, length(s), 3)
    for (list, F) in ((up, U), (down, W)), (i, q) in enumerate(list)
        e = exp(-im * sum(kt .* b.x[b.own[q]])); y = F[i]
        length(y) == 2 ? (out[q, 1] = e * y[1] / b.h) : (out[q, :] .= e .* y[1:3])
    end
    return vec(out)
end

"""
    symmetrised(sys) -> System

The same system with symmetric matrices: K -> (K + Kᵀ)/2 for the stiffness and the inertia; the two fluid-solid couplings, which are
transposes of each other up to the error of the scheme, are replaced by exact transposes of their mean. Without attenuation the
march then keeps an energy and cannot grow. But it is no longer consistent with
the equations at the cut nodes: the error stops decreasing (2 to 8 % in 2-D). Kept as a diagnosis only. To be built with `imposed=nothing` (the rows of every node are needed).
"""
function symmetrised(sys)
    NP = length(sys.owner); n = 3NP * length(sys.regions); wet = [sys.regions[(i-1)÷3NP+1].fluid for i in 1:n]; Dw, Ds = Diagonal(Float64.(wet)), Diagonal(Float64.(.!wet))
    half(A) = dropzeros(sparse((A + sparse(transpose(A))) / 2))
    blocks = Any[ntuple(t -> half(Ds * K[t] * Ds + Dw * K[t] * Dw), 3) for K in sys.blocks]
    if any(wet) && !all(wet)
        K = sys.blocks[1]; solid = -(Ds * K[3] * Dw); fluid = sparse(transpose(Dw * (K[1] + K[2] + K[3]) * Ds)); C = (solid + fluid) / 2
        a = dot(sparse(transpose(Dw * K[3] * Ds)), fluid) / dot(fluid, fluid); Ct = sparse(transpose(C))      # weights in time of the stiffness
        blocks[1] = ntuple(t -> dropzeros(blocks[1][t] + (t == 2 ? 2.0 : -1.0) * C + (t == 2 ? 1 - 2a : a) * Ct), 3)
    end
    return RegionalAnisotropy.System((f === :blocks ? blocks : getfield(sys, f) for f in fieldnames(RegionalAnisotropy.System))...)
end

"Cut system of the case. `above`: the fluid is above the solid (ocean), else below (core). `sym`: symmetric matrices."
function buildFluid(k, G; above=true, visco=false, variable=false, surface=false, margin=9, opt=RegionalAnisotropy.Options(qWet=length(k.off) == 5^k.dim ? 3 : 2, rWet=length(k.off) == 5^k.dim ? 4.5 : 3.5), size_=1.0, sym=false)
    dim = k.dim; h = Vs / G; dt = 0.3h / Vp; n = 2margin + ceil(Int, size_ * G) + 1; sh = ntuple(d -> d <= dim ? n : 1, 3); s = (dt / h)^2
    N, active = planeNormal(dim), SVector(ntuple(d -> Float64(d <= dim), 3))
    x0 = SVector{3}(ntuple(d -> d <= dim ? (n + 1) / 2 + 0.137d : 1.0, 3)) .- (surface ? 0.5 * depthOfSurface / h : 0.0) .* N
    x = [h .* (SVector{3}(Tuple(I)) - x0) for I in CartesianIndices(sh)]; dist = [dot(N, p) for p in x]
    solid, fluid = above ? (lower, water) : (upper, core); L = visco ? 2 : 0
    S = Region([s .* RegionalAnisotropy.M6(tensorAt(solid, d, variable)) for d in dist],
        visco ? [[s .* RegionalAnisotropy.M6(relaxAt(solid, l, d, variable)) for d in dist] for l in 1:2] : Array{RegionalAnisotropy.M6,3}[], [density(solid, d, variable) for d in dist])
    F = fluidRegion(sh; κ=[s * fluidModulus(fluid, d, variable) for d in dist], ρ=[fluidDensity(fluid, d, variable) for d in dist], mechanisms=L)
    top = surface ? Surface(Vector(x0 .+ depthOfSurface / h .* N), Vector(N)) : nothing
    outer(I) = any(d -> I[d] <= margin || I[d] > n - margin, 1:dim); imposed = [outer(I) for I in CartesianIndices(sh)]
    sys = regionalSystem(k, above ? [F, S] : [S, F], [top, Surface(Vector(x0), Vector(N))], visco ? rates2 .* dt : Float64[]; opt, imposed=(sym ? nothing : imposed)); sym && (sys = symmetrised(sys))
    own = sys.ownNodes; Nown = length(own); act = activeUnknowns(sys); isFixed = imposed[own]
    isFixedU(q) = isFixed[mod1(q, Nown)]
    return (; sys, h, dt, x, own, fixed=filter(isFixedU, act), free=filter(!isFixedU, act), s, visco, variable, surface, dist, above, solid, fluid, normal=N, tangent=planeTangent(dim), imposed)
end
"Relative errors of the displacement in the solid and of φ in the fluid, on the free nodes."
function errorsOf(b, x, e)
    Nown = length(b.own); wet = [b.sys.regions[b.sys.owner[b.own[mod1(q, Nown)]]].fluid for q in b.free]
    return [norm((x-e[b.free])[m]) / norm(e[b.free][m]) for m in (.!wet, wet)]
end
