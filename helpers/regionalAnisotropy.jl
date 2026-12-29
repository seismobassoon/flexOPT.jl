# helpers/regionalAnisotropy.jl -- Claude-authored, December 2026 (src/ is not modified)
#
# 3-D elastic and viscoelastic operators for a medium made of REGIONS, each with its own FIXED symmetry axis
# and spatially variable ρ, A, C, F, L, N. Asked by N. Fuji, 28 Dec 2026, for the inversion under Caroline.
#
# 1. The OPT rows of 3DelasticTimeAnisoHetero are built from 9 scalar kernels and one mass kernel,
#        row(e; f, q) = Σ_jl Σ_μ c_ejfl(ν+μ) G_jl[μ, q] + δ_ef Σ_μ ρ(ν+μ) M[μ, q]
#    (μ: material point, q: space-time point). They do not depend on the medium, so the 21-constant recipe
#    is not built. With a fixed axis, c = T(axis)·(A, C, F, L, N): the operator is linear in the unknowns.
# 2. Regions are separated by surfaces that cut the cells anywhere: every region keeps its own field and
#    materials, joined by symmetric Nitsche terms with the OPT weights, as dev/cutCells/nitsche3D (isotropic).
#    A field is continued beyond its region by a fit to both sides under [u] = 0, [σ·n] = 0, [∇·σ/ρ] = 0;
#    at the free surface, by a fit to its own side under σ·n = 0.
# 3. Viscoelastic: σ = C:ε(u) - Σ D^l:ε(w^l), same kernels with D^l; the memory is kept node by node, and as
#    one small vector per continued node for the conditions on the surfaces.
#
# 4. Fluid regions (water, liquid core): one scalar φ, displacement = (1/ρ) grad φ, pressure p = -∂t²φ, stored as component 1.
#    Against a solid: σ·n = -p n and u·n = (1/ρ) ∂φ/∂n are the natural terms of the two weak forms, no penalty. The solid is
#    continued by a fit under zero tangential traction, the fluid by a plain fit. Sea surface: p = 0, symmetric Nitsche terms.
# 5. 1-D and 2-D: the same code on a grid (n, 1, 1) or (n, m, 1), always with the three components of the displacement.
#
# Surfaces go from top to bottom: S₀ (free surface or `nothing`), S₁, ..., S_{R-1}. φ > 0 above. Region s lies
# between S_{s-1} and S_s. No triple junction.
# Everything on the grid Δ = 1: moduli × (Δt/h)², rates × Δt. Needs flexOPT and TransverseIsotropy loaded.

module RegionalAnisotropy

using LinearAlgebra, SparseArrays, StaticArrays, Serialization, Printf
using ..flexOPT, ..TransverseIsotropy

export opt3Kernels, Region, Surface, tiRegion, fluidRegion, activeUnknowns, tiMatrix, regionalSystem, harmonicOperator, regionalMarch,
    onOwnNodes, materialProduct, harmonicGradient, directional, materialChange, extendLinearly

const V6 = SMatrix{3,3,Int}(1, 6, 5, 6, 2, 4, 5, 4, 3)
const M6 = SMatrix{6,6,Float64,36}

# ------------------------------------------------------------------ kernels

struct Kernels
    dim::Int                             # dimensions of space; the axes beyond have one point and one cell
    R::NTuple{3,NTuple{2,Array{Float64,3}}}   # per axis, test function (1) or its derivative (2): (a + K b, cell, power)
    K::NTuple{3,Int}                     # number of Taylor orders per axis
    Cm::Matrix{Float64}                  # material: (space point, Taylor orders in space)
    D::NTuple{2,Matrix{Float64}}         # field, integrated in time: ∂t⁰ and ∂t², (space-time point, orders in space)
    cells::NTuple{3,Vector{Int}}         # cells of the test support, relative to ν
    off::Vector{CartesianIndex{3}}       # space points of the stencil
    np::Int                              # powers per axis (degree + 1)
    full::Any                            # kernels of an uncut node
end
powers(dim, np) = ntuple(d -> d <= dim ? np : 1, 3)
lift(I, dim, x=1) = CartesianIndex(ntuple(d -> d <= dim ? I[d] : x, 3))
wholeCell(dim, np) = reshape(flexOPT._sMoments(flexOPT.fullCellMoments(dim, np - 1)), powers(dim, np))
const SCALAR = ("1DelasticSHTimeHetero", "2DacousticTimeHetero", "3DelasticTimeAnisoHomo")    # only their coordinates are used

"""
    opt3Kernels(; points=3, dim=3, cache=nothing)

Scalar kernels of the OPT recipe (Δ = 1), points = 3 (OPT3) or 5 (OPT5, hat W), in 1, 2 or 3 dimensions. `cache`: file to keep them.
"""
function opt3Kernels(; points=3, dim=3, cache=nothing)
    cache !== nothing && isfile(cache) && return deserialize(cache)
    eq, _ = flexOPT.famousEquations(SCALAR[dim])
    ρ = eq.vars isa Tuple ? eq.vars[1] : eq.vars; u = eq.fields isa Tuple ? eq.fields[1] : eq.fields
    itpl = (ptsSpace=1, ptsTime=1, offsetSpace=(points - 1) / 2, offsetTime=1, YorderBspace=-1, YorderBtime=-1)
    options = flexOPT.TaylorOptions(itpl, 2)
    trial = (orderBtime=1, orderBspace=1, pointsInSpace=points, pointsInTime=3, nuGeometryMode=:middle,
        nuCentre=nothing, exactTaylorTotalDegree=nothing)
    scalar = merge(eq, (exprs=(ρ * u,), fields=(u,), vars=(ρ,)))
    block(derived) = flexOPT._cutCellBlock(scalar, trial, options, options, SVector(ntuple(_ -> 1.0, dim + 1)),
        :hierarchical_constrained, [derived; zeros(Int, dim)])
    # test function derived along x only, then not at all: the 1-D pieces of both kinds
    b, g = block(1); b0, _ = block(0)
    size(b.C, 3) == size(b.Cc, 3) == 1 || error("one expansion point expected")
    K, Kt, nt = size(b.spacePieces[1], 1), size(b.timeIntegral, 1), 3; ns = points^dim
    piece(b) = (p = b.spacePieces[1]; reshape(p, K * K, size(p, 5), size(p, 6)))
    points4 = [Tuple(Int.(p)) for p in vec(g.pointsIndices)]
    points4 == vec([Tuple(I) for I in CartesianIndices((ntuple(_ -> points, dim)..., 3))]) || error("unexpected order of the points")
    Cc = dropdims(sum(reshape(b.Cc[:, :, 1], ns, nt, K^dim, Kt); dims=2); dims=2)
    maximum(abs, Cc[:, :, 2:end]) < 1e-10 * maximum(abs, Cc) || error("material expansion depends on time")
    C = reshape(b.C[:, :, 1], ns * nt, K^dim, Kt)
    inTime(n) = sum(C[:, :, l+1] .* b.timeIntegral[l-n+1, 1, 1, 1] for l in n:Kt-1)
    off = [lift(p, dim, 0) - lift(g.ν, dim, 0) for p in points4[1:ns]]
    R = (piece(b0), piece(b)); np = max(size(R[1], 3), size(R[2], 3)); none = (ones(1, 1, 1), zeros(1, 1, 1))
    k = Kernels(dim, ntuple(d -> d <= dim ? R : none, 3), ntuple(d -> d <= dim ? K : 1, 3), Cc[:, :, 1], (inTime(0), inTime(2)),
        ntuple(d -> d <= dim ? b.cellOffsets[1] : [0], 3), off, np, nothing)
    m = wholeCell(dim, np)
    k = Kernels(dim, k.R, k.K, k.Cm, k.D, k.cells, off, np, volumeKernels(k, _ -> m))
    cache !== nothing && (mkpath(dirname(cache)); serialize(cache, k))
    return k
end

"Space integrals of (test function derived along `j`, 0: not) × trial monomial a × material monomial b, per axis."
function slots(k::Kernels, moment, j)
    K1, K2, K3 = k.K .^ 2; n1, n2, n3 = length.(k.cells); _, p2, p3 = powers(k.dim, k.np)
    R(d) = k.R[d][d == j ? 2 : 1]
    t = zeros(K1 * K2, K3); X = zeros(K1, p2 * p3); Y = zeros(K1 * K2, p3)
    # one axis after the other, summed over its cells before the next one
    for c3 in 1:n3
        fill!(Y, 0.0); anyY = false
        for c2 in 1:n2
            fill!(X, 0.0); anyX = false
            for c1 in 1:n1
                A = moment(CartesianIndex(k.cells[1][c1], k.cells[2][c2], k.cells[3][c3]))
                A === nothing && continue
                r = R(1); mul!(X, view(r, :, c1, :), reshape(view(A::Array{Float64,3}, 1:size(r, 3), :, :), size(r, 3), p2 * p3), 1.0, 1.0); anyX = true
            end
            anyX || continue
            r = R(2); n = size(r, 3); anyY = true
            for z in 1:p3
                mul!(reshape(view(Y, :, z), K1, K2), view(X, :, (z-1)*p2+1:(z-1)*p2+n), transpose(view(r, :, c2, :)), 1.0, 1.0)
            end
        end
        anyY || continue
        r = R(3); mul!(t, view(Y, :, 1:size(r, 3)), transpose(view(r, :, c3, :)), 1.0, 1.0)
    end
    return reshape(t, K1, K2, K3)
end

"Matrix (material monomial, trial monomial) of the space integrals for a trial derivative along `l` (0: none)."
function monomials(k::Kernels, t::Array{Float64,3}, l)
    K1, K2, K3 = k.K; S = zeros(K1, K2, K3, K1, K2, K3); n1, n2, n3 = l == 1, l == 2, l == 3
    @inbounds for c3 in 1+n3:K3, c2 in 1+n2:K2, c1 in 1+n1:K1, m3 in 1:K3, m2 in 1:K2, m1 in 1:K1
        S[m1, m2, m3, c1, c2, c3] = t[c1-n1+(m1-1)*K1, c2-n2+(m2-1)*K2, c3-n3+(m3-1)*K3]
    end
    return reshape(S, K1 * K2 * K3, K1 * K2 * K3)
end

"Kernel [material point, space-time point] of a trial derivative along `l` (0: none), of time order 0 or 2."
kernel(k::Kernels, t, l; time=0) = (k.Cm * monomials(k, t, l)) * transpose(k.D[time == 0 ? 1 : 2])
"The same for a material equal to 1: [space-time point]."
unitKernel(k::Kernels, t; time=0) = k.D[time == 0 ? 1 : 2] * (transpose(monomials(k, t, 0)) * vec(sum(k.Cm; dims=1)))

"The volume kernels of a node: G[j, l], M, and f (force, [space-time point])."
function volumeKernels(k::Kernels, moment)
    t0 = slots(k, moment, 0)
    G = Matrix{Matrix{Float64}}(undef, 3, 3)
    none = zeros(size(k.Cm, 1), size(k.D[1], 1))
    for j in 1:3
        j <= k.dim || (G[j, :] .= Ref(none); continue)
        t = slots(k, moment, j)
        for l in 1:3; G[j, l] = l <= k.dim ? kernel(k, t, l) : none; end
    end
    return (G=G, M=kernel(k, t0, 0; time=2), f=unitKernel(k, t0))
end

"Boundary kernels of a node: F[d, l] = ∮ W n_d ∂_l u, V = ∮ W u, S[d, c] = ∮ ∂_d W n_c u, N[d] = ∮ W n_d u, N2[d] = ∮ W n_d ∂t²u."
function boundaryKernels(k::Kernels, moments)
    none = zeros(size(k.Cm, 1), size(k.D[1], 1)); zero_ = zeros(size(k.D[1], 1)); inside(d...) = all(<=(k.dim), d)
    F = fill(none, 3, 3); S = fill(zero_, 3, 3); N = fill(zero_, 3); N2 = fill(zero_, 3)
    for d in 1:k.dim
        t = slots(k, moments(1 + d), 0); N[d] = unitKernel(k, t); N2[d] = unitKernel(k, t; time=2)
        for l in 1:k.dim; F[d, l] = kernel(k, t, l); end
    end
    V = unitKernel(k, slots(k, moments(1), 0))
    for d in 1:k.dim, c in 1:k.dim; S[d, c] = unitKernel(k, slots(k, moments(1 + c), d)); end
    return (; F, V, S, N, N2)
end

# ------------------------------------------------------------------ medium

"""
    Region(C, D, ρ)

Materials of one region, given on the WHOLE grid (values outside the region are its smooth continuation, see
`extendLinearly`): `C` array of 6×6 stiffness, `D[l]` arrays of relaxation tensors, `ρ` array.
"""
struct Region{TC<:AbstractArray{M6,3},TD<:AbstractArray{M6,3},TR<:AbstractArray{<:Real,3}}
    C::TC
    D::Vector{TD}
    ρ::TR
    fluid::Bool
end
Region(C, D, ρ) = Region(C, isempty(D) ? typeof(C)[] : identity.(D), ρ, false)

"6×6 stiffness of each of the five constants for a fixed axis: c = Σ_m T[m] × (A, C, F, L, N)[m]."
tiMatrix(axis) = [M6(tiVoigt((Float64.(1:5 .== m))..., axis)) for m in 1:5]

"""
    tiRegion(shape, axis; A, C, F, L, N, ρ, yields=[])

Region with a fixed symmetry axis. Constants are numbers or arrays; `yields[l]` = (A=, C=, F=, L=, N=).
"""
function tiRegion(shape, axis; A, C, F, L, N, ρ, yields=[])
    T = tiMatrix(axis); at(a, I) = a isa Number ? a : a[I]
    tensor(p) = [sum(T[m] * at(p[m], I) for m in 1:5) for I in CartesianIndices(shape)]
    return Region(tensor((A, C, F, L, N)), [tensor((y.A, y.C, y.F, y.L, y.N)) for y in yields],
        [Float64(at(ρ, I)) for I in CartesianIndices(shape)])
end

"""
    fluidRegion(shape; κ, ρ, mechanisms=0)

Fluid of bulk modulus κ (same scaling as the moduli of the solids, × (Δt/h)²) and density ρ, numbers or arrays. Its unknown φ
is component 1 of the region (grid units: displacement = (1/ρ) grad φ, p = -(second difference of φ in time)). Written as an "elastic"
tensor with L = 1/ρ, F = -1/ρ, whose first equation is div((1/ρ) grad φ), and a "density" 1/κ. `mechanisms`: as many as the solids.
"""
function fluidRegion(shape; κ, ρ, mechanisms=0)
    b = 1 ./ ρ; r = tiRegion(shape, (0, 0, 1); A=b, C=b, F=-b, L=b, N=b, ρ=1 ./ κ)
    return Region(r.C, [fill(zero(M6), shape) for _ in 1:mechanisms], r.ρ, true)
end

"""
    Surface(φ, foot)

`φ(x)` signed, > 0 above; `foot(x) -> (point, unit normal upwards)`; x in cell units, node (1,1,1) at (1,1,1).
"""
struct Surface{A,B}
    φ::A
    foot::B
end
"Plane through x0 with normal n."
Surface(x0::AbstractVector, n::AbstractVector) = (m = SVector{3}(normalize(n)); p = SVector{3}(x0);
    Surface(x -> dot(m, SVector{3}(x) - p), x -> (y = SVector{3}(x); (y - dot(m, y - p) * m, m))))

"Continue `a` linearly outside `inside` (least squares on the values of the region within `radius`)."
function extendLinearly(a::Array{T,3}, inside; reach=6, radius=3.5) where {T}
    out = copy(a); CI = CartesianIndices(a)
    near = [CartesianIndex(o) for o in Iterators.product(-reach:reach, -reach:reach, -reach:reach)]
    sort!(near; by=o -> sum(abs2, Tuple(o)))
    fallback = sum(a[inside]) / count(inside)
    for J in CI
        inside[J] && continue
        k = findfirst(o -> checkbounds(Bool, a, J + o) && inside[J+o], near)
        k === nothing && (out[J] = fallback; continue)
        c = J + near[k]; R = ceil(Int, radius)
        pts = [c + o for o in CartesianIndices((-R:R, -R:R, -R:R)) if sum(abs2, Tuple(o)) <= radius^2 && checkbounds(Bool, a, c + o) && inside[c+o]]
        B = reduce(vcat, [[1.0 (Tuple(p) .- Tuple(c))...] for p in pts])
        w = [1.0 (Tuple(J) .- Tuple(c))...] * pinv(B)
        out[J] = sum(w[i] * a[pts[i]] for i in eachindex(pts))
    end
    return out
end

function interpolate(a::AbstractArray{T,3}, x) where {T}
    i = ntuple(d -> clamp(floor(Int, x[d]), 1, max(1, size(a, d) - 1)), 3); f = ntuple(d -> x[d] - i[d], 3)
    sum(prod(ntuple(d -> o[d] == 1 ? f[d] : 1 - f[d], 3)) * a[CartesianIndex(min.(i .+ o, size(a)))] for o in Iterators.product(0:1, 0:1, 0:1))
end

# ------------------------------------------------------------------ continuation of the fields

Base.@kwdef struct Options
    γ::Float64 = 10.0             # Nitsche penalty, × largest modulus
    θ::Float64 = 1.0              # symmetric term
    q::Int = 2                    # degree of the continuation
    qWet::Int = 2                 # the same on both sides of a fluid-solid surface
    rWet::Float64 = 3.5           # OPT5: qWet = 3, rWet = 4.5
    radius::Float64 = 3.5
    sigma::Float64 = 2.0
end

const _exponents = Dict((q, dim) => [Tuple(I) .- 1 for I in CartesianIndices(ntuple(d -> d <= dim ? q + 1 : 1, 3)) if sum(Tuple(I)) - 3 <= q] for q in 1:4, dim in 1:3)
dimension(owner) = count(>(1), size(owner))
_pow(x, n) = n == 0 ? 1.0 : n == 1 ? x : x^n
_mono(x, ex) = [_pow(x[1], e[1]) * _pow(x[2], e[2]) * _pow(x[3], e[3]) for e in ex]
"Derivative along the axes `js` of the monomials at x."
function _d(x, ex, js...)
    map(ex) do e
        c = 1.0
        for j in js; c *= e[j]; c == 0 && return 0.0; e = Base.setindex(e, e[j] - 1, j); end
        c * _pow(x[1], e[1]) * _pow(x[2], e[2]) * _pow(x[3], e[3])
    end
end
_blocks(g) = kron(Matrix(1.0I, 3, 3), g)
"σ·n of the polynomial coefficients, at x (relative to the foot point)."
function _traction(c, n, x, ex)
    nb = length(ex); T = zeros(3, 3nb)
    for l in 1:3
        g = _d(x, ex, l)
        for k in 1:3, i in 1:3
            a = c[V6[i, 1], V6[k, l]] * n[1] + c[V6[i, 2], V6[k, l]] * n[2] + c[V6[i, 3], V6[k, l]] * n[3]
            @inbounds for b in 1:nb; T[i, (k-1)*nb+b] += a * g[b]; end
        end
    end
    return T
end
"∇·σ of the coefficients at the foot point; `slope[j]` = ∂c/∂x_j."
function _divergence(c, slope, ex)
    nb = length(ex); T = zeros(3, 3nb); x0 = (0.0, 0.0, 0.0)
    for j in 1:3, l in 1:3
        second = _d(x0, ex, j, l); first_ = _d(x0, ex, l)
        for i in 1:3, k in 1:3
            a, b = c[V6[i, j], V6[k, l]], slope[j][V6[i, j], V6[k, l]]
            for q in 1:nb; T[i, (k-1)*nb+q] += a * second[q] + b * first_[q]; end
        end
    end
    return T
end

"""
Continuation at node J of the field of one side. Unknown coefficients p (of both sides when `kind` is :welded, else of one),
conditions M_C p = Σ_l M_l p̃_l with p̃_l the low-passed coefficients. Returns the nodes used, P and Q (p = P u + Q τ, τ the memory
part of the conditions), the M_l, and the evaluation `e` (value = e p, plus u(J) if `own`).
`sides` = the regions (one, or minus then plus side), `which` = the continued one. Conditions on the surface, by `kind`:
:welded [u] = 0, [σ·n] = 0, [∇·σ/ρ] = 0;  :free σ·n = 0;  :pressure φ = 0, ∇·(∇φ/ρ) = 0;  :wet tangential part of σ·n = 0;  :none.
"""
function continuation(J, sides, which, surface, owner, labels, β, opt::Options, kind; beyond=false)
    two = kind === :welded; q = kind in (:wet, :none) ? opt.qWet : opt.q; dim = dimension(owner)
    ex = _exponents[(q, dim)]; nb = length(ex); nf = sides[1].fluid ? 1 : 3
    xb, n0 = surface.foot(Float64.(Tuple(J)))
    c0 = CartesianIndex(Tuple(round.(Int, xb)))
    function within(radius)
        found = [CartesianIndex{3}[] for _ in sides]; R = ceil(Int, radius) + 1
        for o in CartesianIndices(ntuple(d -> d <= dim ? (-R:R) : (0:0), 3))
            K = c0 + o
            (checkbounds(Bool, owner, K) && sum(abs2, Tuple(K) .- Tuple(xb)) <= radius^2) || continue
            k = findfirst(==(owner[K]), labels); k === nothing || push!(found[k], K)
        end
        return found
    end
    radius = kind in (:wet, :none) ? opt.rWet : opt.radius; lists = within(radius)
    for wider in 1:5                                     # corners of the grid, thin layers
        all(l -> length(l) >= nb + 2, lists) && break
        lists = within(radius + wider / 2)
    end
    all(l -> length(l) >= nb, lists) || error("continuation at $J: too few nodes ($(length.(lists))) for $nb monomials")
    rel(x) = Tuple(SVector{3}(x) - xb)
    L = length(β); modulus = maximum(maximum(abs, interpolate(s.C, xb)) for s in sides); columns = nf * nb * length(sides)
    rows = [Matrix{Float64}[] for _ in 0:L]              # conditions: elastic part, then one set per mechanism
    tangents(n) = (t = normalize(dim == 2 ? cross(n, SVector(0.0, 0, 1)) : cross(n, abs(n[1]) < 0.9 ? SVector(1.0, 0, 0) : SVector(0.0, 1, 0))); (t, cross(n, t)))
    t1, t2 = tangents(n0)
    signed(f) = two ? hcat(f(sides[1]), -f(sides[2])) : f(sides[1])
    field_(s, l) = l == 0 ? s.C : s.D[l]
    part(T) = nf == 3 ? T : T[1:1, 1:nb]                 # a fluid has the first component only
    traction(l, y, ny) = signed(s -> part(_traction(interpolate(field_(s, l), y), ny, rel(y), ex))) ./ modulus
    unit(j) = SVector(ntuple(d -> 0.5 * (d == j), 3))
    slope(a) = [interpolate(a, xb + unit(j)) - interpolate(a, xb - unit(j)) for j in 1:3]
    acceleration(l) = signed(s -> part(_divergence(interpolate(field_(s, l), xb), slope(field_(s, l)), ex)) ./ interpolate(s.ρ, xb)) ./ modulus
    function values_(y)
        C0 = nf == 3 ? _blocks(_mono(rel(y), ex)') : collect(_mono(rel(y), ex)')
        push!(rows[1], two ? hcat(C0, -C0) : C0); for l in 1:L; push!(rows[l+1], zero(rows[1][end])); end
    end
    onPlane(n) = dim == 3 ? (n + 1) * (n + 2) ÷ 2 : dim == 2 ? n + 1 : 1      # monomials of degree n on the surface
    top = kind === :none ? -1 : kind in (:free, :wet) ? q - 1 : q             # degree up to which the conditions hold along it
    for a in -q:q, b in -q:q
        abs(a) + abs(b) <= top && (dim == 3 || b == 0) && (dim > 1 || a == 0) || continue
        y, ny = surface.foot(Tuple(xb + 0.7a * t1 + 0.7b * t2))
        kind in (:welded, :pressure) && values_(y)
        kind in (:welded, :free) && for l in 0:L; push!(rows[l+1], traction(l, y, ny)); end
        kind === :wet && (w = tangents(ny); for l in 0:L; push!(rows[l+1], [w[1]'; w[2]'] * traction(l, y, ny)); end)
    end
    independent = kind === :welded ? nf * (onPlane(q) + onPlane(q - 1)) : kind === :free ? 3onPlane(q - 1) : kind === :wet ? 2onPlane(q - 1) : kind === :pressure ? onPlane(q) : 0
    if kind in (:welded, :pressure) && q >= 2
        for l in 0:L; push!(rows[l+1], acceleration(l)); end
        independent += nf
    end
    M = [isempty(r) ? zeros(0, columns) : reduce(vcat, r) for r in rows]
    Mi = L == 0 ? M[1] : M[1] - sum(β[l] * M[l+1] for l in 1:L)
    if independent == 0
        Z = Matrix(1.0I, columns, columns); pseudo = zeros(columns, 0)
    else
        F = svd(Mi; full=true); Z = F.V[:, independent+1:end]
        pseudo = F.V[:, 1:independent] * Diagonal(1 ./ F.S[1:independent]) * F.U[:, 1:independent]'
    end
    pts = reduce(vcat, lists); np = length(pts)
    w = [exp(-sum(abs2, Tuple(K) .- Tuple(xb)) / (2opt.sigma^2)) for K in pts]
    B = zeros(nf * np, columns); i = 0
    for (k, list) in enumerate(lists), K in list
        i += 1; m = w[i] .* _mono(rel(Float64.(Tuple(K))), ex)
        for f in 1:nf; B[i+(f-1)*np, (k-1)*nf*nb+(f-1)*nb+1:(k-1)*nf*nb+f*nb] .= m; end
    end
    fit = Z * pinv(B * Z)
    P = fit .* repeat(w, nf)'
    Q = pseudo - fit * (B * pseudo)
    m = collect(_mono(rel(Float64.(Tuple(J))), ex)'); nf == 3 && (m = _blocks(m))
    # behind the other region there is no u(J) of the neighbour to start from: the polynomial of the side itself
    e = beyond ? (which == 1 ? hcat(m, zero(m)) : hcat(zero(m), m)) : two ? (which == 1 ? hcat(m, -m) : hcat(-m, m)) : m
    nf == 1 && (e = [e; zeros(2, columns)]; P = [P zeros(columns, 2np)])      # three components everywhere
    # P is needed again only when the conditions have a memory
    return (; pts, E=e * P, e, P=(L == 0 ? zeros(0, 0) : P), Q, M=M[2:end], own=two && !beyond)
end

# ------------------------------------------------------------------ system

struct System
    kernels::Kernels; opt::Options; regions::Vector{Region}; surfaces::Vector{Any}; rates::Vector{Float64}
    α::Vector{Float64}; β::Vector{Float64}; owner::Array{Int,3}; ownNodes::Vector{Int}; modulus::NTuple{2,Float64}    # solids, fluids
    rows::Vector{Tuple{Int,CartesianIndex{3},Vector{Int}}}    # (region, node, surfaces of the region in its support)
    part::Any                                         # part(s, cell): moments of a cell in region s
    crossed::Vector{Dict{CartesianIndex{3},Vector{Array{Float64,3}}}}   # boundary moments of the crossed cells
    store::Dict{Any,Any}                              # kernels of the cut nodes, when they are kept
    ghosts::Vector{Any}                               # (region, node, surface, continuation)
    blocks::Vector{Any}; force::SparseMatrixCSC{Float64,Int}
    X::SparseMatrixCSC{Float64,Int}                   # own unknowns -> extended fields
end

nNodes(s) = length(s.owner); nExt(s) = 3nNodes(s) * length(s.regions)
"Columns of the own unknowns in the list of all the extended fields."
onOwnNodes(sys) = [(sys.owner[p] - 1) * 3nNodes(sys) + (f - 1) * nNodes(sys) + p for f in 1:3 for p in sys.ownNodes]

"The own unknowns that exist: all in a solid, component 1 in a fluid (the others are to be left out of the system)."
activeUnknowns(sys) = (N = length(sys.ownNodes); [q + (f - 1) * N for f in 1:3 for q in 1:N if f == 1 || !sys.regions[sys.owner[sys.ownNodes[q]]].fluid])
"What joins the two sides of surface i."
kindOf(regions, i) = i == 1 ? (regions[1].fluid ? :pressure : :free) : regions[i].fluid == regions[i-1].fluid ? :welded : :wet

"Coefficients [space-time point, field, equation] of a volume or flux row."
function contract!(out, G, C, ν, off, sh, scale)
    np = length(off)
    at(m) = C[CartesianIndex(clamp.(Tuple(ν + off[m]), 1, sh))]
    uniform = all(m -> at(m) == at(1), 2:np)
    for j in 1:3, l in 1:3
        g = G[j, l]; iszero(g) && continue
        if uniform
            s = vec(sum(g; dims=1)); c = at(1)
            for e in 1:3, f in 1:3
                v = scale * c[V6[e, j], V6[f, l]]; v == 0 || (view(out, :, f, e) .+= v .* s)
            end
        else
            for e in 1:3, f in 1:3
                w = [at(m)[V6[e, j], V6[f, l]] for m in 1:np]
                all(iszero, w) || mul!(view(out, :, f, e), transpose(g), w, scale, 1.0)
            end
        end
    end
    return out
end
massRow(M, ρ, ν, off, sh) = transpose(M) * [ρ[CartesianIndex(clamp.(Tuple(ν + o), 1, sh))] for o in off]

"""
    regionalSystem(kernels, regions, surfaces, rates; opt, imposed)

`surfaces[1]` is the free surface or `nothing`, then the R-1 interfaces, top to bottom. `imposed`: nodes whose
displacement will be prescribed (sides of the box): their equations are not built. `modulus`: scale of the penalty
(largest stiffness by default); keep it fixed during an inversion. `keep`: bytes allowed to store the kernels of the
cut nodes; beyond, they are computed again at every use. `volume=false`: no matrix; keeps only the rows that are not the
plain row of a node inside its region, and `digest(continued node)` instead of its large matrices, for helpers/regionalMatrixFree.jl.
"""
function regionalSystem(k::Kernels, regions, surfaces, rates=Float64[]; opt=Options(), imposed=nothing, modulus=nothing, keep=2e9, volume=true, digest=identity, verbose=true)
    length(surfaces) == length(regions) || throw(ArgumentError("one surface (or nothing) above each region"))
    sh = size(regions[1].ρ); CI = CartesianIndices(sh); LI = LinearIndices(sh); NP = length(CI); nR = length(regions)
    L = length(rates); α = (1 .- rates ./ 2) ./ (1 .+ rates ./ 2); β = (rates ./ 2) ./ (1 .+ rates ./ 2)
    all(r -> length(r.D) == L, regions) || throw(ArgumentError("one relaxation tensor per rate in every region"))
    dim = k.dim; all(d -> (sh[d] > 1) == (d <= dim), 1:3) || throw(ArgumentError("grid $sh for kernels in $dim-D"))
    axes_ = ntuple(d -> collect(1.0:sh[d]), dim); nCells = ntuple(d -> d <= dim ? sh[d] - 1 : 1, 3)
    φ = [s === nothing ? nothing : [s.φ(Float64.(Tuple(I))) for I in CI] for s in surfaces]
    geom = [s === nothing ? nothing : flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(x -> s.φ(ntuple(d -> d <= dim ? x[d] : 1.0, 3)), axes_); maxDegree=k.np - 1) for s in surfaces]
    for i in eachindex(φ); φ[i] === nothing || (φ[i] = reshape(geom[i].levelSet.φ, sh)); end
    states_ = [g === nothing ? nothing : reshape(g.state, nCells) for g in geom]
    # owner: 0 above the free surface, else the region
    owner = zeros(Int, sh)
    for I in CI
        s = 1
        φ[1] !== nothing && φ[1][I] > 0 && continue
        while s < nR && φ[s+1][I] <= 0; s += 1; end
        owner[I] = s
    end
    ownNodes = findall(!iszero, vec(owner)); rank = zeros(Int, NP); rank[ownNodes] .= eachindex(ownNodes); Nown = length(ownNodes)
    full = whole(k)
    below = [g === nothing ? nothing : Dict(lift(c, dim) => reshape(flexOPT._sMoments(m), powers(dim, k.np)) for (c, m) in g.moments) for g in geom]
    # part of cell c in region s: nothing, :full, or its moments
    state(i, c) = states_[i][CartesianIndex(clamp.(Tuple(c), 1, nCells))]
    isCut(i, c) = checkbounds(Bool, states_[i], c) && states_[i][c] == 2
    function part(s, c)
        if geom[s] !== nothing
            isCut(s, c) && return below[s][c]
            state(s, c) == 1 || state(s, c) == 2 || return nothing
        end
        if s < nR
            isCut(s + 1, c) && return full .- below[s+1][c]
            state(s + 1, c) == 1 && return nothing
        end
        return full
    end
    around = collect(support(k))
    # boundary moments of the interfaces
    crossed = [Dict{CartesianIndex{3},Vector{Array{Float64,3}}}() for _ in 1:nR]
    for i in 1:nR, c in CartesianIndices(nCells)
        i == 1 && (surfaces[1] === nothing || !regions[1].fluid) && continue
        f = φ[i][ntuple(d -> d <= dim ? (c[d]:c[d]+1) : 1, dim)..., ntuple(_ -> 1, 3 - dim)...]
        (all(<=(0.0), f) || all(>(0.0), f)) && continue
        m = cellBoundaryMoments(f, k.np - 1); maximum(abs, m[1]) > 1e-14 && (crossed[i][c] = m)
    end
    rows = Tuple{Int,CartesianIndex{3},Vector{Int}}[]
    # a row counts if it is that of a free node, or is sent back to one by the continuation
    reach = ceil(Int, max(opt.radius, opt.rWet) + sqrt(dim) * length(k.cells[1]) / 2); isFree(G) = owner[G] != 0 && !imposed[G]
    function useful(s, G)
        imposed === nothing && return true
        owner[G] == s && isFree(G) && return true
        near = CartesianIndices(ntuple(d -> max(1, G[d] - reach):min(sh[d], G[d] + reach), 3))
        return owner[G] != s && any(isFree, near)
    end
    h = maximum(o -> maximum(abs, Tuple(o)), k.off); one_ = CartesianIndex(1, 1, 1)
    window(G) = view(owner, max(G - h * one_, one_):min(G + h * one_, last(CI)))
    plain(s, G) = owner[G] == s && all(==(s), window(G)) && all(o -> part(s, G + o) === full, around)
    candidates = volume ? CI : mixedNodes(owner, h + 1)
    for s in 1:nR, G in candidates
        (any(o -> part(s, G + o) !== nothing, around) && useful(s, G)) || continue
        volume || !plain(s, G) || continue
        push!(rows, (s, G, [i for i in s:min(s + 1, nR) if any(o -> haskey(crossed[i], G + o), around)]))
    end
    # continued nodes: read by a row, not owned by its region
    wanted = [falses(sh) for _ in 1:nR]
    for (s, G, i) in rows
        for r in unique([s; i; i .- 1]), o in (r == 0 ? k.off[1:0] : k.off)
            checkbounds(Bool, owner, G + o) && (wanted[r][G+o] = true)
        end
        wanted[s][G] = true
    end
    jobs = [(s, J) for s in 1:nR for J in CI if wanted[s][J] && owner[J] != s]
    ghosts = Vector{Any}(undef, length(jobs))
    t1 = @elapsed Threads.@threads :dynamic for a in eachindex(jobs)
        s, J = jobs[a]; ghosts[a] = digest(continuedNode(s, J, regions, surfaces, φ, owner, β, opt))
    end
    largest(fluid) = maximum(maximum(maximum(abs, c) for c in view(r.C, owner .== s); init=0.0) for (s, r) in enumerate(regions) if r.fluid == fluid; init=0.0)
    modulus = modulus === nothing ? (largest(false), largest(true)) : modulus isa Number ? (Float64(modulus), largest(true)) : modulus
    volume || return System(k, opt, regions, surfaces, rates, α, β, owner, ownNodes, modulus, rows, part, crossed, Dict(), ghosts, [], spzeros(0, 0), spzeros(0, 0))
    X = continuationMatrix(ghosts, owner, ownNodes, rank, wanted, nR)
    draft = System(k, opt, regions, surfaces, rates, α, β, owner, ownNodes, modulus, rows, part, crossed, Dict(), ghosts, [], spzeros(0, 0), X)
    nCut = count(((s, G, _),) -> isCutNode(draft, s, G), rows); onΓ = length(unique((G, j) for (_, G, i) in rows for j in i))
    bytes = 8 * length(k.off)^2 * 3 * (10nCut + 9onΓ)
    t2 = @elapsed begin
        bytes <= keep && fillStore!(draft)
        blocks, force = assembleRows(draft, vcat([[r.C for r in regions]], [[r.D[l] for r in regions] for l in 1:L]), [r.ρ for r in regions])
    end
    verbose && @printf("  regional system: %s nodes, %d regions, %d cut rows, %d on the interfaces, %d continued nodes (continuation %.0f s, rows %.0f s, kernels %.1f GB%s)\n",
        join(sh, "×"), nR, nCut, onΓ, length(ghosts), t1, t2, bytes / 1e9, isempty(draft.store) ? " not kept" : "")
    return System(k, opt, regions, surfaces, rates, α, β, owner, ownNodes, modulus, rows, part, crossed, draft.store, ghosts, blocks, force, X)
end

"Nodes with another owner within `h` nodes."
function mixedNodes(owner, h)
    lo, hi = copy(owner), copy(owner)
    for d in 1:3, _ in 1:h
        a, b = copy(lo), copy(hi); n = size(owner, d)
        for (i, j) in ((1:n-1, 2:n), (2:n, 1:n-1))
            x, y = selectdim(lo, d, i), selectdim(a, d, j); x .= min.(x, y)
            x, y = selectdim(hi, d, i), selectdim(b, d, j); x .= max.(x, y)
        end
    end
    return findall(lo .!= hi)
end

"Which surface a continued node belongs to, and its continuation."
function continuedNode(s, J, regions, surfaces, φ, owner, β, opt)
    i = owner[J] > s ? s + 1 : s                      # surface between region i-1 (above) and i (below)
    kind = kindOf(regions, i)
    if kind !== :welded
        kind === :wet && regions[s].fluid && (kind = :none)
        return (s, J, i, continuation(J, (regions[s],), 1, surfaces[i], owner, (s,), β, opt, kind))
    end
    beyond = !(owner[J] in (i - 1, i))                # thin layer: J lies behind the next region
    return (s, J, i, continuation(J, (regions[i], regions[i-1]), s == i ? 1 : 2, surfaces[i], owner, (i, i - 1), β, opt, :welded; beyond))
end

"∫ over the triangle PQR of s₁^a s₂^b s₃^c, s = 2y - 1 (Gauss rule on the collapsed square)."
function triangleMoments(P::SVector{3,Float64}, Q::SVector{3,Float64}, R::SVector{3,Float64}, twice::Float64, x::Vector{Float64}, g::Vector{Float64}, p::Int)
    area = zeros(p + 1, p + 1, p + 1); pw = ones(p + 1, 3)
    for i in eachindex(x), j in eachindex(x)
        ξ, η = x[i], x[j] * (1 - x[i]); w = twice * g[i] * g[j] * (1 - x[i])
        y = 2 .* ((1 - ξ - η) .* P .+ ξ .* Q .+ η .* R) .- 1
        for d in 1:3, e in 1:p; pw[e+1, d] = pw[e, d] * y[d]; end
        @inbounds for c3 in 1:p+1, c2 in 1:p+1
            r = w * pw[c3, 3] * pw[c2, 2]
            for c1 in 1:p+1; area[c1, c2, c3] += r * pw[c1, 1]; end
        end
    end
    return area
end

"The same in 2-D (segments) and in 1-D (a point), on arrays with one power along the missing axes."
function cellBoundaryMoments(f::AbstractVector, p)
    s = 2f[1] / (f[1] - f[2]) - 1; m = reshape([s^a for a in 0:p], p + 1, 1, 1)
    return [m, sign(f[2] - f[1]) .* m, zero(m), zero(m)]
end
function cellBoundaryMoments(f::AbstractMatrix, p)
    B = [zeros(p + 1, p + 1, 1) for _ in 1:4]; m = p + 1
    E = eigen(SymTridiagonal(zeros(m), [k / sqrt(4k^2 - 1) for k in 1:m-1])); x = (E.values .+ 1) ./ 2; g = E.vectors[1, :] .^ 2
    for verts in flexOPT.kuhnSimplices(2)
        v = [SVector{2,Float64}(Float64.(a)) for a in verts]; h = [Float64(f[CartesianIndex(a .+ 1)]) for a in verts]
        ins = findall(<=(0.0), h); out = findall(>(0.0), h)
        (isempty(ins) || isempty(out)) && continue
        P, Q = [v[i] + (h[i] / (h[i] - h[j])) * (v[j] - v[i]) for i in ins for j in out]
        n = normalize(permutedims(hcat(v[2] - v[1], v[3] - v[1])) \ [h[2] - h[1], h[3] - h[1]]); len = norm(Q - P)
        for (t, w) in zip(x, g)
            s = 2 .* (P .+ t .* (Q .- P)) .- 1; a = [len * w * s[1]^i * s[2]^j for i in 0:p, j in 0:p]
            B[1] .+= a; for d in 1:2; B[1+d] .+= n[d] .* a; end
        end
    end
    return B
end
"Boundary moments ∫_{Γ∩cell} s^a {1, n₁, n₂, n₃} (cell units, n towards φ > 0), as dev/cutCells/nitsche3D."
function cellBoundaryMoments(f::AbstractArray{<:Real,3}, p)
    B = [zeros(p + 1, p + 1, p + 1) for _ in 1:4]
    m = cld(3p + 2, 2); E = eigen(SymTridiagonal(zeros(m), [k / sqrt(4k^2 - 1) for k in 1:m-1]))
    x = (E.values .+ 1) ./ 2; g = E.vectors[1, :] .^ 2
    for verts in flexOPT.kuhnSimplices(3)
        v = [SVector{3,Float64}(Float64.(a)) for a in verts]; h = [Float64(f[CartesianIndex(a .+ 1)]) for a in verts]
        ins = findall(<=(0.0), h); out = findall(>(0.0), h)
        (isempty(ins) || isempty(out)) && continue
        cr(i, j) = v[i] + (h[i] / (h[i] - h[j])) * (v[j] - v[i])
        tris = length(ins) == 1 ? [(cr(ins[1], out[1]), cr(ins[1], out[2]), cr(ins[1], out[3]))] :
            length(out) == 1 ? [(cr(ins[1], out[1]), cr(ins[2], out[1]), cr(ins[3], out[1]))] :
            (a = cr(ins[1], out[1]); b = cr(ins[1], out[2]); c = cr(ins[2], out[2]); d = cr(ins[2], out[1]); [(a, b, c), (a, c, d)])
        n = normalize(permutedims(hcat(v[2] - v[1], v[3] - v[1], v[4] - v[1])) \ [h[2] - h[1], h[3] - h[1], h[4] - h[1]])
        for (P, Q, R) in tris
            twice = norm(cross(Q - P, R - P)); twice < 2e-15 && continue
            area = triangleMoments(P, Q, R, twice, x, g, p)
            B[1] .+= area; for d in 1:3; B[1+d] .+= n[d] .* area; end
        end
    end
    return B
end

function continuationMatrix(ghosts, owner, ownNodes, rank, wanted, nR)
    NP = length(owner); Nown = length(ownNodes); LI = LinearIndices(owner); I_, J_, V_ = Int[], Int[], Float64[]
    add!(i, j, v) = (push!(I_, i); push!(J_, j); push!(V_, v))
    for s in 1:nR, p in 1:NP, f in 1:3
        wanted[s][p] && owner[p] == s && add!((s - 1) * 3NP + (f - 1) * NP + p, rank[p] + (f - 1) * Nown, 1.0)
    end
    for (s, J, _, c) in ghosts, f in 1:3
        row = (s - 1) * 3NP + (f - 1) * NP + LI[J]; np = length(c.pts)
        for h in 1:3, j in 1:np; c.E[f, j+(h-1)*np] == 0 || add!(row, rank[LI[c.pts[j]]] + (h - 1) * Nown, c.E[f, j+(h-1)*np]); end
        c.own && add!(row, rank[LI[J]] + (f - 1) * Nown, 1.0)
    end
    return sparse(I_, J_, V_, 3NP * nR, 3Nown)
end

"The same matrix without the reserve that a sparse product keeps (it can be ten times the content)."
trim(A) = (n = nnz(A); SparseMatrixCSC(size(A)..., copy(A.colptr), A.rowval[1:n], A.nzval[1:n]))
"Xᵀ K X on the unknowns `free` (rows and columns), and the coupling with the imposed ones."
function onFree(sys, K, X, free, fixed)
    R = trim(sparse(transpose(sys.X[:, free])) * K)
    return trim(R * X[:, free]), trim(R * X[:, fixed])
end

support(k::Kernels) = (CartesianIndex(a, b, c) for a in k.cells[1], b in k.cells[2], c in k.cells[3])
const WHOLE = Dict{NTuple{2,Int},Array{Float64,3}}()     # moments of an uncut cell, one object per dimension and degree
whole(k) = get!(() -> wholeCell(k.dim, k.np), WHOLE, (k.dim, k.np))
function isCutNode(sys, s, G)
    full = WHOLE[(sys.kernels.dim, sys.kernels.np)]
    return any(o -> sys.part(s, G + o) !== full, support(sys.kernels))
end
volumeAt(sys, s, G) = get(() -> isCutNode(sys, s, G) ? volumeKernels(sys.kernels, o -> sys.part(s, G + o)) : sys.kernels.full, sys.store, (s, G))
boundaryAt(sys, G, i) = get(() -> boundaryKernels(sys.kernels, c -> (o -> haskey(sys.crossed[i], G + o) ? sys.crossed[i][G+o][c] : nothing)), sys.store, (G, i))
function fillStore!(sys)
    todo = unique(vcat(Any[(s, G) for (s, G, _) in sys.rows if isCutNode(sys, s, G)], Any[(G, j) for (_, G, i) in sys.rows for j in i]))
    found = Vector{Any}(undef, length(todo))
    Threads.@threads :dynamic for a in eachindex(todo)
        x, y = todo[a]; found[a] = x isa Int ? volumeAt(sys, x, y) : boundaryAt(sys, x, y)
    end
    for (t, v) in zip(todo, found); sys.store[t] = v; end
end

"Visit the rows: `body(state, s, G, volume kernels, [(surface, boundary kernels), ...])`, node by node, one `state` per thread."
function eachRow(body, sys, states)
    groups = Dict{CartesianIndex{3},Vector{Int}}()
    for (a, (_, G, _)) in enumerate(sys.rows); push!(get!(groups, G, Int[]), a); end
    list = sort!(collect(values(groups)); by=first); next = Threads.Atomic{Int}(1)
    Threads.@threads :static for t in eachindex(states)
        while (q = Threads.atomic_add!(next, 1)) <= length(list)
            G = sys.rows[list[q][1]][2]; bnd = Dict(i => boundaryAt(sys, G, i) for i in unique(reduce(vcat, [sys.rows[a][3] for a in list[q]])))
            for a in list[q]; s, _, on = sys.rows[a]; body(states[t], s, G, volumeAt(sys, s, G), [(i, bnd[i]) for i in on]); end
        end
    end
    return states
end

function putRow!(st, c::Array{Float64,3}, s, r, G, off, LI, NP)
    ns = length(off); row0 = (s - 1) * 3NP + LI[G]
    for m in 1:ns
        checkbounds(Bool, LI, G + off[m]) || continue
        col0 = (r - 1) * 3NP + LI[G+off[m]]
        for t in 1:3, f in 1:3, e in 1:3
            v = c[m+(t-1)*ns, f, e]; v == 0 && continue
            push!(st[t][1], row0 + (e - 1) * NP); push!(st[t][2], col0 + (f - 1) * NP); push!(st[t][3], v)
        end
    end
end
"Penalty and symmetric term on [u] = u(below) - u(above); `side` = its sign for the columns of c."
function jumpRow!(c, V, S, own, sg, side, penalty, θ)
    for e in 1:3
        view(c, :, e, e) .+= (sg * side * penalty) .* V
        for f in 1:3, d in 1:3, n in 1:3
            view(c, :, f, e) .-= (side * θ / 2 * own[V6[f, n], V6[e, d]]) .* S[d, n]
        end
    end
end

"""
Add to `c` the terms of surface i in the row of region s for the field of region r; `C`: tensors of the regions; `inertia`: with
the terms that belong to the first set of tensors only (jump, fluid-solid coupling).
"""
function surfaceRow!(c, sys, s, G, i, bnd, C, r; inertia=true)
    k = sys.kernels; sh = size(sys.owner); o = sys.opt; sg = s == i ? 1.0 : -1.0      # i: region below the surface (minus side)
    kind = kindOf(sys.regions, i); fluid = sys.regions[s].fluid; penalty = o.γ * sys.modulus[1+fluid]
    if kind === :welded
        contract!(c, bnd.F, C[r], G, k.off, sh, -sg / 2)
        inertia && jumpRow!(c, bnd.V, bnd.S, C[s][G], sg, r == i ? 1.0 : -1.0, penalty, o.θ)
    elseif kind === :pressure                                  # φ = 0: the whole flux, and the jump is φ itself
        contract!(c, bnd.F, C[s], G, k.off, sh, -1.0)
        inertia && jumpRow!(c, bnd.V, bnd.S, C[s][G], 1.0, 1.0, penalty, 2o.θ)
    elseif kind === :wet && inertia && r != s                  # solid: ∮ W p n, p = -∂t²φ; fluid: -∮ W u·n
        for d in 1:3; fluid ? (view(c, :, d, 1) .-= sg .* bnd.N[d]) : (view(c, :, 1, d) .-= sg .* bnd.N2[d]); end
    end
    return c
end
"The regions whose fields surface i brings into the row of region s, s itself left out."
across(sys, s, i) = kindOf(sys.regions, i) === :pressure ? () : (s == i ? i - 1 : i,)

"""
Rows of all the regions on the extended fields, for each set of tensors `sets[b][s]` (C, then the D^l): (level n-1, n,
n+1). The first set also gets the inertia and the terms of the jump. And the force on the same fields: columns =
force at every node, component outer, three levels one after the other.
"""
function assembleRows(sys, sets, ρ)
    k = sys.kernels; off = k.off; ns = length(off); sh = size(sys.owner); NP = nNodes(sys); LI = LinearIndices(sh)
    triplets() = (Int[], Int[], Float64[]); nb = length(sets); n = nExt(sys)
    states = eachRow(sys, [[triplets() for _ in 1:3, _ in 1:nb+1] for _ in 1:Threads.nthreads()]) do st, s, G, vol, bnds
        c = zeros(3ns, 3, 3)
        for (b, C) in enumerate(sets)
            fill!(c, 0.0); contract!(c, vol.G, C[s], G, off, sh, 1.0)
            b == 1 && (m = massRow(vol.M, ρ[s], G, off, sh); for e in 1:3; view(c, :, e, e) .+= m; end)
            for (i, bnd) in bnds; surfaceRow!(c, sys, s, G, i, bnd, C, s; inertia=b == 1); end
            putRow!(view(st, :, b), c, s, s, G, off, LI, NP)
            for (i, bnd) in bnds, r in across(sys, s, i)
                fill!(c, 0.0); surfaceRow!(c, sys, s, G, i, bnd, C, r; inertia=b == 1)
                putRow!(view(st, :, b), c, s, r, G, off, LI, NP)
            end
        end
        I_, J_, V_ = st[1, nb+1]; f = vol.f
        for t in 1:3, m in 1:ns, e in 1:3
            v = f[m+(t-1)*ns]; (v == 0 || !checkbounds(Bool, LI, G + off[m])) && continue
            push!(I_, (s - 1) * 3NP + (e - 1) * NP + LI[G]); push!(J_, (t - 1) * 3NP + (e - 1) * NP + LI[G+off[m]]); push!(V_, v)
        end
    end
    function collect_(t, b, columns)
        x = ntuple(q -> reduce(vcat, [st[t, b][q] for st in states]), 3)
        for st in states, v in st[t, b]; empty!(v); sizehint!(v, 0); end
        return sparse(x..., n, columns)
    end
    blocks = Any[ntuple(t -> collect_(t, b, n), 3) for b in 1:nb]
    return blocks, collect_(1, nb + 1, 9NP)
end

# ------------------------------------------------------------------ one frequency

memoryFactors(sys, λ) = [sys.β[l] * (λ + 1) / (λ - sys.α[l]) for l in eachindex(sys.β)]

memoryLoop(c, g, β) = I - c.Q * sum((g[l] - β[l]) * c.M[l] for l in eachindex(g))
"Value of the continuation at e^{iωt}: u(J) = E_ω u."
harmonicE(c, g, β) = (transpose(transpose(memoryLoop(c, g, β)) \ transpose(complex(c.e)))) * c.P
"Coefficients of the continuation at e^{iωt}: p = Pω u (memory included)."
harmonicP(c, g, β) = memoryLoop(c, g, β) \ complex(c.P)

"""
    harmonicOperator(sys, λ, free=all) -> (S, S_fixed, X, K)

Operator of the steady state e^{iωt}, λ = e^{iωΔt}: S = Xᵀ K X_ω on the unknowns `free`, S_fixed its columns for the
other (imposed) ones. It is the exact
frequency response of `regionalMarch`; it also serves an inversion in the frequency domain.
"""
function harmonicOperator(sys, λ, free=activeUnknowns(sys))
    g = memoryFactors(sys, λ); NP = nNodes(sys); Nown = length(sys.ownNodes); LI = LinearIndices(sys.owner)
    rank = zeros(Int, NP); rank[sys.ownNodes] .= 1:Nown
    X = complex(sys.X)
    if !isempty(g) && !isempty(sys.ghosts)
        I_, J_, V_ = Int[], Int[], ComplexF64[]
        Es = Vector{Matrix{ComplexF64}}(undef, length(sys.ghosts))
        Threads.@threads :dynamic for i in eachindex(Es); c = sys.ghosts[i][4]; Es[i] = harmonicE(c, g, sys.β) - c.E; end
        for (i, (s, J, _, c)) in enumerate(sys.ghosts)
            E = Es[i]
            for f in 1:3, h in 1:3, (j, K) in enumerate(c.pts)
                push!(I_, (s - 1) * 3NP + (f - 1) * NP + LI[J]); push!(J_, rank[LI[K]] + (h - 1) * Nown); push!(V_, E[f, j+(h-1)*length(c.pts)])
            end
        end
        X = X + sparse(I_, J_, V_, size(X)...)
    end
    level(b) = b[1] / λ + b[2] + λ * b[3]
    K = level(sys.blocks[1])
    for l in eachindex(g); K = K - g[l] * level(sys.blocks[l+1]); end
    return onFree(sys, K, X, free, setdiff(1:size(X, 2), free))..., X, K
end

# ------------------------------------------------------------------ march

"""
    regionalMarch(sys, steps; solve, start, fixed, fixedValues, source, each)

Implicit three-level march. `solve(S_ff)` returns b -> x. `start` = (U⁻, U⁰, w⁻, w⁰, p⁰, p̃⁰): extended fields, their
low-passed versions and the coefficients of the continued nodes; zero by default. `fixed`: own unknowns imposed by
`fixedValues(n)`; `source(n)`: force vector (three levels). `each(n, U)` receives the extended field.
"""
function regionalMarch(sys, steps; solve, start=nothing, fixed=Int[], fixedValues=nothing, source=nothing, each=nothing)
    L = length(sys.β); n = nExt(sys); nOwn = size(sys.X, 2); α, β, K = sys.α, sys.β, sys.blocks
    gh = sys.ghosts; NP = nNodes(sys); Nown = length(sys.ownNodes); LI = LinearIndices(sys.owner)
    rank = zeros(Int, NP); rank[sys.ownNodes] .= 1:Nown
    columns = L == 0 ? Vector{Int}[] : [[rank[LI[J]] + (f - 1) * Nown for f in 1:3 for J in c.pts] for (_, _, _, c) in gh]
    small() = [zeros(size(c.Q, 1)) for (_, _, _, c) in gh]
    start === nothing && (start = (zeros(n), zeros(n), [zeros(n) for _ in 1:L], [zeros(n) for _ in 1:L], small(), [small() for _ in 1:L]))
    uo, un, wo, wn, p, q = deepcopy(start)
    A = K[1][3]; for l in 1:L; A = A - β[l] * K[l+1][3]; end
    free = setdiff(activeUnknowns(sys), fixed); S, Sfx = onFree(sys, A, sys.X, free, fixed); solver = solve(S); S = nothing
    Xt = sparse(transpose(sys.X[:, free])); τ = [zeros(size(c.Q, 2)) for (_, _, _, c) in gh]
    for step in 1:steps
        ug = zeros(n)
        L > 0 && Threads.@threads for i in eachindex(gh)
            s, J, _, c = gh[i]
            τ[i] = sum(c.M[l] * (α[l] .* q[l][i] .+ β[l] .* p[i]) for l in 1:L)
            v = c.e * (c.Q * τ[i]); for f in 1:3; ug[(s-1)*3NP+(f-1)*NP+LI[J]] = v[f]; end
        end
        ws = [α[l] .* wn[l] .+ β[l] .* un for l in 1:L]
        r = -(K[1][1] * uo) .- K[1][2] * un .- K[1][3] * ug
        for l in 1:L; r .+= K[l+1][1] * wo[l] .+ K[l+1][2] * wn[l] .+ K[l+1][3] * (ws[l] .+ β[l] .* ug); end
        b = Xt * r
        source === nothing || (b .+= Xt * (sys.force * source(step)))
        x = zeros(nOwn)
        isempty(fixed) || (x[fixed] .= fixedValues(step); b .-= Sfx * x[fixed])
        x[free] .= solver(b)
        up = sys.X * x .+ ug
        for l in 1:L; wo[l] = wn[l]; wn[l] = ws[l] .+ β[l] .* up; end
        L > 0 && Threads.@threads for i in eachindex(gh)
            c = gh[i][4]; pp = c.P * x[columns[i]] .+ c.Q * τ[i]
            for l in 1:L; q[l][i] = α[l] .* q[l][i] .+ β[l] .* (pp .+ p[i]); end
            p[i] = pp
        end
        uo, un = un, up
        each === nothing || each(step, un)
    end
    return un
end

# ------------------------------------------------------------------ derivatives with respect to the materials

"""
    materialProduct(sys, a, levels) -> (C, D, ρ), one array over the grid per region

Derivatives of aᵀ (rows applied to the three `levels` of the extended field) with respect to every c_IJ and ρ of
every node; `D` is the same without the terms of the jump (for the memory). Contract with dC as Σ_IJ g[I,J] dC[I,J].
"""
function materialProduct(sys, a, levels)
    k = sys.kernels; off = k.off; ns = length(off); sh = size(sys.owner); NP = nNodes(sys); LI = LinearIndices(sh); nR = length(sys.regions)
    T = promote_type(eltype(a), eltype(levels[1])); Tm = MMatrix{6,6,T,36}
    new() = (C=[zeros(T, 6, 6, sh...) for _ in 1:nR], J=[zeros(T, 6, 6, sh...) for _ in 1:nR], ρ=[zeros(T, sh) for _ in 1:nR])
    states = eachRow(sys, [new() for _ in 1:Threads.nthreads()]) do st, s, G, vol, bnds
        ax = [a[(s-1)*3NP+(e-1)*NP+LI[G]] for e in 1:3]; all(iszero, ax) && return
        local_(r) = [checkbounds(Bool, LI, G + off[m]) ? levels[t][(r-1)*3NP+(f-1)*NP+LI[G+off[m]]] : zero(T) for m in 1:ns, t in 1:3, f in 1:3]
        node = [CartesianIndex(clamp.(Tuple(G + o), 1, sh)) for o in off]
        function add!(r, kernels, u, scale)
            for j in 1:3, l in 1:3
                y = kernels[j, l] * reshape(u, 3ns, 3)
                for f in 1:3, e in 1:3, m in 1:ns; st.C[r][V6[e, j], V6[f, l], node[m]] += scale * ax[e] * y[m, f]; end
            end
        end
        u = local_(s); add!(s, vol.G, u, 1.0)
        y = vol.M * reshape(u, 3ns, 3); for m in 1:ns; st.ρ[s][node[m]] += sum(ax[f] * y[m, f] for f in 1:3); end
        for (i, bnd) in bnds
            kind = kindOf(sys.regions, i); kind === :wet && continue
            sg = s == i ? 1.0 : -1.0; part = kind === :welded ? 0.5 : 1.0; below = local_(i); add!(i, bnd.F, below, -sg * part); jump = below
            kind === :welded && (above = local_(i - 1); add!(i - 1, bnd.F, above, -sg * part); jump = below .- above)
            J = reshape(jump, 3ns, 3)
            for d in 1:3, n in 1:3
                z = transpose(J) * bnd.S[d, n]
                for f in 1:3, e in 1:3; st.J[s][V6[f, n], V6[e, d], G] -= sys.opt.θ * part * ax[e] * z[f]; end
            end
        end
    end
    total(x) = [sum(getproperty(st, x)[r] for st in states) for r in 1:nR]
    D = total(:C)
    return (C=D .+ total(:J), D=D, ρ=total(:ρ))
end

"""
    harmonicGradient(sys, λ, a, u) -> object

Derivative of aᵀ S(λ) u with respect to the materials (`a`, `u`: own unknowns). `nodal`: with respect to c_IJ,
D^l_IJ and ρ of every node for the volume and interface rows. The continuation across the surfaces depends on the
materials too: `directional(g, dregions)` adds that part and returns the derivative along a change of materials.
For a misfit J(u) with S u = b:  Sᵀ a = ∂J/∂u,  dJ = -Re(directional).
"""
function harmonicGradient(sys, λ, a, u)
    _, _, X, K = harmonicOperator(sys, λ, Int[]); g = memoryFactors(sys, λ)
    ax, ux = sys.X * a, X * u
    m = materialProduct(sys, ax, (ux ./ λ, ux, ux .* λ))
    return (; sys, g, C=m.C, D=[[-g[l] .* d for d in m.D] for l in eachindex(g)], ρ=m.ρ, a, u, r=K * ux, v=transpose(K) * ax)
end

function directional(h, dregions; ε=1e-5)
    sys = h.sys; out = zero(ComplexF64); CI = CartesianIndices(sys.owner); LI = LinearIndices(CI); NP = length(CI); Nown = length(sys.ownNodes)
    dot6(G, d) = sum(sum(G[a, b, I] * d[I][a, b] for a in 1:6, b in 1:6) for I in CI if !iszero(d[I]); init=zero(ComplexF64))
    for (s, d) in enumerate(dregions)
        out += dot6(h.C[s], d.C) + sum(h.ρ[s] .* d.ρ)
        for l in eachindex(h.g); out += dot6(h.D[l][s], d.D[l]); end
    end
    moved(t) = [Region(r.C .+ t .* d.C, [r.D[l] .+ t .* d.D[l] for l in eachindex(r.D)], r.ρ .+ t .* d.ρ, r.fluid) for (r, d) in zip(sys.regions, dregions)]
    up, down = moved(ε), moved(-ε)
    rank = zeros(Int, NP); rank[sys.ownNodes] .= 1:Nown
    parts = zeros(ComplexF64, length(sys.ghosts)); φ = nothing
    Threads.@threads :dynamic for q in eachindex(sys.ghosts)
        s, J, i, c = sys.ghosts[q]
        touched = i == 1 ? (1,) : (i, i - 1)
        window = CartesianIndices(ntuple(d -> max(1, J[d] - 6):min(size(sys.owner, d), J[d] + 6), 3))
        any(r -> any(I -> !iszero(dregions[r].C[I]) || dregions[r].ρ[I] != 0 || any(D -> !iszero(D[I]), dregions[r].D), window), touched) || continue
        new(R) = continuedNode(s, J, R, sys.surfaces, nothing, sys.owner, sys.β, sys.opt)[4]
        cp, cm = new(up), new(down)
        cols = [rank[LI[K]] + (f - 1) * Nown for f in 1:3 for K in c.pts]; rows = [(s - 1) * 3NP + (f - 1) * NP + LI[J] for f in 1:3]
        dE = (cp.E - cm.E) ./ 2ε
        dW = isempty(h.g) ? dE : (harmonicE(cp, h.g, sys.β) - harmonicE(cm, h.g, sys.β)) ./ 2ε
        parts[q] = sum((dE * h.a[cols]) .* h.r[rows]) + sum(h.v[rows] .* (dW * h.u[cols]))
    end
    return out + sum(parts)
end

"Change of materials d(A, C, F, L, N, ρ) (and of the yields) of a region of fixed axis, for `directional`."
materialChange(shape, axis; A=0.0, C=0.0, F=0.0, L=0.0, N=0.0, ρ=0.0, yields=[]) = tiRegion(shape, axis; A, C, F, L, N, ρ, yields)

end
