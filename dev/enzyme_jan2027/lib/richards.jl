# Richards equation (unsaturated water flow) with the OPT3 tables of stencil.jl, implicit Euler, mass-conservative form:
#   ∂θ(h)/∂t = ∇·(K(h) ∇(h + z)) ,   h pressure head [m], z upwards, K = Ks Kr(h).
# Flat walls: no flow by mirror symmetry; rain q on the top wall = surface load 2q/Δz; Dirichlet head at the bottom.
using LinearAlgebra, SparseArrays, StaticArrays

abstract type Soil end
struct VanGenuchten <: Soil; θr::Float64; θs::Float64; α::Float64; n::Float64; end
struct Gardner <: Soil; θr::Float64; θs::Float64; α::Float64; end
@inline function saturation(s::VanGenuchten, h)
    h >= 0 && return one(h)
    return (1 + (-s.α * h)^s.n)^(-(1 - 1 / s.n))
end
@inline saturation(s::Gardner, h) = h >= 0 ? one(h) : exp(s.α * h)
@inline θ(s, h) = s.θr + (s.θs - s.θr) * saturation(s, h)
@inline function Kr(s::VanGenuchten, h)
    h >= 0 && return one(h)
    S = saturation(s, h)                                  # Mualem: √S (1 - (1 - S^(1/m))^m)², here without the 0·∞ of its derivative at h = 0
    return sqrt(S) * (1 - (-s.α * h)^(s.n - 1) * S)^2
end
@inline Kr(s::Gardner, h) = saturation(s, h)

struct Problem{D,S<:Soil,NS,NT}
    soil::S
    shape::NTuple{D,Int}; Δ::Float64
    nbr::Matrix{Int32}                 # nbr[s, i] : grid node of stencil slot s (mirrored at the walls)
    m::SVector{NT,Int32}; j::SVector{NT,Int32}; w::SVector{NT,Float64}; Γ::SVector{NS,Float64}   # w already / Δ²
    z::Vector{Float64}                 # height of the node; mirrored slots use the mirrored head
    load::Vector{Float64}              # surface load of the rain
    fixed::Vector{Bool}; hfixed::Vector{Float64}
end

function Problem(tab::PoissonTables{D}, soil, shape::NTuple{D,Int}, Δ; rain, hbottom, mirror=true) where D
    N = prod(shape); LI = LinearIndices(shape); ns = length(tab.offsets); nt = length(tab.w)
    reflect(i, n) = i < 1 ? 2 - i : i > n ? 2n - i : i
    nbr = Matrix{Int32}(undef, ns, N); z = zeros(N); load = zeros(N); fixed = falses(N); hf = zeros(N)
    Γx = Dict{Any,Float64}()           # Γ summed over the vertical: weights of the rain along the surface
    for (s, o) in pairs(tab.offsets); Γx[o[1:D-1]] = get(Γx, o[1:D-1], 0.0) + tab.Γ[s]; end
    for I in CartesianIndices(shape)
        i = LI[I]; z[i] = (I[D] - 1) * Δ
        for (s, o) in pairs(tab.offsets); nbr[s, i] = LI[ntuple(d -> reflect(I[d] + o[d], shape[d]), D)...]; end
        if I[D] == shape[D]
            load[i] = 2 / Δ * sum(g * rain(ntuple(d -> (reflect(I[d] + o[d], shape[d]) - 1) * Δ, D - 1)) for (o, g) in Γx)
        elseif I[D] == 1
            fixed[i] = true; hf[i] = hbottom
        end
    end
    return Problem{D,typeof(soil),ns,nt}(soil, shape, Δ, nbr, SVector{nt,Int32}(tab.m), SVector{nt,Int32}(tab.j),
        SVector{nt,Float64}(tab.w ./ Δ^2), SVector{ns,Float64}(tab.Γ), z, load, collect(Bool, fixed), hf)
end

# ---- residual, two writings of the same numbers
"Residual of one row: scalar function of the heads at the stencil nodes (for a local derivative)."
@inline function rowResidual(h::SVector{NS}, θold, Ks, z, soil, m, j, w, Γ, load, dt) where NS
    K = Ks .* map(x -> Kr(soil, x), h)
    r = -load
    @inbounds for s in 1:NS; r += Γ[s] * (θ(soil, h[s]) - θold[s]) / dt; end
    @inbounds for t in eachindex(w); r += w[t] * K[m[t]] * (h[j[t]] + z[j[t]]); end
    return r
end

"Residual of the whole grid; K and th are work vectors (laws evaluated once per node)."
function residual!(R, h, hold, Ks, K, dth, p::Problem{D,S,NS,NT}, dt) where {D,S,NS,NT}
    @inbounds for i in eachindex(h)
        K[i] = Ks[i] * Kr(p.soil, h[i]); dth[i] = (θ(p.soil, h[i]) - θ(p.soil, hold[i])) / dt
    end
    @inbounds for i in eachindex(h)
        if p.fixed[i]; R[i] = h[i] - p.hfixed[i]; continue; end
        r = -p.load[i]
        for s in 1:NS; r += p.Γ[s] * dth[p.nbr[s, i]]; end
        for t in 1:NT
            c = p.nbr[p.j[t], i]
            r += p.w[t] * K[p.nbr[p.m[t], i]] * (h[c] + p.z[c])
        end
        R[i] = r
    end
    return nothing
end

"Sparse matrix with the pattern of the stencil, and the position of (row i, slot s) in its nonzeros."
function pattern(p::Problem)
    N = prod(p.shape); ns = size(p.nbr, 1)
    J = sparse(repeat(1:N, inner=ns), vec(Int.(p.nbr)), ones(N * ns), N, N); pos = similar(p.nbr)
    for i in 1:N, s in 1:ns
        c = p.nbr[s, i]; r = J.colptr[c]:(J.colptr[c + 1] - 1)
        pos[s, i] = first(r) + searchsortedfirst(view(J.rowval, r), i) - 1
    end
    return J, pos
end
