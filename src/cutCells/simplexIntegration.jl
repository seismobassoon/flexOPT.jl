# src/cutCells/simplexIntegration.jl
#
# Exact integration of polynomials on N-simplices (N = 1, 2, 3) with the
# Grundmann & Möller (1978) rules. A rule with parameter s integrates every
# polynomial of total degree <= 2s+1 exactly (some weights are negative, which
# is harmless for the low degrees used here).
#
# Checked against ∫_triangle x^a z^b = a! b! / (a+b+2)! and the tetrahedron
# analogue (dev/cutCells/run.jl, step `geometry`).

const _GM_RULE_CACHE = Dict{Tuple{Int,Int},Tuple{Vector{Vector{Float64}},Vector{Float64}}}()
# 18 Dec 2026: the rules are requested from threads (CutCellGeometry): guard the cache
const _GM_RULE_LOCK = ReentrantLock()
# barycentric points as a matrix (npts × (n+1)) for the vectorised moments below
const _GM_MATRIX_CACHE = Dict{Tuple{Int,Int},Tuple{Matrix{Float64},Vector{Float64}}}()
function _gmRuleMatrix(n::Int, s::Int)
    lock(_GM_RULE_LOCK) do
        get!(_GM_MATRIX_CACHE, (n, s)) do
            pts, w = _grundmannMollerRuleUnlocked(n, s)
            (permutedims(reduce(hcat, pts)), copy(w))
        end
    end
end

"All `parts`-tuples of non-negative integers summing to `total`."
function _compositions(total::Int, parts::Int)
    parts == 1 && return [[total]]
    out = Vector{Vector{Int}}()
    for k in 0:total
        for rest in _compositions(total - k, parts - 1)
            push!(out, vcat(k, rest))
        end
    end
    return out
end

"""
    grundmannMollerRule(n, s) -> (barycentric points, weights)

Rule of degree 2s+1 on the n-simplex. The weights are normalised so that
`n! * |T| * Σ w f(Σ λ_j v_j)` is the integral over a simplex `T` of volume `|T|`.
"""
grundmannMollerRule(n::Int, s::Int) = lock(() -> _grundmannMollerRuleUnlocked(n, s), _GM_RULE_LOCK)

function _grundmannMollerRuleUnlocked(n::Int, s::Int)
    get!(_GM_RULE_CACHE, (n, s)) do
        d = 2s + 1
        points = Vector{Vector{Float64}}()
        weights = Float64[]
        for i in 0:s
            w = (-1)^i * 2.0^(-2s) * Float64(d + n - 2i)^d /
                (factorial(big(i)) * factorial(big(d + n - i)))
            for β in _compositions(s - i, n + 1)
                push!(points, [(2β[j] + 1) / (d + n - 2i) for j in 1:n+1])
                push!(weights, Float64(w))
            end
        end
        (points, weights)
    end
end

"Volume (length, area) of the simplex with vertices `V[1..N+1]`."
function simplexVolume(V::AbstractVector{SVector{N,Float64}}) where {N}
    M = [V[j+1][i] - V[1][i] for i in 1:N, j in 1:N]
    return abs(det(M)) / factorial(N)
end

"Rule parameter s exact for tensor degree `p` per axis in N dimensions."
gmParameterForTensorDegree(N::Int, p::Int) = max(0, cld(N * p - 1, 2))

"""
    addSimplexMonomialMoments!(m, V, p; sign=1.0)

`m[a_1+1, ..., a_N+1] += sign * ∫_S y_1^a_1 ... y_N^a_N dy` for every
`0 <= a_i <= p`, over the simplex `S` with vertices `V`.
"""
function addSimplexMonomialMoments!(m::AbstractArray{Float64,N},
                                    V::AbstractVector{SVector{N,Float64}},
                                    p::Int; sign::Float64=1.0) where {N}
    vol = simplexVolume(V)
    vol == 0.0 && return m
    # 18 Dec 2026: same rule and same sums as before, written as one matrix product
    # m[a₁, (a₂…a_N)] += Σ_q (scale w_q x₁^a₁) (x₂^a₂ ⋯ x_N^a_N)   (was: a loop over the monomials
    # for every point; identical to round-off, ~10× faster for the OPT5 degrees)
    Λ, weights = _gmRuleMatrix(N, gmParameterForTensorDegree(N, p))
    scale = sign * factorial(N) * vol
    Vm = [V[j][d] for j in 1:N+1, d in 1:N]
    X = Λ * Vm                                        # npts × N quadrature points
    npts = size(X, 1)
    pw(d) = (P = Matrix{Float64}(undef, npts, p + 1); P[:, 1] .= 1.0;
             for k in 1:p; P[:, k+1] .= P[:, k] .* view(X, :, d); end; P)
    B = pw(1) .* (scale .* weights)
    K = ones(npts, 1)
    for d in 2:N
        Pd = pw(d)
        K = reduce(hcat, [K .* view(Pd, :, k) for k in 1:p+1])   # column (a₂ … a_d), a₂ fastest
    end
    m .+= reshape(transpose(B) * K, size(m))
    return m
end
