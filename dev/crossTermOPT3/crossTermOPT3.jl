# dev/crossTermOPT3/crossTermOPT3.jl   (Claude-authored, Jan 2027; does not modify src/)
#
# Fourth-order cross terms for the isotropic elastic OPT3 operator, 2-D P-SV and 3-D. Derivation: README.md.
#
#   C = CrossTermOPT3.correction((ρ, λ, μ), h)             ρ, λ, μ at the nodes, h = (Δx, Δz) or (Δx, Δy, Δz)
#   M .+= C.M;  K .+= C.K                                  per unit volume: (-ω² M + K) ũ = Γ f'
#   f' = CrossTermOPT3.source(C, f);  u = CrossTermOPT3.field(C, ũ)
#
# The last line is part of the scheme: K and M alone give the right velocities, but an error of order h² stays in the amplitudes.
# Unknowns: component first, then x, (y), z. K and M are symmetric for any medium.
module CrossTermOPT3

using LinearAlgebra, SparseArrays

"""
    alpha(λ, μ, hi, hl)

Coefficient of S_il = alpha k_i k_l (i ≠ l). For equal spacings it is -(λ+μ) h² / (12 (λ+3μ)).
With a = λ+2μ, b = λ+μ, c = μ, it solves  c α_il + a α_li = -b h_i²/12,  a α_il + c α_li = -b h_l²/12.
"""
alpha(λ, μ, hi, hl) = (-(λ + μ) * (hi^2 + hl^2) / (λ + 3μ) + (hi^2 - hl^2)) / 24

# one cell: the 2^D corners, first axis fastest; derivative along the axes `along`, mean along the others
function cellDifference(h::NTuple{D}, along) where {D}
    v = [1.0]
    for i in 1:D
        v = kron(i in along ? [-1.0, 1.0] ./ h[i] : [0.5, 0.5], v)
    end
    return v
end

"""
    correction((ρ, λ, μ), h; periodic=false, active=cell -> true, minimumRatio=1e-6)

Sparse matrices of the correction, cell by cell (means of the corners for ρ and α, smallest values for the moduli):
`K` (stiffness), `M` (mass) and `S` (source: f + S f; field: u + Sᵀ u).

`periodic`: one Bool, or one per axis. `active(cell)`: false leaves a cell (CartesianIndex of its first node) to the plain
OPT3 operator, for instance a cell cut by a boundary. A cell with a fluid corner (μ ≤ minimumRatio λ) is always left out.
"""
function correction((ρ, λ, μ), h::NTuple{D,Real}; periodic=false, active=cell -> true, minimumRatio=1e-6) where {D}
    D in (2, 3) || throw(ArgumentError("2 or 3 space dimensions, not $D"))
    n = size(ρ)
    length(n) == D && size(λ) == n && size(μ) == n || throw(DimensionMismatch("ρ, λ, μ must be $D-D arrays of the same size"))
    per = periodic isa Bool ? ntuple(_ -> periodic, D) : Tuple(periodic)
    all(i -> n[i] >= (per[i] ? 3 : 2), 1:D) || throw(ArgumentError("grid too small: $n"))
    first1 = [cellDifference(h, (i,)) for i in 1:D]
    second = Dict((i, l) => cellDifference(h, (i, l)) for i in 1:D for l in 1:D if i != l)
    nodes = LinearIndices(n)
    corners = vec(collect(CartesianIndices(ntuple(_ -> 0:1, D))))
    nc = length(corners)
    # the matrices of a cell are linear in these products of differences
    mass = Dict((i, l) => first1[i] * first1[l]' for i in 1:D for l in 1:D if i != l)
    stiff = Dict((i, l, o) => second[(i, o)] * second[(l, o)]' for i in 1:D for l in 1:D for o in 1:D if o != i && o != l)
    I, J = Int[], Int[]; VK, VM, VS = Float64[], Float64[], Float64[]
    Ke, Me, Se = (zeros(nc, nc) for _ in 1:3)
    for cell in CartesianIndices(ntuple(i -> 1:(per[i] ? n[i] : n[i] - 1), D))
        active(cell) || continue
        id = [nodes[CartesianIndex(ntuple(i -> mod1(cell[i] + c[i], n[i]), D))] for c in corners]
        any(q -> μ[q] <= minimumRatio * λ[q], id) && continue
        r, l0, m0 = (sum(view(v, id)) / nc for v in (ρ, λ, μ))
        b = l0 + m0
        # smallest moduli in K: with the mean ones the stiffness becomes negative (growth) next to a strong contrast
        bK, mK = minimum(q -> λ[q] + μ[q], id), minimum(q -> μ[q], id)
        α = [i == l ? 0.0 : alpha(l0, m0, h[i], h[l]) for i in 1:D, l in 1:D]
        for i in 1:D, l in 1:D
            fill!(Ke, 0); fill!(Me, 0); fill!(Se, 0)
            if i == l                                         # 2 α_io b k_i² k_o²
                for o in 1:D
                    o == i || (Ke .+= 2α[i, o] * bK .* stiff[(i, i, o)])
                end
            else
                Me .= r * (α[i, l] + α[l, i]) .* mass[(i, l)]
                Se .= α[i, l] .* mass[(i, l)]
                for o in 1:D                                  # k_i k_l k_o², 3-D only
                    o == i || o == l || (Ke .+= (bK * (α[i, o] + α[l, o]) + mK * (α[i, l] + α[l, i])) .* stiff[(i, l, o)])
                end
            end
            for q in 1:nc, p in 1:nc
                push!(I, D * (id[p] - 1) + i); push!(J, D * (id[q] - 1) + l)
                push!(VK, Ke[p, q]); push!(VM, Me[p, q]); push!(VS, Se[p, q])
            end
        end
    end
    N = D * prod(n)
    return (K=dropzeros!(sparse(I, J, VK, N, N)), M=dropzeros!(sparse(I, J, VM, N, N)), S=dropzeros!(sparse(I, J, VS, N, N)))
end

"Force density to give to the corrected operator."
source(C, f) = f .+ C.S * f

"Displacement from the unknown of the corrected operator."
field(C, ũ) = ũ .+ C.S' * ũ

end # module
