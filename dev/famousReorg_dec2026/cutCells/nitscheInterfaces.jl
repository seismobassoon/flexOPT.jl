# dev/famousReorg_dec2026/cutCells/nitscheInterfaces.jl -- MIRROR of the future src/cutCells/nitscheInterfaces.jl
# (28 Dec 2026, Claude-authored; N. Fuji's decision 4: Nitsche into src before famousProblems). Not in src until his OK.
# Included inside module flexOPT (test root: src/cutCells/cutCells.jl includes it after ghostBoundaries.jl).
#
# Nitsche-OPT interface terms from the boundary moments of the recipe (N. Fuji, 20 Dec 2026; the standard for every
# interface since 21 Dec 2026, solid–solid and fluid–solid, CMB and ICB included). Gathered from
# dev/cutCells/boundaryMoments/{boundaryMoments,bar1D,up1D}.jl and dev/spherical25D_dec2026/lib/spherical25DLayered.jl:
#
#   a cut row is Σ_cells Σ_a mS_cell[a] Π_d c_d,cell(a_d), c_d the 1-D pieces ∂^{l_d}W·Y·Y·K·K of the recipe and mS
#   the volume moments of the material part of the cell. The natural weak form drops, for every group ∫ ∂_d W · F_d,
#   the boundary term ∮ W F_d n_d: the same contraction with the pieces rebuilt with the test order LOWERED by one
#   along d and the BOUNDARY moments bS_cell,d[a] = ∫_{Γ∩cell} s^a n_d dΓ. The zero-order group as is gives ∮ W u
#   (penalty), with the test order RAISED along d gives ∮ ∂_d W n_d u (symmetric term).
#
# API (all names prefixed nitsche…, no change to existing functions):
#   nitscheBoundaryScheme(params, kind; axis)          kind = :flux | :value | :testgrad  → CutCellScheme
#   nitscheBoundaryRows(bscheme, bmom, nodes, models, prepared)                            → Dict rows
#   nitscheRowsToSparse(rows, n)                                                           → SparseMatrixCSC
#   nitschePointMoments1D(c0, sa, p; nsign)             1-D interface in cell c0 at s = sa → bmom closure
#   nitscheCellBoundaryMoments2D(φcorners, p)           (B0, B1, B2) on Γ_h of one cell
#   nitscheBoundaryMoments2D(geom, p)                   Dict cell => (B0, B1, B2)
#   nitscheWeldedBlocks(LA, LB, γ, b̄; symmetric)        rows of A and B on (u_A, u_B), solid–solid / any welded pair
#   nitscheFluidSolidBlocks(...)                        natural u–p coupling (no penalty), 1-D/2-D
# The 2.5-D circle traces with hoop terms (nitscheBlocks25D) and the layered assembly stay with the 2.5-D system
# (dev/spherical25D_dec2026) until that system itself moves to src.

using UnPack, StaticArrays, SparseArrays, LinearAlgebra

"""
    nitscheBoundaryScheme(params, kind; axis = 1) -> CutCellScheme

kind = :flux (groups with test order ≥ 1 along `axis`, order lowered by one), :value (the zero-order group as is),
:testgrad (the zero-order group with the test order raised by one along `axis`).
"""
function nitscheBoundaryScheme(params::Dict, kind::Symbol; axis::Int = 1)
    base = CutCellScheme(params)
    @unpack famousEquationType, Δ, orderBtime, orderBspace, pointsInSpace, pointsInTime,
        supplementaryOrder, fieldItpl, materItpl = params
    nuCentre = _opt_paramget(params, :nuCentre, nothing)
    exactTaylorTotalDegree = _opt_paramget(params, :exactTaylorTotalDegree, nothing)
    mode = Symbol(_opt_paramget(params, :taylorInverseMode,
        _opt_paramget(params, :taylor_inverse_mode, :hierarchical_constrained)))
    trial = (orderBtime=orderBtime, orderBspace=orderBspace, pointsInSpace=pointsInSpace, pointsInTime=pointsInTime,
        nuGeometryMode=:middle, nuCentre=nuCentre, exactTaylorTotalDegree=exactTaylorTotalDegree)
    TOμ = TaylorOptions(fieldItpl, supplementaryOrder); TOμᶜ = TaylorOptions(materItpl, supplementaryOrder)
    eqL, _ = famousEquations(famousEquationType)
    groups = weakTermGroups(naturalWeakForm(eqL))
    blocks = CutCellBlock[]
    for orders in sort!(collect(keys(groups)); by = identity)
        o = collect(orders)
        if kind === :flux
            o[axis] >= 1 || continue
            o[axis] -= 1
        else
            all(==(0), o) || continue
            kind === :testgrad && (o[axis] += 1)
        end
        eq = merge(eqL, (exprs = Tuple(groups[orders]),))
        b, _ = _cutCellBlock(eq, trial, TOμ, TOμᶜ, SVector(Δ), mode, o)
        push!(blocks, b)
    end
    isempty(blocks) && error("no group for kind $kind along axis $axis")
    maxDeg = maximum(size(p, 6) - 1 for b in blocks for p in b.spacePieces)
    return CutCellScheme(params, blocks, base.rhs, base.pointsShape, base.pointsIndices, base.ν,
        base.nSpace, max(maxDeg, base.maxDegree), base.timeMarching)
end

"rows (Dict row => [(col, v)]) of a boundary scheme at `nodes`, with the per-cell boundary moments `bmom(c)`"
nitscheBoundaryRows(bscheme, bmom, nodes, models, prepared) =
    _cutCellRowsWithMoments(bscheme, bmom, nodes, models, prepared).A

"Dict rows → sparse matrix (n × n)"
nitscheRowsToSparse(rows, n) = (I = Int[]; J = Int[]; V = Float64[];
    for (r, es) in rows, (c, v) in es; push!(I, r); push!(J, c); push!(V, v); end; sparse(I, J, V, n, n))

"Gauss–Legendre nodes/weights on [0, 1] (Golub–Welsch)"
function nitscheGaussLegendre01(n)
    β = [k / sqrt(4k^2 - 1) for k in 1:n-1]
    E = eigen(SymTridiagonal(zeros(n), β))
    return (E.values .+ 1) ./ 2, E.vectors[1, :] .^ 2
end

"""
    nitschePointMoments1D(c0, sa, p; nsign = 1.0) -> c -> moments

1-D interface: the boundary moments of cell `c0` (interface at s = sa ∈ [−1, 1] in the cell's s-basis), n = nsign:
[nsign sa^k for k = 0..p], zero in every other cell.
"""
nitschePointMoments1D(c0::Integer, sa, p::Integer; nsign = 1.0) =
    c -> (c[1] == c0 ? [nsign * sa^k for k in 0:p] : zeros(p + 1))

"""
    nitscheCellBoundaryMoments2D(φcorners, p) -> (B0, B1, B2)

Moments over the discrete interface Γ_h of one cell — the zero set of φ linear on each Kuhn triangle, i.e. exactly
the boundary of the region whose volume moments `cellMoments` integrates — in the s-basis (s = 2y − 1):
B0[a+1, b+1] = ∫ s₁^a s₂^b dΓ, B_d = ∫ s₁^a s₂^b n_d dΓ, n out of the φ ≤ 0 side, dΓ in cell units.
"""
function nitscheCellBoundaryMoments2D(φc::AbstractMatrix, p::Int)
    B0 = zeros(p + 1, p + 1); B1 = zeros(p + 1, p + 1); B2 = zeros(p + 1, p + 1)
    yq, wq = nitscheGaussLegendre01(p + 2)
    for verts in kuhnSimplices(2)
        V = [SVector{2,Float64}(Float64.(v)) for v in verts]
        φV = [Float64(φc[CartesianIndex(v .+ 1)]) for v in verts]
        ins = [i for i in 1:3 if φV[i] <= 0]; out = [i for i in 1:3 if φV[i] > 0]
        (isempty(ins) || isempty(out)) && continue
        cr(i, j) = V[i] + (φV[i] / (φV[i] - φV[j])) * (V[j] - V[i])
        P, Q = length(ins) == 1 ? (cr(ins[1], out[1]), cr(ins[1], out[2])) : (cr(out[1], ins[1]), cr(out[1], ins[2]))
        L = norm(Q - P); L < 1e-15 && continue
        M = [V[2][1]-V[1][1] V[2][2]-V[1][2]; V[3][1]-V[1][1] V[3][2]-V[1][2]]
        g = M \ [φV[2] - φV[1], φV[3] - φV[1]]; n = g ./ norm(g)
        for (t, w) in zip(yq, wq)
            y = P + t * (Q - P); s1, s2 = 2y[1] - 1, 2y[2] - 1
            for a in 0:p, b in 0:p
                v = w * L * s1^a * s2^b
                B0[a+1, b+1] += v; B1[a+1, b+1] += v * n[1]; B2[a+1, b+1] += v * n[2]
            end
        end
    end
    return B0, B1, B2
end

"boundary moments of every cut cell of a CutCellGeometry{2}: Dict cell => (B0, B1, B2)"
function nitscheBoundaryMoments2D(geom, p)
    ls = geom.levelSet; out = Dict{CartesianIndex{2},NTuple{3,Matrix{Float64}}}()
    for c in CartesianIndices(size(ls.φ) .- 1)
        φc = [ls.φ[c + CartesianIndex(i, j)] for i in 0:1, j in 0:1]
        (all(<=(0.0), φc) || all(>(0.0), φc)) && continue
        out[c] = nitscheCellBoundaryMoments2D(φc, p)
    end
    return out
end

"""
    nitscheWeldedBlocks(LA, LB, γ, b̄; symmetric = true) -> (AA, AB, BA, BB)

Welded interface A | B (n out of A), from the per-layer pieces L = (K = cut volume rows, F = ∮ W F n_A with the
layer's materials, S = ∮ b W' n_A u (test-gradient block, layer's flux coefficient), V = ∮ W u (unit material)):
  rows of A: K_A u_A − ½ (F_A u_A + F_B u_B) − ½s S_A (u_A − u_B) + γ b̄ V (u_A − u_B)
  rows of B: K_B u_B + ½ (F_A u_A + F_B u_B) − ½s S_B (u_A − u_B) − γ b̄ V (u_A − u_B)
(s = 1 with the symmetric term; consistency + penalty with s = 0; the symmetric term changed nothing measurable in
1-D). Full-node operators; the caller masks rows, applies the own-side extensions and the transposed test side.
"""
function nitscheWeldedBlocks(LA, LB, γ, b̄; symmetric::Bool = true)
    s = symmetric ? 1.0 : 0.0
    AA = LA.K .- 0.5 .* LA.F .- 0.5s .* LA.S .+ γ * b̄ .* LA.V
    AB = -0.5 .* LB.F .+ 0.5s .* LA.S .- γ * b̄ .* LA.V
    BA = 0.5 .* LA.F .- 0.5s .* LB.S .- γ * b̄ .* LB.V
    BB = LB.K .+ 0.5 .* LB.F .+ 0.5s .* LB.S .+ γ * b̄ .* LB.V
    return AA, AB, BA, BB
end

"""
    nitscheFluidSolidBlocks(Vsolid, Vfluid, ω) -> (Csp, Cfu)

Natural u–p coupling across a fluid–solid interface (no penalty needed; up1D.jl, inclusion2D.jl): with V_r the value
rows ∮ W (·) n of region r built from the recipe's value pieces and the boundary moments (n out of that region),
  solid rows + Csp p,   Csp = V_solid  (σ·n_s = −p n_s),
  fluid rows + Cfu u,   Cfu = −ω² V_fluid  (p'/ρ_f = ω² u on Γ; with R3 the coefficient −ω² is the problem's field).
"""
nitscheFluidSolidBlocks(Vsolid, Vfluid, ω) = (Vsolid, -ω^2 .* Vfluid)
