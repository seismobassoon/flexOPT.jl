# dev/cutCells/boundaryMoments/boundaryMoments.jl
using UnPack, StaticArrays, SparseArrays, LinearAlgebra
#
# Γ terms of a cut interface built with the SAME ingredients as the OPT cut rows (Nobu, 20 Dec 2026):
# a cut row is Σ_cells Σ_a mS_cell[a] Π_d c_d,cell(a_d) with c_d the 1-D pieces ∂^{l_d}W · Y·Y·K·K of the recipe
# (same Taylor inversions, same truncated W) and mS the volume moments of the material part of the cell. The
# natural weak form drops, for every group ∫ ∂_d W · F_d, the boundary term ∮ W F_d n_d. That term is the same
# contraction with
#     * the pieces of the group rebuilt with the test derivative order LOWERED by one along d (W instead of ∂_d W),
#     * the BOUNDARY moments  bS_cell,d[a] = ∫_{Γ ∩ cell} s^a n_d dΓ  instead of the volume moments.
# Likewise ∮ W u (value block: the zero-order group) and ∮ ∂_d W n_d u (test-gradient block: the zero-order group
# with the test order RAISED along d) give the penalty and the symmetric Nitsche terms. Nothing in src/ changes:
# the blocks are made with flexOPT._cutCellBlock and contracted with flexOPT._cutCellRowsWithMoments.

"""
    boundaryScheme(params, kind; axis = 1) -> CutCellScheme

kind = :flux (groups with test order ≥ 1 along `axis`, order lowered by one), :value (the zero-order group as is),
:testgrad (the zero-order group with the test order raised by one along `axis`).
"""
function boundaryScheme(params::Dict, kind::Symbol; axis::Int = 1)
    base = flexOPT.CutCellScheme(params)
    @unpack famousEquationType, Δ, orderBtime, orderBspace, pointsInSpace, pointsInTime,
        supplementaryOrder, fieldItpl, materItpl = params
    nuCentre = flexOPT._opt_paramget(params, :nuCentre, nothing)
    exactTaylorTotalDegree = flexOPT._opt_paramget(params, :exactTaylorTotalDegree, nothing)
    mode = Symbol(flexOPT._opt_paramget(params, :taylorInverseMode,
        flexOPT._opt_paramget(params, :taylor_inverse_mode, :hierarchical_constrained)))
    trial = (orderBtime=orderBtime, orderBspace=orderBspace, pointsInSpace=pointsInSpace, pointsInTime=pointsInTime,
        nuGeometryMode=:middle, nuCentre=nuCentre, exactTaylorTotalDegree=exactTaylorTotalDegree)
    TOμ = flexOPT.TaylorOptions(fieldItpl, supplementaryOrder); TOμᶜ = flexOPT.TaylorOptions(materItpl, supplementaryOrder)
    eqL, _ = flexOPT.famousEquations(famousEquationType)
    groups = flexOPT.weakTermGroups(flexOPT.naturalWeakForm(eqL))
    blocks = flexOPT.CutCellBlock[]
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
        b, _ = flexOPT._cutCellBlock(eq, trial, TOμ, TOμᶜ, SVector(Δ), mode, o)
        push!(blocks, b)
    end
    isempty(blocks) && error("no group for kind $kind along axis $axis")
    maxDeg = maximum(size(p, 6) - 1 for b in blocks for p in b.spacePieces)
    return flexOPT.CutCellScheme(params, blocks, base.rhs, base.pointsShape, base.pointsIndices, base.ν,
        base.nSpace, max(maxDeg, base.maxDegree), base.timeMarching)
end

"rows (Dict row => [(col, v)]) of a boundary scheme at `nodes`, with the per-cell boundary moments `bmom(c)`"
boundaryRows(bscheme, bmom, nodes, models, prepared) =
    flexOPT._cutCellRowsWithMoments(bscheme, bmom, nodes, models, prepared).A

"Dict rows → sparse matrix (n × n)"
rowsToSparse(rows, n) = (I = Int[]; J = Int[]; V = Float64[];
    for (r, es) in rows, (c, v) in es; push!(I, r); push!(J, c); push!(V, v); end; sparse(I, J, V, n, n))

"Gauss–Legendre nodes/weights on [0, 1] (Golub–Welsch)"
function gaussLegendre01(n)
    β = [k / sqrt(4k^2 - 1) for k in 1:n-1]
    E = eigen(SymTridiagonal(zeros(n), β))
    return (E.values .+ 1) ./ 2, E.vectors[1, :] .^ 2
end

"""
    cellBoundaryMoments2D(φcorners, p) -> (B0, B1, B2)

Moments over the discrete interface Γ_h of one cell — the zero set of φ linear on each Kuhn triangle, i.e. exactly
the boundary of the region whose volume moments `cellMoments` integrates — in the s-basis (s = 2y − 1):
B0[a+1, b+1] = ∫ s₁^a s₂^b dΓ, B_d = ∫ s₁^a s₂^b n_d dΓ, n out of the φ ≤ 0 side, dΓ in cell units.
"""
function cellBoundaryMoments2D(φc::AbstractMatrix, p::Int)
    B0 = zeros(p + 1, p + 1); B1 = zeros(p + 1, p + 1); B2 = zeros(p + 1, p + 1)
    yq, wq = gaussLegendre01(p + 2)
    for verts in flexOPT.kuhnSimplices(2)
        V = [SVector{2,Float64}(Float64.(v)) for v in verts]
        φV = [Float64(φc[CartesianIndex(v .+ 1)]) for v in verts]
        ins = [i for i in 1:3 if φV[i] <= 0]; out = [i for i in 1:3 if φV[i] > 0]
        (isempty(ins) || isempty(out)) && continue
        cr(i, j) = V[i] + (φV[i] / (φV[i] - φV[j])) * (V[j] - V[i])
        P, Q = length(ins) == 1 ? (cr(ins[1], out[1]), cr(ins[1], out[2])) : (cr(out[1], ins[1]), cr(out[1], ins[2]))
        L = norm(Q - P); L < 1e-15 && continue
        # gradient of the linear φ on the triangle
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
function boundaryMoments2D(geom, p)
    ls = geom.levelSet; out = Dict{CartesianIndex{2},NTuple{3,Matrix{Float64}}}()
    for c in CartesianIndices(size(ls.φ) .- 1)
        φc = [ls.φ[c + CartesianIndex(i, j)] for i in 0:1, j in 0:1]
        (all(<=(0.0), φc) || all(>(0.0), φc)) && continue
        out[c] = cellBoundaryMoments2D(φc, p)
    end
    return out
end
