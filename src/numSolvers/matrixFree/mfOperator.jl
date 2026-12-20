# src/numSolvers/matrixFree/mfOperator.jl  (Claude, 18 Dec 2026; owner's OK "oui pour matrix free";
# moved from dev/matrixFree3D on 20 Dec 2026, owner: "GPU doit être dans src/")
#
# Matrix-free condensed operators for the lumped march of dev/cutCells/run3D.jl
# (ENV FLEXOPT_MATRIX_FREE=1), so that the 3-D volume operator (A, L, R and their copies:
# ~25 GB for OPT5 at 500 m, 52 bytes per non-zero) is never assembled.
#
# * Uncut rows: the rows of the cut-cell scheme with full cells (= the volume rows, the
#   self-check of run3D.jl), computed once per distinct stencil "level" (models that depend on
#   z only: one row per z level, deduplicated by the material read on the stencil and by the
#   points that fall in the grid), stored as small dense stencils (e, f, point[, time level]).
#   Stencil points outside the grid are dropped, as in the assembled operator.
# * Cerjan: the assembled operator weights the past-level columns by exp(-damping d²) of the
#   column point (d = distance to the model box); here the weight multiplies the known field.
# * Cut rows and aggregation (row(target) += row(sliver)) stay sparse ("irregular" rows);
#   the void constraints are condensed with E as in run3D.jl: A_r u_r = rows(solid) of A (E u_r).
# * Predictors: lumped centre blocks and near27 (sparse, 27 points per row), built from the
#   condensed rows without assembling A_r.
using SparseArrays, LinearAlgebra, Printf
# read at run time (not at precompilation)
mfCerjanVolume() = get(ENV, "FLEXOPT_MF_CERJAN_VOLUME", "0") == "1"

struct MFStencils
    off::Vector{CartesianIndex{3}}     # space offsets of the stencil
    A::Array{Float64,4}                # (e, f, q, level)          future level
    L::Array{Float64,5}                # (e, f, q, t, level)       past levels t = 1 .. T-1
    R::Array{Float64,5}                # (e, c, q, s, level)       force, time slots s = 1 .. T
end

"Stub with the fields of a prepared system that the cut-cell row code reads."
mfPreparedStub(shape; NF=3, NFF=3, T=3) = (spaceShape=shape, NpointsSpace=prod(shape), NField=NF,
    NForceField=NFF, timePointsUsedForOneStep=T, NforcePoints=prod(shape))

"""
    mfStencils(scheme, modelsWhole, shape, stub) -> (stencils, levelOf::Array{Int32,3})

One uncut row per z level (x, y at the centre of the grid), deduplicated.
"""
function mfStencils(scheme, modelsWhole, shape, stub)
    N = 3
    NF, NFF, T, NP = stub.NField, stub.NForceField, stub.timePointsUsedForOneStep, stub.NpointsSpace
    p = scheme.maxDegree
    fullS = flexOPT._sMoments(flexOPT.fullCellMoments(N, p))
    νspace = CartesianIndex(Tuple(scheme.ν[1:N]))
    off = unique([CartesianIndex(Tuple(Int.(pt[1:N]))) - νspace for pt in scheme.pointsIndices])
    qOf = Dict(o => q for (q, o) in enumerate(off))
    ic, jc = cld(shape[1], 2), cld(shape[2], 2)
    all(o -> 1 <= ic + o[1] <= shape[1] && 1 <= jc + o[2] <= shape[2], off) || error("grid too narrow for the stencil")
    mshape = size(modelsWhole[1])
    clampI(J) = CartesianIndex(ntuple(d -> clamp(J[d], 1, mshape[d]), N))
    # key of a level: material on the stencil, stencil points in the grid (z)
    keyOf(k) = (G = CartesianIndex(ic, jc, k);
        ([Float64(m[clampI(G + o)]) for m in modelsWhole for o in off], BitVector([1 <= k + o[3] <= shape[3] for o in off])))
    keys_ = [keyOf(k) for k in 1:shape[3]]
    uniq = unique(keys_)
    levelOfK = [findfirst(==(keys_[k]), uniq) for k in 1:shape[3]]
    reps = [findfirst(==(u), keys_) for u in uniq]
    nl, nq = length(uniq), length(off)
    A = zeros(NF, NF, nq, nl); L = zeros(NF, NF, nq, T - 1, nl); R = zeros(NF, NFF, nq, T, nl)
    LI = LinearIndices(shape); CI = CartesianIndices(shape)
    t = @elapsed rows = flexOPT._cutCellRowsWithMoments(scheme, _ -> fullS, [CartesianIndex(ic, jc, k) for k in reps],
        modelsWhole, stub)
    for (l, k) in enumerate(reps)
        G = CartesianIndex(ic, jc, k); lpG = LI[G]
        for e in 1:NF
            row = (lpG - 1) * NF + e
            for (col, v) in rows.A[row]
                lp = (col - 1) % NP + 1; f = (col - 1) ÷ NP + 1
                A[e, f, qOf[CI[lp] - G], l] += v
            end
            for (col, v) in rows.L[row]
                lp = (col - 1) % NP + 1; r = (col - 1) ÷ NP
                L[e, r % NF + 1, qOf[CI[lp] - G], r ÷ NF + 1, l] += v
            end
            for (col, v) in rows.R[row]
                lp = (col - 1) % NP + 1; r = (col - 1) ÷ NP
                R[e, r % NFF + 1, qOf[CI[lp] - G], r ÷ NFF + 1, l] += v
            end
        end
    end
    @printf("  matrix-free stencils: %d points, %d z levels -> %d distinct rows (%.1f s)\n", nq, shape[3], nl, t)
    levelOf = Array{Int32,3}(undef, shape...)
    for I in CI; levelOf[I] = levelOfK[I[3]]; end
    MFStencils(off, A, L, R), levelOf
end

"Cerjan weight of every grid point (past-level columns of the assembled operator)."
function mfCerjanWeights(shape, padLower, Nmodel, damping)
    one3, Nm = CartesianIndex(1, 1, 1), CartesianIndex(Nmodel)
    w = ones(prod(shape))
    get(ENV, "FLEXOPT_MF_NOCERJAN", "0") == "1" && return w          # debug
    for (lp, I) in enumerate(CartesianIndices(shape))
        d2 = distance2_point_to_box(I - padLower, one3, Nm)
        d2 > 0 && (w[lp] = exp(-damping * d2))
    end
    w
end

"Entries (column, value) of the uncut row (G, e) from the stencils (points in the grid only)."
function mfStencilRow(st::MFStencils, levelOf, G, e, shape, NP, NF, NFF, T)
    LI = LinearIndices(shape); l = levelOf[G]
    rA, rL, rR = Tuple{Int,Float64}[], Tuple{Int,Float64}[], Tuple{Int,Float64}[]
    for (q, o) in enumerate(st.off)
        J = G + o
        checkbounds(Bool, LI, J) || continue
        lp = LI[J]
        for f in 1:NF
            v = st.A[e, f, q, l]; v != 0 && push!(rA, (lp + (f - 1) * NP, v))
            for t in 1:T-1
                v = st.L[e, f, q, t, l]; v != 0 && push!(rL, (lp + (f - 1) * NP + (t - 1) * NP * NF, v))
            end
        end
        for c in 1:NFF, s in 1:T
            v = st.R[e, c, q, s, l]; v != 0 && push!(rR, (lp + (c - 1) * NP + (s - 1) * NP * NFF, v))
        end
    end
    rA, rL, rR
end

struct MFOperator
    st::MFStencils
    levelOf::Array{Int32,3}          # level of every grid point
    level::Vector{Int32}             # level of each solid point
    pts::Vector{Int}                 # linear index (whole grid) of each solid point
    interior::BitVector              # every stencil point in the grid
    irregular::BitVector             # cut node or aggregation target: sparse row
    linoff::Vector{Int}
    cioff::Vector{CartesianIndex{3}}
    shape::NTuple{3,Int}
    NP::Int; NF::Int; T::Int
    E::SparseMatrixCSC{Float64,Int}  # u = E u_r
    irrRows::Vector{Int}             # condensed row indices of the irregular rows
    SA::SparseMatrixCSC{Float64,Int} # transposed irregular A rows: column j = row irrRows[j]
    SL::SparseMatrixCSC{Float64,Int} # transposed irregular L rows
    wC::Vector{Float64}              # Cerjan weight per point
    ufull::Vector{Float64}
    kw::Vector{Float64}              # weighted known
    # ghosts with the transposed test (20 Dec 2026, src/cutCells/ghostBoundaries.jl): the rows of the
    # other-side nodes whose test support touches the material (void rows, nv of them) are computed on
    # the extended field and sent back to the material rows by Eᵀ: y += gT (gAᵀ u)
    gA::SparseMatrixCSC{Float64,Int} # transposed void A rows (column j = void row j)
    gL::SparseMatrixCSC{Float64,Int} # transposed void L rows
    gT::SparseMatrixCSC{Float64,Int} # (Ns NF × nv): condensed row (k-1)NF+c ← void row j, weight E[void row, (k, c)]
    gv::Vector{Float64}
end

"""
    mfBuild(st, levelOf, rows, aggregation, solid, cut, E, solidPts, wC, stub) -> MFOperator, irregular R rows

`rows`: cut-cell rows (unweighted L), `aggregation`: sliverAggregation output.
"""
function mfBuild(st::MFStencils, levelOf, rows, aggregation, solid, cut, E, solidPts, wC, stub; ghostVoid=nothing)
    shape = stub.spaceShape; NP, NF, NFF, T = stub.NpointsSpace, stub.NField, stub.NForceField, stub.timePointsUsedForOneStep
    LI = LinearIndices(shape); CI = CartesianIndices(shape)
    Ns = length(solidPts)
    reduced = zeros(Int, NP); reduced[solidPts] .= 1:Ns
    # irregular rows: solid cut nodes, aggregation targets (+= sliver rows)
    irrA = Dict{Int,Vector{Tuple{Int,Float64}}}(); irrL = Dict{Int,Vector{Tuple{Int,Float64}}}()
    irrR = Dict{Int,Vector{Tuple{Int,Float64}}}()
    base(G, e) = (row = (LI[G] - 1) * NF + e;
        haskey(rows.A, row) ? (copy(rows.A[row]), copy(rows.L[row]), copy(rows.R[row])) :
            mfStencilRow(st, levelOf, G, e, shape, NP, NF, NFF, T))
    condRow(G, e) = (reduced[LI[G]] - 1) * NF + e
    function ensure!(G)
        for e in 1:NF
            r = condRow(G, e)
            haskey(irrA, r) && continue
            a, l, f = base(G, e); irrA[r] = a; irrL[r] = l; irrR[r] = f
        end
    end
    for G in cut
        solid[G] && ensure!(G)
    end
    for agg in aggregation
        agg.aggregate || continue
        solid[agg.target] || error("aggregation target $(agg.target) is not material")
        ensure!(agg.target)
        for e in 1:NF
            row = (LI[agg.node] - 1) * NF + e
            haskey(rows.A, row) || error("sliver node $(agg.node) has no cut row")
            r = condRow(agg.target, e)
            append!(irrA[r], rows.A[row]); append!(irrL[r], rows.L[row]); append!(irrR[r], rows.R[row])
        end
    end
    irregular = falses(Ns)
    for r in keys(irrA); irregular[(r - 1) ÷ NF + 1] = true; end
    irrRows = sort!(collect(keys(irrA)))
    tr(d, ncol) = (I_ = Int[]; J_ = Int[]; V_ = Float64[];
        for (j, r) in enumerate(irrRows), (c, v) in d[r]; push!(I_, c); push!(J_, j); push!(V_, v); end;
        sparse(I_, J_, V_, ncol, length(irrRows)))
    SA = tr(irrA, NP * NF); SL = tr(irrL, NP * NF * (T - 1))
    nq = length(st.off)
    linoff = [o[1] + o[2] * shape[1] + o[3] * shape[1] * shape[2] for o in st.off]
    interior = BitVector([all(o -> checkbounds(Bool, LI, CI[p] + o), st.off) for p in solidPts])
    level = Int32[levelOf[p] for p in solidPts]
    # ghosts: void rows and their transposed-test weights (rows of E at the void nodes)
    vrows = Int[]; nSkip = 0
    if ghostVoid !== nothing
        for G in ghostVoid, e in 1:NF
            row = (LI[G] - 1) * NF + e
            haskey(rows.A, row) ? push!(vrows, row) : (nSkip += 1)
        end
    end
    trv(d, ncol) = (I_ = Int[]; J_ = Int[]; V_ = Float64[];
        for (j, r) in enumerate(vrows), (c, v) in d[r]; push!(I_, c); push!(J_, j); push!(V_, v); end;
        sparse(I_, J_, V_, ncol, length(vrows)))
    gA = trv(rows.A, NP * NF); gL = trv(rows.L, NP * NF * (T - 1))
    Et = sparse(transpose(E))
    gI, gJ, gV = Int[], Int[], Float64[]
    for (j, r) in enumerate(vrows)
        G = (r - 1) ÷ NF + 1; e = (r - 1) % NF + 1
        for kk in nzrange(Et, G + (e - 1) * NP)
            c = Et.rowval[kk]; k = (c - 1) % Ns + 1; f = (c - 1) ÷ Ns + 1
            push!(gI, (k - 1) * NF + f); push!(gJ, j); push!(gV, Et.nzval[kk])
        end
    end
    gT = sparse(gI, gJ, gV, Ns * NF, length(vrows))
    ghostVoid === nothing || @printf("  ghosts (transposed test): %d void rows, %d without a cut row (empty), gT nnz %d\n",
        length(vrows), nSkip, nnz(gT))
    global MF_GHOST_R[] = Dict(j => rows.R[r] for (j, r) in enumerate(vrows))
    op = MFOperator(st, levelOf, level, solidPts, interior, irregular, linoff, collect(st.off), shape, NP, NF, T, E,
        irrRows, SA, SL, wC, zeros(NP * NF), zeros(NP * NF * (T - 1)), gA, gL, gT, zeros(length(vrows)))
    @printf("  matrix-free operator: %d material nodes, %d irregular (cut / aggregated), %d near the grid edges\n",
        Ns, count(irregular), count(.!interior))
    op, irrR
end

# y[(k-1)NF+e] = α Σ stencil · u + β y over the regular rows, `x` the full field (NF·NP per level)
function _mfStencilProduct!(y, op::MFOperator, x, C::Array{Float64,5}, nlev, α, β)
    NP, NF = op.NP, op.NF
    CI = CartesianIndices(op.shape); LI = LinearIndices(op.shape)
    nq = length(op.linoff)
    Threads.@threads for k in eachindex(op.pts)
        op.irregular[k] && continue
        p = op.pts[k]; l = op.level[k]
        a1 = 0.0; a2 = 0.0; a3 = 0.0
        if op.interior[k]
            @inbounds for t in 1:nlev, q in 1:nq
                j = p + op.linoff[q] + (t - 1) * NP * NF
                u1 = x[j]; u2 = x[j+NP]; u3 = x[j+2NP]
                a1 += C[1, 1, q, t, l] * u1 + C[1, 2, q, t, l] * u2 + C[1, 3, q, t, l] * u3
                a2 += C[2, 1, q, t, l] * u1 + C[2, 2, q, t, l] * u2 + C[2, 3, q, t, l] * u3
                a3 += C[3, 1, q, t, l] * u1 + C[3, 2, q, t, l] * u2 + C[3, 3, q, t, l] * u3
            end
        else
            G = CI[p]
            for t in 1:nlev, q in 1:nq
                J = G + op.cioff[q]
                checkbounds(Bool, LI, J) || continue
                j = LI[J] + (t - 1) * NP * NF
                u1 = x[j]; u2 = x[j+NP]; u3 = x[j+2NP]
                a1 += C[1, 1, q, t, l] * u1 + C[1, 2, q, t, l] * u2 + C[1, 3, q, t, l] * u3
                a2 += C[2, 1, q, t, l] * u1 + C[2, 2, q, t, l] * u2 + C[2, 3, q, t, l] * u3
                a3 += C[3, 1, q, t, l] * u1 + C[3, 2, q, t, l] * u2 + C[3, 3, q, t, l] * u3
            end
        end
        r = (k - 1) * NF
        if β == 0
            y[r+1] = α * a1; y[r+2] = α * a2; y[r+3] = α * a3
        else
            y[r+1] = α * a1 + β * y[r+1]; y[r+2] = α * a2 + β * y[r+2]; y[r+3] = α * a3 + β * y[r+3]
        end
    end
    y
end

const MF_GHOST_R = Ref{Any}(Dict{Int,Any}())
"ghost rows: y += α gT (Sᵀ x)"
function _mfGhost!(y, op::MFOperator, S::SparseMatrixCSC, x, α)
    size(op.gT, 2) == 0 && return y
    mul!(op.gv, transpose(S), x)
    mul!(y, op.gT, op.gv, α, true)
end

function _mfIrregular!(y, op::MFOperator, S::SparseMatrixCSC, x, α, β)
    rv, nz = rowvals(S), nonzeros(S)
    Threads.@threads for j in eachindex(op.irrRows)
        s = 0.0
        @inbounds for k in nzrange(S, j); s += nz[k] * x[rv[k]]; end
        r = op.irrRows[j]
        y[r] = β == 0 ? α * s : α * s + β * y[r]
    end
    y
end

"A_r: y = α A_r u_r + β y (u_r: material unknowns, field-major)."
struct MFAr; op::MFOperator; end
"L_r: y = α L_r k + β y (k: the known field, NP × NF × (T-1))."
struct MFLr; op::MFOperator; end

function LinearAlgebra.mul!(y::AbstractVector, M::MFAr, x::AbstractVector, α::Number, β::Number)
    op = M.op
    mul!(op.ufull, op.E, x)
    A = op.st.A
    _mfStencilProduct!(y, op, op.ufull, reshape(A, size(A, 1), size(A, 2), size(A, 3), 1, size(A, 4)), 1, α, β)
    _mfIrregular!(y, op, op.SA, op.ufull, α, β)
    _mfGhost!(y, op, op.gA, op.ufull, α)
end
function LinearAlgebra.mul!(y::AbstractVector, M::MFLr, x::AbstractVector, α::Number, β::Number)
    op = M.op; NPF = op.NP * op.NF
    Threads.@threads for t in 1:op.T-1
        for f in 1:op.NF, p in 1:op.NP
            j = p + (f - 1) * op.NP + (t - 1) * NPF
            op.kw[j] = op.wC[p] * x[j]
        end
    end
    L = op.st.L
    # 18 Dec 2026: the assembled 3-D volume operator carries no Cerjan weight on its past-level
    # columns (measured with FLEXOPT_MF_CHECK: only the cut rows are weighted, in run3D.jl), so
    # the uncut rows read the unweighted field unless FLEXOPT_MF_CERJAN_VOLUME=1
    _mfStencilProduct!(y, op, mfCerjanVolume() ? op.kw : x, L, op.T - 1, α, β)
    _mfIrregular!(y, op, op.SL, op.kw, α, β)
    _mfGhost!(y, op, op.gL, op.kw, α)
end
LinearAlgebra.mul!(y::AbstractVector, M::Union{MFAr,MFLr}, x::AbstractVector) = mul!(y, M, x, true, false)

"Condensed future entries of row (k, e): callback(condensed point k', field f, value)."
function mfEachCondensed(op::MFOperator, Et::SparseMatrixCSC, Ns, k, e, irrIndex, callback)
    NP, NF = op.NP, op.NF
    rvE, nzE = rowvals(Et), nonzeros(Et)
    function emit(col, v)                       # full column -> E row -> condensed columns
        for kk in nzrange(Et, col)
            c = rvE[kk]
            callback((c - 1) % Ns + 1, (c - 1) ÷ Ns + 1, v * nzE[kk])
        end
    end
    if op.irregular[k]
        j = irrIndex[(k - 1) * NF + e]
        rv, nz = rowvals(op.SA), nonzeros(op.SA)
        for kk in nzrange(op.SA, j); emit(rv[kk], nz[kk]); end
    else
        LI = LinearIndices(op.shape); CI = CartesianIndices(op.shape)
        G = CI[op.pts[k]]; l = op.level[k]
        for (q, o) in enumerate(op.cioff)
            J = G + o
            checkbounds(Bool, LI, J) || continue
            for f in 1:NF
                v = op.st.A[e, f, q, l]
                v != 0 && emit(LI[J] + (f - 1) * NP, v)
            end
        end
    end
end

"""
    mfPredictors(op; near27=false) -> (centre blocks, P27 or nothing, D27 or nothing)

centre: inverse of the lumped future blocks of A_r (sum of each row per field), as
predictorBlocks(A_r, NF, Ns, falses(Ns)); near27: as near27Predictor of run3D.jl.
"""
function mfPredictors(op::MFOperator; near27::Bool=false)
    NF = op.NF; Ns = length(op.pts)
    Et = sparse(transpose(op.E))
    irrIndex = Dict(r => j for (j, r) in enumerate(op.irrRows))
    CI = CartesianIndices(op.shape)
    ijk = [CI[p] for p in op.pts]
    pos = Dict(ijk[k] => k for k in 1:Ns)
    blocks = zeros(NF, NF, Ns); D = zeros(NF, NF, Ns)
    nT = Threads.nthreads()
    parts = [(Int[], Int[], Float64[]) for _ in 1:nT]
    chunks = collect(Iterators.partition(1:Ns, cld(Ns, nT)))
    Threads.@threads for c in eachindex(chunks)
        I_, J_, V_ = parts[c]
        acc = Dict{Int,Float64}()
        for k in chunks[c], e in 1:NF
            empty!(acc)
            row = (k - 1) * NF + e
            mfEachCondensed(op, Et, Ns, k, e, irrIndex, (kk, f, v) -> begin
                blocks[e, f, k] += v
                kk == k && (D[e, f, k] += v)
                if near27
                    o = CartesianIndex(clamp.(Tuple(ijk[kk] - ijk[k]), -1, 1))
                    t = get(pos, ijk[k] + o, k)
                    col = t + Ns * (f - 1)
                    acc[col] = get(acc, col, 0.0) + v
                end
            end)
            for (col, v) in acc; push!(I_, row); push!(J_, col); push!(V_, v); end
        end
    end
    # ghosts: lumped row sums of gT (gAᵀ E), per field of the condensed columns. NB (20 Dec 2026): with void
    # rows (curved surface in 3-D) this lumped predictor makes the explicit march diverge (implicit march stable)
    if size(op.gT, 2) > 0
        Ers = zeros(size(op.E, 1), NF)                     # Σ over the condensed columns of field f of each E row
        rvE, nzE = rowvals(op.E), nonzeros(op.E)
        for c in 1:size(op.E, 2), kk in nzrange(op.E, c); Ers[rvE[kk], (c - 1) ÷ Ns + 1] += nzE[kk]; end
        sv = transpose(op.gA) * Ers                        # (nv × NF)
        rvT, nzT = rowvals(op.gT), nonzeros(op.gT)
        for j in 1:size(op.gT, 2), kk in nzrange(op.gT, j)
            r = rvT[kk]; k = (r - 1) ÷ NF + 1; a = (r - 1) % NF + 1
            for f in 1:NF; blocks[a, f, k] += nzT[kk] * sv[j, f]; end
        end
    end
    inv3(B) = (Binv = similar(B); w = 0.0;
        for k in axes(B, 3); Binv[:, :, k] .= inv(B[:, :, k]); w = max(w, cond(B[:, :, k])); end; (Binv, w))
    Bi, worst = inv3(blocks)
    centre = (npoints=Ns, nfield=NF, inverse_blocks=Bi, worstCondition=worst)
    near27 || return centre, nothing, nothing
    Di, _ = inv3(D)
    P27 = sparse(vcat(getindex.(parts, 1)...), vcat(getindex.(parts, 2)...), vcat(getindex.(parts, 3)...), Ns * NF, Ns * NF)
    centre, P27, (npoints=Ns, nfield=NF, inverse_blocks=Di, worstCondition=NaN)
end

"R_r restricted to the source columns: rows whose stencil reaches a source point."
function mfSourceMatrix(op::MFOperator, irrR, srcCols, stub)
    NP, NF, NFF, T = op.NP, op.NF, stub.NForceField, op.T
    LI = LinearIndices(op.shape); CI = CartesianIndices(op.shape)
    Ns = length(op.pts)
    reduced = zeros(Int, NP); reduced[op.pts] .= 1:Ns
    colIdx = Dict(c => j for (j, c) in enumerate(srcCols))
    I_, J_, V_ = Int[], Int[], Float64[]
    srcPts = unique([(c - 1) % NP + 1 for c in srcCols])
    rowsDone = Set{Int}()
    for sp in srcPts, o in op.cioff
        G = CI[sp] - o
        checkbounds(Bool, LI, G) || continue
        k = reduced[LI[G]]; k == 0 && continue
        k in rowsDone && continue; push!(rowsDone, k)
        for e in 1:NF
            r = (k - 1) * NF + e
            entries = op.irregular[k] ? irrR[r] : mfStencilRow(op.st, op.levelOf, G, e, op.shape, NP, NF, NFF, T)[3]
            for (c, v) in entries
                j = get(colIdx, c, 0); j == 0 && continue
                push!(I_, r); push!(J_, j); push!(V_, v)
            end
        end
    end
    gR = MF_GHOST_R[]
    if size(op.gT, 2) > 0
        rvT, nzT = rowvals(op.gT), nonzeros(op.gT)
        for j in 1:size(op.gT, 2), (c, v) in get(gR, j, Tuple{Int,Float64}[])
            js = get(colIdx, c, 0); js == 0 && continue
            for kk in nzrange(op.gT, j); push!(I_, rvT[kk]); push!(J_, js); push!(V_, v * nzT[kk]); end
        end
    end
    sparse(I_, J_, V_, Ns * NF, length(srcCols))
end

"Material points and the condensation u = E u_r (as dev/cutCells/run3D.jl)."
function mfCondensation(solid, aggregation, shape, NF)
    LI = LinearIndices(shape); NP = prod(shape)
    solidPts = [LI[I] for I in CartesianIndices(shape) if solid[I]]
    Ns = length(solidPts)
    reduced = zeros(Int, NP); reduced[solidPts] .= 1:Ns
    Ei, Ej, Ev = Int[], Int[], Float64[]
    for f in 1:NF, (k, p) in enumerate(solidPts)
        push!(Ei, p + (f - 1) * NP); push!(Ej, k + (f - 1) * Ns); push!(Ev, 1.0)
    end
    for a in aggregation, f in 1:NF, (J, w) in a.extension
        kJ = reduced[LI[J]]
        kJ > 0 || error("extension of $(a.node) reads a void node $J")
        push!(Ei, LI[a.node] + (f - 1) * NP); push!(Ej, kJ + (f - 1) * Ns); push!(Ev, w)
    end
    solidPts, sparse(Ei, Ej, Ev, NP * NF, Ns * NF)
end
