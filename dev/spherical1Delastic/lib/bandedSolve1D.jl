# dev/spherical1Delastic/lib/bandedSolve1D.jl (Claude-authored, 16 Dec 2026)
#
# Banded in-place solver for the (ω, l) systems of pointSourceSynthetics, instead of a
# general sparse LU (UMFPACK) per (ω, l).
#
#   K(ω, l) = Σ_i c_i(ω, l) M_i      (M_i = T, H0, Hk, HΛ, Cpl and, with Q, the q1/q2 parts)
#
# * The union pattern of the M_i is computed once per system, and a reverse Cuthill–McKee
#   ordering (only if it reduces the bandwidth) makes it banded (kl, ku).
# * Per (ω, l): the values of K on the pattern are the combination of the precomputed value
#   vectors of the M_i (no sparse matrix sum, no allocation), scattered into LAPACK band
#   storage, then zgbtrf/zgbtrs (partial pivoting, same as an LU; the extra kl rows hold the
#   fill-in).
# * One workspace per thread (task-local through `Threads.threadid()` is not safe with
#   :dynamic scheduling, so the caller passes its own workspace).
#
# Exactly the same linear system as `lu(anelasticOperator(...)) \ L`: the solutions agree to
# round-off (checked by bandedSelfCheck).

using LinearAlgebra, SparseArrays

struct BandedSystem
    n::Int
    kl::Int
    ku::Int
    perm::Vector{Int}           # new → old (K[perm, perm] is banded)
    iperm::Vector{Int}          # old → new
    bandIndex::Vector{Int}      # linear index in AB (ldab × n) of each pattern entry
    values::Vector{Vector{Float64}}   # values of each M_i on the pattern
    V::Matrix{Float64}          # the same, term × entry (one contiguous column per entry)
    names::Vector{Symbol}
end

"Terms (name, matrix) of `anelasticOperator(sys, q, …)`; q = nothing: elastic."
function _operatorTerms(sys, q)
    t = Pair{Symbol,SparseMatrixCSC{Float64,Int}}[
        :T => sys.T, :H0 => sys.H0, :Hk => sys.Hk, :HΛ => sys.HΛ, :Cpl => sys.Cpl]
    if !isnothing(q)
        for (tag, qq) in ((:q1, q.q1), (:q2, q.q2)), f in (:T, :H0, :Hk, :HΛ)
            push!(t, Symbol(tag, "_", f) => getfield(qq, f))
        end
    end
    return t
end

"Coefficients c_i(ω, l) of the terms of `_operatorTerms`, as in `anelasticOperator`."
function _operatorCoefficients(q, Ω, ω, l)
    Λ = l * (l + 1); k = sqrt(Λ)
    c = ComplexF64[Ω^2, 1, k, Λ, Ω]
    if !isnothing(q)
        a, b = dsmAttenuationAB(ω)
        append!(c, (-a * Ω^2, a, a * k, a * Λ))
        append!(c, ((a^2 - b) * Ω^2, b, b * k, b * Λ))
    end
    return c
end

"Reverse Cuthill–McKee ordering of a symmetric pattern (new → old)."
function _rcm(P::SparseMatrixCSC)
    n = size(P, 1)
    S = P .| P'                                   # symmetrised pattern (Bool)
    deg = [S.colptr[j+1] - S.colptr[j] for j in 1:n]
    seen = falses(n); order = Int[]
    while length(order) < n
        start = argmin([seen[i] ? typemax(Int) : deg[i] for i in 1:n])
        seen[start] = true; queue = [start]; head = 1
        while head <= length(queue)
            v = queue[head]; head += 1; push!(order, v)
            nb = [S.rowval[p] for p in S.colptr[v]:S.colptr[v+1]-1 if !seen[S.rowval[p]]]
            sort!(nb; by=i -> deg[i])
            for u in nb
                seen[u] = true; push!(queue, u)
            end
        end
    end
    return reverse(order)
end

function _bandwidths(P::SparseMatrixCSC, iperm)
    kl = 0; ku = 0
    for j in 1:size(P, 2), p in P.colptr[j]:P.colptr[j+1]-1
        i = P.rowval[p]
        d = iperm[i] - iperm[j]
        d > 0 ? (kl = max(kl, d)) : (ku = max(ku, -d))
    end
    return kl, ku
end

function BandedSystem(sys, q=nothing)
    terms = _operatorTerms(sys, q)
    n = size(sys.T, 1)
    P = spzeros(Bool, n, n)
    for (_, M) in terms
        P = P .| (M .!= 0)
    end
    P = P .| sparse(1:n, 1:n, trues(n), n, n)     # keep the diagonal in the pattern
    id = collect(1:n)
    kl0, ku0 = _bandwidths(P, id)
    perm = _rcm(P); iperm = invperm(perm)
    kl1, ku1 = _bandwidths(P, iperm)
    if kl1 + ku1 >= kl0 + ku0
        perm = id; iperm = id; kl, ku = kl0, ku0
    else
        kl, ku = kl1, ku1
    end
    ldab = 2kl + ku + 1
    nz = nnz(P)
    bandIndex = Vector{Int}(undef, nz)
    for j in 1:n, p in P.colptr[j]:P.colptr[j+1]-1
        i = P.rowval[p]
        inew, jnew = iperm[i], iperm[j]
        bandIndex[p] = (jnew - 1) * ldab + (kl + ku + 1 + inew - jnew)
    end
    values = Vector{Vector{Float64}}()
    for (_, M) in terms
        v = zeros(nz)
        for j in 1:n, p in M.colptr[j]:M.colptr[j+1]-1
            i = M.rowval[p]
            r = searchsortedfirst(view(P.rowval, P.colptr[j]:P.colptr[j+1]-1), i)
            v[P.colptr[j]+r-1] += M.nzval[p]
        end
        push!(values, v)
    end
    V = permutedims(reduce(hcat, values))
    return BandedSystem(n, kl, ku, perm, iperm, bandIndex, values, V, first.(terms))
end

"Per-thread workspace for `bandedSolve!`."
bandedWorkspace(B::BandedSystem, nrhs) =
    (AB=zeros(ComplexF64, 2B.kl + B.ku + 1, B.n), vals=zeros(ComplexF64, length(B.bandIndex)),
     rhs=zeros(ComplexF64, B.n, nrhs), ipiv=zeros(LinearAlgebra.BlasInt, B.n))

"""
    bandedSolve!(ws, B, c, L) -> X (a view of ws.rhs, original ordering applied on output)

Solve (Σ c_i M_i) X = L.  The returned matrix is overwritten by the next call with the
same workspace: copy the rows you need.
"""
function bandedSolve!(ws, B::BandedSystem, c, L)
    AB = ws.AB
    fill!(AB, 0)
    _fillBand!(AB, B.V, B.bandIndex, c)
    rhs = ws.rhs
    rhs = ws.rhs
    @inbounds for k in axes(L, 2), i in 1:B.n
        rhs[i, k] = L[B.perm[i], k]
    end
    _, ipiv = LAPACK.gbtrf!(B.kl, B.ku, B.n, AB)
    LAPACK.gbtrs!('N', B.kl, B.ku, B.n, AB, ipiv, rhs)
    return rhs
end

"AB[bandIndex[p]] = Σ_t c[t] V[t, p] (one pass over the pattern, function barrier)."
function _fillBand!(AB, V, bandIndex, c)
    nt = size(V, 1)
    @inbounds for p in eachindex(bandIndex)
        re = 0.0; im_ = 0.0
        @simd for t in 1:nt
            v = V[t, p]
            re += real(c[t]) * v; im_ += imag(c[t]) * v
        end
        AB[bandIndex[p]] = complex(re, im_)
    end
    return AB
end

"""
    bandedRowsSolve!(ws, B, c, Lp, rowsNew) -> G (length(rowsNew) × size(Lp, 2))

Rows `rowsNew` (new numbering, B.iperm[old rows]) of (Σ c_i M_i)⁻¹ L, with Lp = L[B.perm, :],
from ONE solve with the transposed factor per wanted row: G = (A⁻ᵀ E)ᵀ Lp (no conjugate).
With 2 surface rows and 4 load columns (P-SV), or 1 row and 2 columns (SH), this halves the
triangular solves. The workspace needs `rhs` with length(rowsNew) columns.
"""
function bandedRowsSolve!(ws, B::BandedSystem, c, Lp, rowsNew)
    AB = ws.AB
    fill!(AB, 0)
    _fillBand!(AB, B.V, B.bandIndex, c)
    E = ws.rhs
    fill!(E, 0)
    for (k, r) in enumerate(rowsNew)
        E[r, k] = 1
    end
    _, ipiv = LAPACK.gbtrf!(B.kl, B.ku, B.n, AB)
    LAPACK.gbtrs!('T', B.kl, B.ku, B.n, AB, ipiv, E)
    return transpose(E) * Lp
end

"Solution rows `rows` (original numbering) from the output of bandedSolve!."
bandedRows(B::BandedSystem, X, rows) = X[B.iperm[rows], :]

"Max relative difference between the banded and the sparse-LU solutions for a few (ω, l)."
function bandedSelfCheck(sys, q, L; R, ωs=(0.01, 0.1, 0.3), ls=(0, 1, 50, 300), ωI=1e-3)
    B = BandedSystem(sys, q)
    ws = bandedWorkspace(B, size(L, 2))
    err = 0.0
    for ω in ωs, l in ls
        Ωc = (ω - im * ωI) * R
        Xref = lu(anelasticOperator(sys, q, Ωc, ω, l)) \ L
        X = bandedSolve!(ws, B, _operatorCoefficients(q, Ωc, ω, l), L)
        Xb = X[B.iperm, :]
        err = max(err, maximum(abs, Xb .- Xref) / maximum(abs, Xref))
        rows = [1, B.n ÷ 2, B.n]
        wsR = (AB=ws.AB, rhs=zeros(ComplexF64, B.n, length(rows)))
        G = bandedRowsSolve!(wsR, B, _operatorCoefficients(q, Ωc, ω, l), L[B.perm, :], B.iperm[rows])
        err = max(err, maximum(abs, G .- Xref[rows, :]) / maximum(abs, Xref[rows, :]))
    end
    return (err=err, n=B.n, kl=B.kl, ku=B.ku)
end
