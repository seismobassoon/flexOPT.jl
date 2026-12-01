# src/numSolvers/stencilOperator.jl -- fast sparse matrix-vector products for time marching
# (Claude-authored, Nov. 2026; included in module flexOPT after operatorCache.jl)
#
# Performance step 2 of the time-marching runs. Every time step of the 3-D runs does
# ~20 products A*x (BiCGStab) and one L*u_known; Julia's mul! on a SparseMatrixCSC is
# single-threaded and cannot be threaded without atomics (scatter by columns).
#
#   2a  ThreadedCSR      rows stored contiguously (CSR), multithreaded gather. Any matrix.
#   2b  StencilOperator  rows that are a (2s+1)^N stencil (27 or 125 points in 3-D, 9 or 25
#                        in 2-D) store only their coefficients, (equation, offset, block,
#                        point), no column indices; other rows (cut cells, extension rows,
#                        pins, ...) fall back to a CSR part.
#
# BIT-IDENTITY with mul!(y, A::SparseMatrixCSC, x, α, β). SparseArrays does
#     y .= β*y (or 0 if β == 0);  for col: αx = x[col]*α; y[row] += A[row,col]*αx
# so every y[row] is accumulated in increasing column order, without fma. Both kernels
# below accumulate each row in exactly that order and with exactly those operations, so
# the result is identical bit for bit (up to the sign of an exact zero, when the stencil
# holds a zero coefficient where the sparse matrix has no entry). No @simd/@fastmath/muladd
# here: they would reorder or fuse the sums.
#
# Layouts (as flexOPT): rows r = e + NE*(i-1), point i = rowPoints[i] of the grid;
# columns c = k + Ncp*(b-1), point colPoints[k], block b = (field, time level) of the
# column (A: 3 blocks, L: 6, R: 9 in 3-D elastic). colPoints must be increasing (then the
# column order inside a block is the grid linear order = the stencil offset order).
#
#   op = fastSpMV(A, "stencil"; shape, NE=3, radius=1, rowPoints, colPoints)
#   mul!(y, op, x); mul!(y, op, x, α, β)
# kind = "csc" returns A itself; ENV FLEXOPT_SPMV=csc|csr|stencil is read by spmvKind()
# (default csr since 1 Dec. 2026: bit-identical to csc on flat3D and oblique10 runs, ~5x per product).

using SparseArrays, LinearAlgebra

# ------------------------------------------------------------------ 2a: threaded CSR

struct ThreadedCSR{Ti<:Integer}
    m::Int
    n::Int
    rowptr::Vector{Ti}
    colval::Vector{Ti}
    nzval::Vector{Float64}
end

function ThreadedCSR(A::SparseMatrixCSC)
    At = copy(transpose(A))                      # columns of At = rows of A, sorted
    Ti = (nnz(A) < typemax(Int32) && size(A, 2) < typemax(Int32)) ? Int32 : Int
    ThreadedCSR{Ti}(size(A, 1), size(A, 2), Vector{Ti}(At.colptr), Vector{Ti}(rowvals(At)),
        Vector{Float64}(nonzeros(At)))
end

Base.size(M::ThreadedCSR) = (M.m, M.n)
Base.size(M::ThreadedCSR, d::Integer) = d == 1 ? M.m : d == 2 ? M.n : 1
SparseArrays.nnz(M::ThreadedCSR) = length(M.nzval)

@inline _rowinit(y, r, β) = iszero(β) ? zero(eltype(y)) : (isone(β) ? y[r] : y[r] * β)

"Rows t ∈ ts of M, written to y[rowmap[t]] (rowmap = nothing: y[t])."
function _csr_rows!(y, M::ThreadedCSR, x, α, β, ts, rowmap)
    rp, cv, nz = M.rowptr, M.colval, M.nzval
    @inbounds for t in ts
        r = rowmap === nothing ? t : Int(rowmap[t])
        acc = _rowinit(y, r, β)
        for k in rp[t]:(rp[t+1]-1)
            acc += nz[k] * (x[cv[k]] * α)
        end
        y[r] = acc
    end
    y
end

_chunks(n, per=4) = (c = max(1, min(n, per * Threads.nthreads()));
    [((j - 1) * n ÷ c + 1):(j * n ÷ c) for j in 1:c])

function _csr_threaded!(y, M::ThreadedCSR, x, α, β, rowmap=nothing)
    ch = _chunks(M.m)
    Threads.@threads :static for j in eachindex(ch)
        _csr_rows!(y, M, x, α, β, ch[j], rowmap)
    end
    y
end

function LinearAlgebra.mul!(y::AbstractVector, M::ThreadedCSR, x::AbstractVector, α::Number, β::Number)
    length(y) == M.m && length(x) == M.n || throw(DimensionMismatch("ThreadedCSR $(size(M)) × $(length(x)) → $(length(y))"))
    _csr_threaded!(y, M, x, α, β)
end
LinearAlgebra.mul!(y::AbstractVector, M::ThreadedCSR, x::AbstractVector) = mul!(y, M, x, true, false)

# ------------------------------------------------------------------ 2b: stencil

struct StencilOperator{N}
    m::Int
    n::Int
    shape::NTuple{N,Int}
    radius::Int
    NE::Int                      # equations (rows) per point
    NB::Int                      # column blocks
    Ncp::Int                     # column points per block
    rowPoints::Vector{Int}       # grid linear index of row point i
    fullToCol::Vector{Int32}     # grid linear index -> k (0: no column)
    offsets::Vector{NTuple{N,Int}}   # in grid linear order
    regular::Vector{Int32}       # row points using the stencil
    coeffs::Array{Float64,4}     # (equation, offset, block, regular point)
    irregularRows::Vector{Int32} # rows computed from `irregular`
    irregular::ThreadedCSR
end

Base.size(S::StencilOperator) = (S.m, S.n)
Base.size(S::StencilOperator, d::Integer) = d == 1 ? S.m : d == 2 ? S.n : 1
nRegularPoints(S::StencilOperator) = length(S.regular)
nIrregularRows(S::StencilOperator) = length(S.irregularRows)

stencilOffsets(N, s) = vec([Tuple(I) for I in CartesianIndices(ntuple(_ -> -s:s, N))])

"""
    StencilOperator(A, shape; NE, radius=1, rowPoints=1:prod(shape), colPoints=1:prod(shape))

Split A (layout in the file header) into stencil rows and CSR rows. A row point is a
stencil point if all its NE rows only read columns within `radius` of it.
"""
function StencilOperator(A::SparseMatrixCSC, shape::NTuple{N,Int}; NE::Integer, radius::Integer=1,
        rowPoints=1:prod(shape), colPoints=1:prod(shape)) where {N}
    rowPoints = collect(Int, rowPoints); colPoints = collect(Int, colPoints)
    issorted(colPoints) || throw(ArgumentError("colPoints must be increasing"))
    Nrp, Ncp = length(rowPoints), length(colPoints)
    size(A, 1) == NE * Nrp || throw(DimensionMismatch("rows $(size(A, 1)) ≠ NE·length(rowPoints) = $(NE * Nrp)"))
    size(A, 2) % Ncp == 0 || throw(DimensionMismatch("columns $(size(A, 2)) not a multiple of length(colPoints) = $Ncp"))
    NB = size(A, 2) ÷ Ncp
    s = Int(radius); w = 2s + 1
    offsets = stencilOffsets(N, s); noff = length(offsets)
    CI = CartesianIndices(shape)
    fullToCol = zeros(Int32, prod(shape)); fullToCol[colPoints] .= 1:Ncp
    C = ThreadedCSR(A)

    # pass 1: which row points are stencil points
    isRegular = fill(true, Nrp)                  # Vector{Bool}: written by several threads
    Threads.@threads :static for i in 1:Nrp
        Ip = CI[rowPoints[i]]
        @inbounds for e in 1:NE, k in C.rowptr[e+NE*(i-1)]:(C.rowptr[e+NE*(i-1)+1]-1)
            q = colPoints[(Int(C.colval[k]) - 1) % Ncp + 1]
            d = Tuple(CI[q]) .- Tuple(Ip)
            if any(abs.(d) .> s)
                isRegular[i] = false
                break
            end
        end
    end
    regular = Int32.(findall(isRegular))
    # pass 2: coefficients of the stencil points (zero where A has no entry)
    coeffs = zeros(NE, noff, NB, length(regular))
    Threads.@threads :static for j in eachindex(regular)
        i = Int(regular[j]); Ip = CI[rowPoints[i]]
        @inbounds for e in 1:NE, k in C.rowptr[e+NE*(i-1)]:(C.rowptr[e+NE*(i-1)+1]-1)
            c = Int(C.colval[k]); b = (c - 1) ÷ Ncp + 1
            d = Tuple(CI[colPoints[(c-1)%Ncp+1]]) .- Tuple(Ip)
            o = 1; st = 1
            for n in 1:N
                o += (d[n] + s) * st; st *= w
            end
            coeffs[e, o, b, j] = C.nzval[k]
        end
    end
    irrRows = Int32[e + NE * (i - 1) for i in findall(.!isRegular) for e in 1:NE]
    irr = ThreadedCSR(A[irrRows, :])
    StencilOperator{N}(size(A, 1), size(A, 2), shape, s, NE, NB, Ncp, rowPoints, fullToCol,
        offsets, regular, coeffs, irrRows, irr)
end

# acc[e] += c[e]*xa for the NE rows of one point. Separate functions: a closure over a
# variable that is reassigned in the loop (acc) would be boxed (allocation per term).
@inline _accumulate(acc::NTuple{NE,T}, coeffs, o, b, j, xa) where {NE,T} =
    ntuple(e -> (@inbounds acc[e] + coeffs[e, o, b, j] * xa), Val(NE))
@inline _initrows(y, r0, β, ::Val{NE}) where {NE} = ntuple(e -> (@inbounds _rowinit(y, r0 + e, β)), Val(NE))

# The NE rows of a point read the same x: they are advanced together, one accumulator per
# row. Each accumulator still sees exactly the operations and order of its own row
# (bit-identical), but the NE add chains are independent and x is read once.
function _stencil_points!(y, S::StencilOperator{N}, x, α, β, js, nbr, ::Val{NE}) where {N,NE}
    CI = CartesianIndices(S.shape); LI = LinearIndices(S.shape)
    noff, NB, Ncp = length(S.offsets), S.NB, S.Ncp
    coeffs, f2c = S.coeffs, S.fullToCol
    @inbounds for j in js
        i = Int(S.regular[j]); Ip = Tuple(CI[S.rowPoints[i]])
        for o in 1:noff                                    # neighbours, grid linear order
            q = Ip .+ S.offsets[o]
            inside = true
            for n in 1:N
                (1 <= q[n] <= S.shape[n]) || (inside = false)
            end
            nbr[o] = inside ? Int(f2c[LI[q...]]) : 0
        end
        r0 = NE * (i - 1)
        acc = _initrows(y, r0, β, Val(NE))
        for b in 1:NB                                      # = increasing column order
            base = Ncp * (b - 1)
            for o in 1:noff
                k = nbr[o]
                k == 0 && continue
                xa = x[base+k] * α
                acc = _accumulate(acc, coeffs, o, b, j, xa)
            end
        end
        for e in 1:NE
            y[r0+e] = acc[e]
        end
    end
    y
end

function LinearAlgebra.mul!(y::AbstractVector, S::StencilOperator, x::AbstractVector, α::Number, β::Number)
    length(y) == S.m && length(x) == S.n || throw(DimensionMismatch("StencilOperator $(size(S)) × $(length(x)) → $(length(y))"))
    ch = _chunks(length(S.regular))
    noff = length(S.offsets)
    Threads.@threads :static for j in eachindex(ch)
        _stencil_points!(y, S, x, α, β, ch[j], Vector{Int}(undef, noff), Val(S.NE))
    end
    isempty(S.irregularRows) || _csr_threaded!(y, S.irregular, x, α, β, S.irregularRows)
    y
end
LinearAlgebra.mul!(y::AbstractVector, S::StencilOperator, x::AbstractVector) = mul!(y, S, x, true, false)

# ------------------------------------------------------------------ selection

"Kernel requested by ENV FLEXOPT_SPMV (csc | csr | stencil), default csr (bit-identical to csc, threaded)."
spmvKind() = lowercase(get(ENV, "FLEXOPT_SPMV", "csr"))

"""
    fastSpMV(A, kind=spmvKind(); shape, NE, radius=1, rowPoints, colPoints)

`csc`: A itself; `csr`: ThreadedCSR(A); `stencil`: StencilOperator (needs shape, NE).
"""
function fastSpMV(A::SparseMatrixCSC, kind::AbstractString=spmvKind(); shape=nothing, NE=nothing, kwargs...)
    kind == "csc" && return A
    kind == "csr" && return ThreadedCSR(A)
    if kind == "stencil"
        (shape === nothing || NE === nothing) && throw(ArgumentError("stencil kernel needs shape and NE"))
        return StencilOperator(A, Tuple(shape); NE=NE, kwargs...)
    end
    throw(ArgumentError("unknown sparse product kernel '$kind' (csc | csr | stencil)"))
end
