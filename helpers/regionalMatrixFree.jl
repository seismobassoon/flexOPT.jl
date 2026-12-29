# helpers/regionalMatrixFree.jl -- Claude-authored, December 2026 (src/ is not modified)
#
# Matrix-free form of helpers/regionalAnisotropy.jl: regions with a fixed symmetry axis each, variable ρ, A, C, F, L, N,
# anisotropic Nitsche interfaces, cut free surface, elastic or viscoelastic. Asked by N. Fuji, 28 Dec 2026, for Caroline.
# Starts from the prototype dev/matrixFree3D/hetero (parity basis, generated row, extrapolated start), which had no interface.
#
#   S = Xᵀ K X.   K: inside a region, a generated kernel, nothing stored but the 6 (elastic) or 11 constants of the node;
#                 near a surface, rows stored as 3×3 blocks.   X: identity on the own nodes, 3×3 blocks for the continued ones.
#
# Fluid regions (water, liquid core): φ is component 1; written with L = 1/ρ, F = -1/ρ and an inertia 1/κ the generated row serves
# them too; components 2 and 3 do not exist there and are kept at 0. The fluid-solid coupling sits in the stored rows.
#
# One list of slots holds a field: the nodes of the padded grid, then the continued nodes (region, node). Per time step, with
# K₋ = K₊ and an inertia (1, -2, 1) (true to round-off for these kernels), from x0 = 2uⁿ - uⁿ⁻¹:
#   (M + K₊) δ = f - Ks uⁿ,  uⁿ⁺¹ = x0 + δ,  Ks = K₋ + K₀ + K₊        solved by BiCGStab.
# Viscoelastic: D^l = y_l D (D: five constants per node, y_l: the same everywhere). The second difference of the memory
# is multiplied by Ks/12 instead of K₊ (they differ by 6e-4). The memory of the continuation is taken to second order in D.

module RegionalMatrixFree

using KernelAbstractions, LinearAlgebra, StaticArrays, Printf
using ..RegionalAnisotropy
import ..RegionalAnisotropy as RA
const KA = KernelAbstractions
const V6 = RA.V6

export TIConstants, fluidConstants, matrixFreeOperator, applyS!, matrixFreeMarch, toDevice, toOwn, bytesOf

# ------------------------------------------------------------------ medium

"The stiffness of a fixed axis, computed when it is read: a 3-D array of 6×6 tensors from arrays (or numbers) A, C, F, L, N."
struct TITensor{P} <: AbstractArray{RA.M6,3}
    shape::NTuple{3,Int}; T::Vector{RA.M6}; p::P; scale::Float64
end
Base.size(a::TITensor) = a.shape
@inline at(a::Number, I) = Float64(a)
@inline at(a, I) = Float64(a[I])
Base.@propagate_inbounds Base.getindex(a::TITensor, i::Int, j::Int, k::Int) = (I = CartesianIndex(i, j, k);
    a.scale * (a.T[1] * at(a.p[1], I) + a.T[2] * at(a.p[2], I) + a.T[3] * at(a.p[3], I) + a.T[4] * at(a.p[4], I) + a.T[5] * at(a.p[5], I)))

"""
    TIConstants(axis; A, C, F, L, N, ρ, D=nothing)

Region with a fixed axis. Every constant is a number or an array over the grid (any AbstractArray). `D` = (A=, C=, F=, L=, N=):
relaxation constants, D^l = y_l D.
"""
struct TIConstants; axis::NTuple{3,Float64}; p::Any; ρ::Any; d::Any; fluid::Bool; end
TIConstants(axis; A, C, F, L, N, ρ, D=nothing) = TIConstants(Tuple(Float64.(axis)), (A, C, F, L, N), ρ, D === nothing ? nothing : (D.A, D.C, D.F, D.L, D.N), false)
"Fluid of bulk modulus κ (× (Δt/h)², as the moduli) and density ρ, numbers or arrays: see `fluidRegion`."
fluidConstants(; κ, ρ) = (b = 1 ./ ρ; TIConstants((0.0, 0.0, 1.0), (b, b, -b, b, b), 1 ./ κ, ntuple(_ -> 0.0, 5), true))
struct Uniform <: AbstractArray{Float64,3}; shape::NTuple{3,Int}; v::Float64; end
Base.size(a::Uniform) = a.shape
Base.getindex(a::Uniform, ::Int, ::Int, ::Int) = a.v
"The region as helpers/regionalAnisotropy.jl wants it, without storing the tensors."
function lazyRegion(shape, r::TIConstants, y)
    T = tiMatrix(r.axis); d = r.d === nothing ? r.p : r.d
    Region(TITensor(shape, T, r.p, 1.0), [TITensor(shape, T, d, yl) for yl in y], r.ρ isa Number ? Uniform(shape, r.ρ) : r.ρ, r.fluid)
end

# ------------------------------------------------------------------ generated row of a node inside its region

"1-D parity basis: u(0), u(+j)+u(-j), u(+j)-u(-j)."
function parityBasis(n)
    h = (n - 1) ÷ 2; B = zeros(n, n); B[1, h+1] = 1
    for j in 1:h; B[2j, h+1+j] = B[2j, h+1-j] = B[2j+1, h+1+j] = 1; B[2j+1, h+1-j] = -1; end
    B
end
kron3(A) = kron(A, A, A)

function parityCode!(ex, names, n)
    cur = reshape(copy(names), n, n, n); h = (n - 1) ÷ 2
    for d in 1:3
        new = similar(cur)
        for I in CartesianIndices(ntuple(k -> k == d ? 1 : n, 3))
            node(j) = CartesianIndex(ntuple(k -> k == d ? j : I[k], 3))
            new[node(1)] = cur[node(h+1)]
            for j in 1:h
                a, b = cur[node(h+1+j)], cur[node(h+1-j)]; s, t = gensym(:s), gensym(:d)
                push!(ex, :($s = $a + $b), :($t = $a - $b)); new[node(2j)] = s; new[node(2j+1)] = t
            end
        end
        cur = new
    end
    vec(cur)
end
sumCode(terms, T) = isempty(terms) ? :(zero($T)) : foldl((e, (w, x)) -> :(muladd($(T(w)), $x, $e)), terms[2:end]; init=:($(T(terms[1][1])) * $(terms[1][2])))

const _count = Ref(0)
"""
    rowFunction(G, M, off, T; degree) -> f(u, m, tab, r, p, nx, nxy) -> (y₁, y₂, y₃)

Straight-line code of row_e = Σ_jl Σ_μ c_ejfl(μ) G_jl[μ, q] u_f(q) + Σ_μ ρ(μ) M[μ, q] u_e(q), c = Σ_v tab[:, v, r] m_v.
`degree=-1`: every nodal value of the material; d ≥ 0: its local Taylor polynomial of total degree d (cheaper).
"""
function rowFunction(G, M, n, ::Type{T}; degree=-1, ms=6, tol=T == Float32 ? 1e-8 : 1e-13) where {T}
    ns = n^3; h = (n - 1) ÷ 2; Bi = inv(kron3(parityBasis(n)))
    if degree < 0
        Mb = kron3(parityBasis(n)); kept = collect(1:ns)
    else
        Mb = inv(kron3([Float64(x)^k for x in -h:h, k in 0:n-1]))
        kept = findall(<=(degree), vec([i + j + k for i in 0:n-1, j in 0:n-1, k in 0:n-1]))
    end
    hat(g) = (z = inv(Mb)' * g * Bi; z[abs.(z).<tol*maximum(abs, z)] .= 0; z)
    Gh = [hat(G[j, l]) for j in 1:3, l in 1:3]; Mh = M === nothing ? nothing : hat(M)
    offs = vec([(i, j, k) for i in -h:h, j in -h:h, k in -h:h]); ex = Expr[]
    push!(ex, :(p0 = Int32(3) * (p - Int32(1))), :(q0 = $(Int32(ms)) * (p - Int32(1))))
    place(o) = :($(Int32(o[1])) + $(Int32(o[2])) * nx + $(Int32(o[3])) * nxy)
    uh = Matrix{Any}(undef, ns, 3)
    for f in 1:3
        nm = Any[gensym(:u) for _ in 1:ns]
        for q in 1:ns; push!(ex, :($(nm[q]) = u[p0+Int32(3)*$(place(offs[q]))+$(Int32(f))])); end
        uh[:, f] = parityCode!(ex, nm, n)
    end
    vs = M === nothing ? (1:5) : (1:6); mh = Matrix{Any}(undef, ns, 6)
    for v in vs
        nm = Any[gensym(:m) for _ in 1:ns]
        need = degree < 0 ? (1:ns) : [q for q in 1:ns if any(a -> abs(Mb[a, q]) > 1e-12, kept)]
        for q in need; push!(ex, :($(nm[q]) = m[q0+$(Int32(ms))*$(place(offs[q]))+$(Int32(v))])); end
        if degree < 0; mh[:, v] = parityCode!(ex, nm, n)
        else
            for a in kept
                mh[a, v] = gensym(:M); push!(ex, :($(mh[a, v]) = $(sumCode([(Mb[a, q], nm[q]) for q in need if abs(Mb[a, q]) > 1e-12], T))))
            end
        end
    end
    pairs_ = [(a, b) for b in 1:6 for a in 1:b]; id = Dict((a, b) => i for (i, (a, b)) in enumerate(pairs_)); nnz_ = 0
    tb = [gensym(:t) for _ in 1:21, _ in 1:5]
    push!(ex, :(t0 = Int32(105) * (r - Int32(1))))
    for v in 1:5, i in 1:21; push!(ex, :($(tb[i, v]) = tab[t0+$(Int32(i + 21(v - 1)))])); end
    push!(ex, :(y1 = zero($T)), :(y2 = zero($T)), :(y3 = zero($T))); y = (:y1, :y2, :y3)
    for a in kept
        s = Dict{Tuple{Int,Int},Symbol}()                       # (j, Voigt index of the pair l, f)
        for j in 1:3, v in 1:6
            terms = [(Gh[j, l][a, b], uh[b, f]) for l in 1:3 for f in 1:3 if V6[f, l] == v for b in 1:ns if Gh[j, l][a, b] != 0]
            isempty(terms) && continue
            nnz_ += length(terms); s[(j, v)] = gensym(:e); push!(ex, :($(s[(j, v)]) = $(sumCode(terms, T))))
        end
        c = Dict{Int,Symbol}()
        for e in 1:3, ((j, v), name) in sort!(collect(s); by=first)
            i = id[minmax(V6[e, j], v)]
            if !haskey(c, i)
                c[i] = gensym(:c)
                push!(ex, :($(c[i]) = $(foldl((z, w) -> :(muladd($(tb[i, w]), $(mh[a, w]), $z)), 2:5; init=:($(tb[i, 1]) * $(mh[a, 1]))))))
            end
            push!(ex, :($(y[e]) = muladd($(c[i]), $name, $(y[e]))))
        end
        Mh === nothing && continue
        for e in 1:3
            terms = [(Mh[a, b], uh[b, e]) for b in 1:ns if Mh[a, b] != 0]; isempty(terms) && continue
            nnz_ += length(terms); push!(ex, :($(y[e]) = muladd($(mh[a, 6]), $(sumCode(terms, T)), $(y[e]))))
        end
    end
    name = Symbol("row_", _count[] += 1)
    @eval @inline function $name(u, m, tab, r::Int32, p::Int32, nx::Int32, nxy::Int32)
        @inbounds begin; $(ex...); end
        (y1, y2, y3)
    end
    return Base.invokelatest(getfield, @__MODULE__, name), nnz_
end

# ------------------------------------------------------------------ kernels of the device

const BAND = 0x80                                     # code of a node: 0 imposed or void, s region (generated row), BAND stored row

@kernel function k_volume!(y, @Const(u), @Const(m), @Const(tab), @Const(code), f::F, h::Int32, nx::Int32, nxy::Int32) where {F}
    i, j, k = @index(Global, NTuple)
    p = Int32(i) + h + (Int32(j) + h - Int32(1)) * nx + (Int32(k) + h - Int32(1)) * nxy; q = Int32(3) * (p - Int32(1)); T = eltype(y)
    c = @inbounds code[p]
    if c == 0x00 || c == BAND
        @inbounds begin; y[q+Int32(1)] = zero(T); y[q+Int32(2)] = zero(T); y[q+Int32(3)] = zero(T); end
    else
        a1, a2, a3 = f(u, m, tab, Int32(c), p, nx, nxy)
        @inbounds begin; y[q+Int32(1)] = a1; y[q+Int32(2)] = a2; y[q+Int32(3)] = a3; end
    end
end
"y[row] = Σ B x[col] (3×3 blocks); `add`: y += ."
@kernel function k_blocks!(y, @Const(x), @Const(B), @Const(row), @Const(ptr), @Const(col), add::Bool)
    i = @index(Global); T = eltype(y); a1 = zero(T); a2 = zero(T); a3 = zero(T)
    @inbounds for b in ptr[i]:ptr[i+1]-Int32(1)
        c = Int32(3) * (col[b] - Int32(1)); z = Int32(9) * (b - Int32(1)); x1 = x[c+Int32(1)]; x2 = x[c+Int32(2)]; x3 = x[c+Int32(3)]
        a1 += B[z+Int32(1)] * x1 + B[z+Int32(4)] * x2 + B[z+Int32(7)] * x3
        a2 += B[z+Int32(2)] * x1 + B[z+Int32(5)] * x2 + B[z+Int32(8)] * x3
        a3 += B[z+Int32(3)] * x1 + B[z+Int32(6)] * x2 + B[z+Int32(9)] * x3
    end
    @inbounds begin
        q = Int32(3) * (row[i] - Int32(1))
        if add; y[q+Int32(1)] += a1; y[q+Int32(2)] += a2; y[q+Int32(3)] += a3
        else; y[q+Int32(1)] = a1; y[q+Int32(2)] = a2; y[q+Int32(3)] = a3; end
    end
end
"y[node] += Σ Bᵀ y[continued node]; `pos`: where the block lies in B."
@kernel function k_back!(y, @Const(B), @Const(node), @Const(ptr), @Const(ghost), @Const(pos))
    i = @index(Global); T = eltype(y); a1 = zero(T); a2 = zero(T); a3 = zero(T)
    @inbounds for b in ptr[i]:ptr[i+1]-Int32(1)
        c = Int32(3) * (ghost[b] - Int32(1)); z = Int32(9) * (pos[b] - Int32(1)); x1 = y[c+Int32(1)]; x2 = y[c+Int32(2)]; x3 = y[c+Int32(3)]
        a1 += B[z+Int32(1)] * x1 + B[z+Int32(2)] * x2 + B[z+Int32(3)] * x3
        a2 += B[z+Int32(4)] * x1 + B[z+Int32(5)] * x2 + B[z+Int32(6)] * x3
        a3 += B[z+Int32(7)] * x1 + B[z+Int32(8)] * x2 + B[z+Int32(9)] * x3
    end
    @inbounds begin; q = Int32(3) * (node[i] - Int32(1)); y[q+Int32(1)] += a1; y[q+Int32(2)] += a2; y[q+Int32(3)] += a3; end
end

# ------------------------------------------------------------------ operator

struct MFOperator{B,T,VT,VI,VC,FA,FS,FD}
    backend::B; T::Type{T}; sys::RA.System; n::NTuple{3,Int}; h::Int; N::NTuple{3,Int}; nG::Int
    fA::FA; fS::FS; fD::FD; tab::VT; m::VT; md::Union{Nothing,VT}; code::VC; free::VT
    row::VI; ptr::VI; col::VI; KA::VT; KS::VT; KD::Union{Nothing,VT}            # stored rows
    grow::VI; gptr::VI; gcol::VI; E::VT; F::Union{Nothing,VT}                    # continued nodes
    tnode::VI; tptr::VI; tghost::VI; tpos::VI                                    # the same blocks by grid node
    α::Vector{Float64}; β::Vector{Float64}; y::Vector{Float64}; prec::VT; wet::VI; force::Vector{Matrix{Float64}}
end
"All the vectors of the list, one after the other (`reduce(vcat, ...; init)` copies them again and again)."
function joined(out::Vector, list); sizehint!(out, sum(length, list; init=0)); for v in list; append!(out, v); end; return out; end
slotsOf(op) = prod(op.N) + op.nG
slot(op, I) = LinearIndices(op.N)[I+CartesianIndex(op.h, op.h, op.h)]
bytesOf(op) = (medium=sum(x -> x === nothing ? 0 : sizeof(x), (op.m, op.md, op.code, op.free, op.prec)),
    rows=sum(x -> x === nothing ? 0 : sizeof(x), (op.row, op.ptr, op.col, op.KA, op.KS, op.KD)),
    continuation=sum(x -> x === nothing ? 0 : sizeof(x), (op.grow, op.gptr, op.gcol, op.E, op.F, op.tnode, op.tptr, op.tghost, op.tpos)))

"""
    matrixFreeOperator(kernels, regions::Vector{TIConstants}, surfaces, rates, y; imposed, backend, T, degree)

`regions`, `surfaces`, `imposed` as in `regionalSystem`; `y[l]`: weights of the mechanisms (D^l = y_l D). `degree`: see `rowFunction`.
The continuation reads the nodes within 2.5 (3.5 in `regionalSystem`): same accuracy, blocks three times smaller.
"""
function matrixFreeOperator(k, regions, surfaces, rates=Float64[], y=ones(length(rates)); shape, imposed=nothing, backend=KA.CPU(), T=Float64, degree=-1,
        opt=RA.Options(radius=2.5), modulus=nothing, band=(ω=nothing,), verbose=true)
    k.dim == 3 || throw(ArgumentError("3-D only")); L = length(rates); visco = L > 0; n = Tuple(shape); np = round(Int, cbrt(length(k.off))); h = (np - 1) ÷ 2; N = n .+ 2h
    t0 = time(); c3 = visco ? secondOrder(rates, y, band.ω) : nothing
    lazy = [lazyRegion(n, r, y[1:L]) for r in regions]
    sys = regionalSystem(k, lazy, surfaces, rates; opt, imposed, modulus, volume=false, verbose,
        digest=g -> continuationBlocks(g, y, c3, visco, T)); t1 = time()
    α, β = sys.α, sys.β; by = visco ? sum(β .* y) : 0.0
    pad = CartesianIndex(h, h, h); LP = LinearIndices(N); NP = prod(N); owner = sys.owner; CI = CartesianIndices(n)
    isFree(I) = owner[I] != 0 && (imposed === nothing || !imposed[I])
    # materials: instantaneous part C - Σ β_l D^l, and D
    m = zeros(T, 6, N...); md = visco ? zeros(T, 5, N...) : nothing; code = zeros(UInt8, N); free = zeros(T, N)
    Threads.@threads for J in CartesianIndices(N)
        I = CartesianIndex(clamp.(Tuple(J - pad), 1, n)); s = owner[I]; s == 0 && continue; r = regions[s]
        for v in 1:5
            d = visco ? at(r.d[v], I) : 0.0; m[v, J] = at(r.p[v], I) - by * d; visco && (md[v, J] = d)
        end
        m[6, J] = at(r.ρ, I)
        J - pad == I && isFree(I) && (code[J] = s; free[J] = 1)
    end
    tab = zeros(T, 21, 5, length(regions))
    for (s, r) in enumerate(regions), (v, M) in enumerate(tiMatrix(r.axis)), (i, (a, b)) in enumerate([(a, b) for b in 1:6 for a in 1:b]); tab[i, v, s] = M[a, b]; end
    # generated rows
    ns = length(k.off); at3(g, t) = reshape(g, ns, ns, 3)[:, :, t]; summed(g) = dropdims(sum(reshape(g, ns, ns, 3); dims=3); dims=3)
    fA, _ = rowFunction([at3(g, 3) for g in k.full.G], at3(k.full.M, 3), np, T; degree)
    Gs = [summed(g) for g in k.full.G]; fS, nnzS = rowFunction(Gs, nothing, np, T; degree)
    fD = visco ? rowFunction(Gs, nothing, np, T; degree, ms=5)[1] : nothing
    # continued nodes
    ids = Dict{Tuple{Int,CartesianIndex{3}},Int32}((s, J) => NP + q for (q, (s, J, _)) in enumerate(sys.ghosts)); nG = length(sys.ghosts)
    slotOf(s, J) = owner[J] == s ? Int32(LP[J+pad]) : ids[(s, J)]
    ghosts = [g[3] for g in sys.ghosts]
    gptr = Int32.(cumsum([1; [length(g[1]) for g in ghosts]])); gcol = Int32[LP[J+pad] for g in ghosts for J in g[1]]
    E = joined(T[], [g[2] for g in ghosts]); F = visco ? joined(T[], [g[3] for g in ghosts]) : nothing
    grow = Int32.(NP .+ (1:nG))
    order = [b for b in sortperm(gcol; alg=MergeSort) if free[gcol[b]] != 0]; whose = joined(Int32[], [fill(Int32(NP + q), length(g[1])) for (q, g) in enumerate(ghosts)])
    starts = [i for i in eachindex(order) if i == 1 || gcol[order[i]] != gcol[order[i-1]]]
    tnode = gcol[order[starts]]; tptr = Int32[starts; length(order) + 1]; tghost = whose[order]; tpos = Int32.(order)
    # stored rows
    st = RA.eachRow(sys, [Any[] for _ in 1:Threads.nthreads()]) do st, s, G, vol, bnds
        push!(st, storedRow(sys, s, G, vol, bnds, slotOf, visco, by, y, T))
    end
    rows = reduce(vcat, st); sort!(rows; by=first)
    row = Int32[r[1] for r in rows]; ptr = Int32.(cumsum([1; [length(r[2]) for r in rows]])); col = joined(Int32[], [r[2] for r in rows])
    Ka = joined(T[], [r[3] for r in rows]); Ks = joined(T[], [r[4] for r in rows]); Kd = visco ? joined(T[], [r[5] for r in rows]) : nothing
    keepRow = trues(length(rows)); for (i, r) in enumerate(row); r <= NP && (code[r] == 0 ? (keepRow[i] = false) : (code[r] = BAND)); end
    all(keepRow) || error("stored row of an imposed node")
    # inverse of the lumped inertia
    w = vec(sum(at3(k.full.M, 3); dims=2)); prec = zeros(T, N)
    Threads.@threads for I in CI; isFree(I) || continue
        prec[I+pad] = 1 / (sum(w) * m[6, I+pad]); end
    wet = Int32[LP[I+pad] for I in CI if owner[I] != 0 && regions[owner[I]].fluid]
    dev(v) = v === nothing ? nothing : (a = KA.allocate(backend, eltype(v), length(v)); copyto!(a, vec(v)); a)
    x = map(dev, (tab, m, md, code, free, row, ptr, col, Ka, Ks, Kd, grow, gptr, gcol, E, F, tnode, tptr, tghost, tpos, prec, wet))
    op = MFOperator(backend, T, sys, n, h, N, nG, fA, fS, fD, x[1:20]..., α, β, collect(Float64, y[1:L]), x[21], x[22], [reshape(k.full.f, ns, 3)])
    b = bytesOf(op); verbose && @printf("  matrix-free: %d inner nodes, %d stored rows, %d continued nodes; %d coefficients in the row; medium %.2f, rows %.2f, continuation %.2f GB (surfaces %.0f s, rest %.0f s)\n",
        count(c -> 0 < c < BAND, code), length(rows), nG, nnzS, b.medium / 1e9, b.rows / 1e9, b.continuation / 1e9, t1 - t0, time() - t1)
    return op
end

"(region, node, (nodes, E, F)) of a continued node: value = Σ E u + Σ F z, z = Σ_l y_l (w_l - β_l u)."
function continuationBlocks((s, J, _, c), y, c3, visco, ::Type{T}) where {T}
    np = length(c.pts); E = c.E
    F = E
    if visco                                                   # D^l = y_l D: M_l = y_l M
        M = c.M[1] ./ y[1]; R = c.e * c.Q * M; F = R * c.P + c3 .* (R * c.Q * M * c.P)
    end
    pts = copy(c.pts); own = c.own ? findfirst(==(J), pts) : 0
    own === nothing && (push!(pts, J); own = length(pts))
    block(Z, j) = [j <= np ? Z[f, j+(g-1)*np] : 0.0 for f in 1:3, g in 1:3]
    e = [block(E, j) for j in eachindex(pts)]; own > 0 && (e[own] += I)
    f = visco ? [block(F, j) for j in eachindex(pts)] : e
    return (s, J, (pts, T.(reduce(vcat, vec.(e))), visco ? T.(reduce(vcat, vec.(f))) : T[]))
end
"""
The memory of the conditions on a surface feeds on itself: e (1 - G QM)⁻¹ P, G(ω) = Σ y_l (g_l - β_l). The term in G² is
replaced by c G, c real, by least squares over the band of the mechanisms (or the angular frequencies × Δt `ω`).
"""
function secondOrder(r, y, ω)
    ω === nothing && (ω = exp.(range(log(minimum(r) / 2), log(2maximum(r)), 40)))
    α, β = (1 .- r ./ 2) ./ (1 .+ r ./ 2), (r ./ 2) ./ (1 .+ r ./ 2); lowpass(λ) = β .* (λ + 1) ./ (λ .- α) .- β
    G = [sum(y .* (lowpass(cis(w)))) for w in ω]
    return real(sum(conj.(G) .* G .^ 2)) / sum(abs2, G)
end

"One stored row: (slot, slots of the columns, blocks of K₊ + M, of Ks, of the summed kernel with D)."
function storedRow(sys, s, G, vol, bnds, slotOf, visco, by, y, ::Type{T}) where {T}
    k = sys.kernels; off = k.off; ns = length(off); sh = size(sys.owner); CI = CartesianIndices(sh)
    new() = zeros(3ns, 3, 3); C = [r.C for r in sys.regions]; D = visco ? [r.D[1] for r in sys.regions] : nothing
    c, d = new(), new(); RA.contract!(c, vol.G, C[s], G, off, sh, 1.0); visco && RA.contract!(d, vol.G, D[s], G, off, sh, 1.0)
    m = RA.massRow(vol.M, sys.regions[s].ρ, G, off, sh); for e in 1:3; view(c, :, e, e) .+= m; end
    parts = [(s, c, d)]
    for (i, bnd) in bnds
        RA.surfaceRow!(c, sys, s, G, i, bnd, C, s); visco && RA.surfaceRow!(d, sys, s, G, i, bnd, D, s; inertia=false)
        for r in RA.across(sys, s, i)
            e, f = new(), new(); RA.surfaceRow!(e, sys, s, G, i, bnd, C, r); visco && RA.surfaceRow!(f, sys, s, G, i, bnd, D, r; inertia=false)
            push!(parts, (r, e, f))
        end
    end
    visco && for p in parts; p[3] ./= y[1]; end
    col = Int32[]; a, b, z = T[], T[], T[]
    for (r, c, d) in parts, q in 1:ns
        J = G + off[q]; checkbounds(Bool, CI, J) || continue
        plus = [c[q+2ns, f, e] - by * d[q+2ns, f, e] for e in 1:3, f in 1:3]
        whole = [sum(c[q+t*ns, f, e] - by * d[q+t*ns, f, e] for t in 0:2) for e in 1:3, f in 1:3]
        all(iszero, plus) && all(iszero, whole) && continue
        push!(col, slotOf(r, J)); append!(a, plus); append!(b, whole)
        visco && append!(z, [sum(d[q+t*ns, f, e] for t in 0:2) for e in 1:3, f in 1:3])
    end
    return (slotOf(s, G), col, a, b, z)
end

"y = K x on the slots (the rows of imposed nodes give 0), `which`: :A (K₊ + M), :S (sum over time), :D."
function applyK!(y, op, x, which)
    b = op.backend; h, nx, nxy = Int32(op.h), Int32(op.N[1]), Int32(op.N[1] * op.N[2])
    f, m, B = which === :A ? (op.fA, op.m, op.KA) : which === :S ? (op.fS, op.m, op.KS) : (op.fD, op.md, op.KD)
    launch = k_volume!(b, b isa KA.CPU ? (op.n[1], 1, 1) : (32, 4, 2))
    Base.invokelatest(launch, y, x, m, op.tab, op.code, f, h, nx, nxy; ndrange=op.n)      # the row may have been generated just before
    bandK!(y, op, x, B); return y
end
function bandK!(y, op, x, B; add=false)
    add || op.nG == 0 || fill!(view(y, 3prod(op.N)+1:length(y)), 0)
    length(op.row) > 0 && k_blocks!(op.backend, 64)(y, x, B, op.row, op.ptr, op.col, add; ndrange=length(op.row))
    return y
end
"Fill the continued nodes: x[ghost] = E x (+ F z when z is given)."
continue!(op, x) = (op.nG > 0 && k_blocks!(op.backend, 64)(x, x, op.E, op.grow, op.gptr, op.gcol, false; ndrange=op.nG); x)
memory!(op, x, z) = (op.nG > 0 && k_blocks!(op.backend, 64)(x, z, op.F, op.grow, op.gptr, op.gcol, true; ndrange=op.nG); x)
"y[own] += Eᵀ y[ghost], then the ghosts of y are set to 0."
function back!(op, y)
    length(op.tnode) > 0 && k_back!(op.backend, 64)(y, op.E, op.tnode, op.tptr, op.tghost, op.tpos; ndrange=length(op.tnode))
    op.nG > 0 && fill!(view(y, 3prod(op.N)+1:length(y)), 0)
    length(op.wet) > 0 && k_mask!(op.backend, 256)(y, op.wet; ndrange=length(op.wet))
    return y
end
"Components 2 and 3 of a fluid do not exist."
@kernel function k_mask!(y, @Const(wet)); i = @index(Global); @inbounds begin; q = Int32(3) * (wet[i] - Int32(1)); y[q+Int32(2)] = 0; y[q+Int32(3)] = 0; end; end
"y = Xᵀ K X x. x: its continued nodes are overwritten."
applyS!(y, op, x; which=:A) = (continue!(op, x); applyK!(y, op, x, which); back!(op, y))

"Own unknowns (order of `sys.ownNodes`, component outer) -> slots, and back."
function toDevice(op, v)
    x = zeros(op.T, 3, slotsOf(op)); own = op.sys.ownNodes; CI = CartesianIndices(op.n); Nown = length(own)
    for (q, p) in enumerate(own), f in 1:3; x[f, slot(op, CI[p])] = v[q+(f-1)*Nown]; end
    d = KA.allocate(op.backend, op.T, length(x)); copyto!(d, vec(x)); d
end
function toOwn(op, d)
    x = reshape(Array(d), 3, :); own = op.sys.ownNodes; CI = CartesianIndices(op.n)
    [Float64(x[f, slot(op, CI[p])]) for f in 1:3 for p in own]
end

# ------------------------------------------------------------------ march

@kernel function k_scale!(z, @Const(r), @Const(w)); q = @index(Global); @inbounds z[q] = q <= 3length(w) ? r[q] * w[(q-1)÷3+1] : zero(eltype(z)); end
precondition!(z, op, r) = (k_scale!(op.backend, 256)(z, r, op.prec; ndrange=length(z)); z)

"BiCGStab for Xᵀ(K₊+M)X x = r, x from 0; `r` is overwritten; stops at |M⁻¹ r| ≤ `tol` (absolute; M: lumped inertia, very different in a fluid and in a solid). Returns the number of iterations."
function solve!(x, op, r, w, tol, itmax)
    r̂, p, v, s, t = w; T = op.T; copyto!(r̂, r); fill!(x, 0); fill!(p, 0); fill!(v, 0); ρ = a = ω = 1.0; it = 0
    size_(r) = norm(precondition!(s, op, r)); size_(r) <= tol && return 0
    while it < itmax
        it += 1; ρ1 = Float64(dot(r̂, r)); b = ρ1 / ρ * a / ω; ρ = ρ1
        p .= r .+ T(b) .* (p .- T(ω) .* v)
        precondition!(s, op, p); applyS!(v, op, s); a = ρ / Float64(dot(r̂, v)); x .+= T(a) .* s; r .-= T(a) .* v
        size_(r) <= tol && break
        precondition!(s, op, r); applyS!(t, op, s); ω = Float64(dot(t, r)) / Float64(dot(t, t)); x .+= T(ω) .* s; r .-= T(ω) .* t
        size_(r) <= tol && break
    end
    return it
end

"""
    matrixFreeMarch(op, steps; start, fixed, fixedValues, source, sponge, tol, itmax, each)

Implicit march. `start` = (U⁻, U⁰, w⁰_l): slot arrays, zero by default. `fixedValues(step)`: slot array holding the displacement of the
imposed nodes (0 by default). `source` = (node, direction, values[step, 3 levels]), in the interior of a region. `sponge`: slot array of
factors ≤ 1 on the velocity. `tol`: residual relative to the inertia of the field. `each(step, U)`.
"""
function matrixFreeMarch(op, steps; start=nothing, fixedValues=nothing, source=nothing, sponge=nothing, tol=op.T == Float32 ? 1e-6 : 1e-12, itmax=30, each=nothing)
    T = op.T; b = op.backend; nx = 3slotsOf(op); zero_() = KA.zeros(b, T, nx); L = length(op.y); α, β = T.(op.α), T.(op.β)
    um, u, w = start === nothing ? (zero_(), zero_(), [zero_() for _ in 1:L]) : (copy(start[1]), copy(start[2]), copy.(start[3]))
    r, δ, x0 = zero_(), zero_(), zero_(); z = L > 0 ? zero_() : nothing; work = ntuple(_ -> zero_(), 5); its = Int[]
    # ahead of the waves the field is made of numbers too small for the fast arithmetic of a CPU: take them as 0
    b isa KA.CPU && Threads.@threads :static for _ in 1:Threads.nthreads(); set_zero_subnormals(true); end
    f = source === nothing ? nothing : sourceRows(op, source); peak = 0.0
    for step in 1:steps
        applyK!(r, op, u, :S); r .*= -1
        if L > 0
            fill!(z, 0)                                        # w - β u, plus a twelfth of the second difference of w
            for l in 1:L
                a, c, y = α[l], β[l], T(op.y[l])
                z .+= y .* (w[l] .- c .* u .+ ((w[l] .- c .* (u .+ um)) ./ a .- 2 .* w[l] .+ a .* w[l] .+ c .* (3 .* u .- um)) ./ 12)
            end
            applyK!(work[1], op, z, :D); r .+= work[1]
        end
        x0 .= 2 .* u .- um
        # what the start x0 changes with respect to a plain extrapolation: imposed nodes, memory of the continued nodes
        if fixedValues !== nothing || L > 0
            δ .= x0
            fixedValues === nothing || setFixed!(op, x0, fixedValues(step))
            if L > 0
                fill!(z, 0); for l in 1:L; z .+= T(op.y[l]) .* (α[l] .* w[l] .+ β[l] .* u); end
            end
            continue!(op, x0); L > 0 && memory!(op, x0, z)
            δ .= x0 .- δ
            fixedValues === nothing ? bandK!(r, op, (δ .*= -1; δ), op.KA; add=true) : (applyK!(work[1], op, δ, :A); r .-= work[1])
        end
        back!(op, r)
        f === nothing || addSource!(op, r, f, step)
        peak = max(peak, Float64(norm(u)), Float64(norm(precondition!(work[1], op, r))))
        push!(its, solve!(δ, op, r, work, tol * peak, itmax))
        continue!(op, δ); um .= x0 .+ δ
        sponge === nothing || (um .= u .+ sponge .* (um .- u); continue!(op, um); L > 0 && memory!(op, um, z))
        for l in 1:L; w[l] .= α[l] .* w[l] .+ β[l] .* (u .+ um); end
        um, u = u, um
        each === nothing || each(step, u)
    end
    return (u=u, um=um, w=w, iterations=its)
end
@kernel function k_fixed!(x, @Const(v), @Const(free)); q = @index(Global); @inbounds free[(q-1)÷3+1] == 0 && (x[q] = v[q]); end
setFixed!(op, x, v) = k_fixed!(op.backend, 256)(x, v, op.free; ndrange=3prod(op.N))

function sourceRows(op, s)
    q = Int32[]; V = Matrix{op.T}(undef, 3, 0); code = Array(op.code); k = op.force[1]; off = op.sys.kernels.off
    for (m, o) in enumerate(off)
        G = s.node - o; checkbounds(Bool, CartesianIndices(op.n), G) || continue
        p = slot(op, G); all(iszero, k[m, :]) && continue
        0 < code[p] < BAND || error("the source must be a few nodes away from the surfaces and the imposed nodes")
        for e in (op.sys.regions[op.sys.owner[s.node]].fluid ? (1:1) : (1:3)); push!(q, 3(p - 1) + e); V = hcat(V, op.T.(k[m, :] .* s.direction[e])); end
    end
    dev(v) = (a = KA.allocate(op.backend, eltype(v), size(v)); copyto!(a, v); a)
    return (q=dev(q), V=dev(V), values=s.values)
end
@kernel function k_source!(r, @Const(q), @Const(V), a, b, c); i = @index(Global); @inbounds r[q[i]] += V[1, i] * a + V[2, i] * b + V[3, i] * c; end
addSource!(op, r, f, step) = k_source!(op.backend, 64)(r, f.q, f.V, op.T.(f.values[step, :])...; ndrange=length(f.q))

end
