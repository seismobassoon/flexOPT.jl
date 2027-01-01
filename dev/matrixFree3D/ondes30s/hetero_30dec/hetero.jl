# dev/matrixFree3D/hetero/hetero.jl  (Claude, 22 Dec 2026)
# Matrix-free uncut OPT rows for a material varying in x, y, z. No flexOPT needed: reads
# outputs/tables_<scheme>.jld2 (makeTables.jl), W[q1, v, e, f, q, t], v = ρ, λ, μ.
#
# 1. Parity basis. On each axis the stencil values are replaced by u(0), u(+j)+u(-j), u(+j)-u(-j). The test
#    function is symmetric about the node, so in that basis (for the field AND the material) most
#    coefficients vanish: OPT3 full 729 -> ~125 per (v, e, f).
# 2. The row is generated as straight-line code with literal coefficients (`rowFunction`):
#       degree = -1 : full nodal dependence (variant a); 0, 1, 2: local Taylor polynomial of the material
#       of total degree <= d, coefficients taken from the nodal values by tensor interpolation (variant b).
# 3. Variant c stores the per-node coefficients.
# Layout: fields (3, N) and material (3, N) interleaved, on the grid padded by a halo h = (n-1)/2
# (field 0 in the halo = "points outside the grid dropped"; material clamped).
using KernelAbstractions, JLD2, LinearAlgebra, Printf
const KA = KernelAbstractions
const HDIR = @__DIR__

loadTables(sc) = (d = load(joinpath(HDIR, "outputs", "tables_$sc.jld2")); (W=d["W"], R=d["R"], off=d["off"], n=d["n"]))

"1-D parity basis B (û = B u), n = 3 or 5; parity of each row (0 even, 1 odd)."
function parityBasis(n)
    h = (n - 1) ÷ 2; B = zeros(n, n); B[1, h+1] = 1; par = [0]
    for j in 1:h
        B[2j, h+1+j] = 1; B[2j, h+1-j] = 1; B[2j+1, h+1+j] = 1; B[2j+1, h+1-j] = -1; append!(par, (0, 1))
    end
    B, par
end
kron3(A) = kron(A, A, A)                      # first axis fastest

"""
    sparseRow(W, n; degree) -> (T̂[material basis, v, e, f, field basis], Mb (material functionals, rows), kept)
"""
function sparseRow(W::AbstractArray{Float64,5}, n; degree=-1, tol=1e-12)
    nq = n^3; h = (n - 1) ÷ 2
    B, _ = parityBasis(n); Bi = kron3(inv(B))
    if degree < 0
        Mb = kron3(B); Mi = kron3(inv(B)); kept = 1:nq
    else
        V = [Float64(x)^k for x in -h:h, k in 0:n-1]             # nodal values from monomial coefficients
        Mi = kron3(V); Mb = kron3(inv(V))
        deg = vec([i + j + k for i in 0:n-1, j in 0:n-1, k in 0:n-1]); kept = findall(<=(degree), deg)
    end
    X = reshape(W, nq, :); Y = Mi' * X                            # material basis
    Y = reshape(permutedims(reshape(Y, nq, 27, nq), (3, 1, 2)), nq, :)
    Z = Bi' * Y                                                   # field basis
    T = permutedims(reshape(Z, nq, nq, 3, 3, 3), (2, 3, 4, 5, 1))
    # `tol`, relative to the largest coefficient of each material: OPT5 carries round-off of the Taylor inversion
    for v in 1:3; Tv = @view T[:, v, :, :, :]; Tv[abs.(Tv) .< tol * maximum(abs, Tv)] .= 0; end
    T, Mb, kept
end

"Transform code: names[q] (nq symbols/exprs) -> parity-basis symbols; emits additions in `ex`."
function parityCode!(ex, names, n, tag)
    cur = reshape(copy(names), n, n, n); h = (n - 1) ÷ 2; c = 0
    for d in 1:3
        new = similar(cur)
        for I in CartesianIndices(ntuple(k -> k == d ? 1 : n, 3))
            at(j) = CartesianIndex(ntuple(k -> k == d ? j : I[k], 3))
            new[at(1)] = cur[at(h+1)]
            for j in 1:h
                a, b = cur[at(h+1+j)], cur[at(h+1-j)]
                s = Symbol(tag, "_", c += 1); t = Symbol(tag, "_", c += 1)
                push!(ex, :($s = $a + $b), :($t = $a - $b)); new[at(2j)] = s; new[at(2j+1)] = t
            end
        end
        cur = new
    end
    vec(cur)
end

"2-D parity transform of an n × n plane of names."
function parityCode2!(ex, names, n)
    cur = reshape(copy(names), n, n); h = (n - 1) ÷ 2
    for d in 1:2
        new = similar(cur)
        for r in 1:n
            at(j) = d == 1 ? CartesianIndex(j, r) : CartesianIndex(r, j)
            new[at(1)] = cur[at(h+1)]
            for j in 1:h
                s, t = gensym(:s), gensym(:d); a, b = cur[at(h+1+j)], cur[at(h+1-j)]
                push!(ex, :($s = $a + $b), :($t = $a - $b)); new[at(2j)] = s; new[at(2j+1)] = t
            end
        end
        cur = new
    end
    vec(cur)
end

const _GEN = Ref(0)
"""
    rowFunction(W5, n, T; degree) -> (f, info): f(u, m, p, nx, nxy) -> (a1, a2, a3), straight-line code.
"""
function rowFunction(W5, n, ::Type{T}; degree=-1, tol=(T == Float32 ? 1e-8 : 1e-12), split=(n == 5)) where {T}
    That, Mb, kept = sparseRow(W5, n; degree, tol)
    nq = n^3; h = (n - 1) ÷ 2
    offs = vec([(i, j, k) for i in -h:h, j in -h:h, k in -h:h])
    ex = Expr[]
    push!(ex, :(p0 = Int32(3) * (p - Int32(1))), :(sx = Int32(3) * nx), :(sxy = Int32(3) * nxy))
    addr(o, c) = :(p0 + $(Int32(3 * o[1] + c)) + $(Int32(o[2])) * sx + $(Int32(o[3])) * sxy)
    uh = Matrix{Any}(undef, nq, 3)
    for f in 1:(split ? 0 : 3)
        nm = [Symbol("u$(f)_", q) for q in 1:nq]
        for q in 1:nq; push!(ex, :($(nm[q]) = u[$(addr(offs[q], f))])); end
        uh[:, f] = parityCode!(ex, nm, n, "U$f")
    end
    vs = [v for v in 1:3 if any(!iszero, That[kept, v, :, :, :])]
    mh = Matrix{Any}(undef, nq, 3); reads = 0
    for v in vs
        nm = [Symbol("m$(v)_", q) for q in 1:nq]
        if degree < 0
            for q in 1:nq; push!(ex, :($(nm[q]) = m[$(addr(offs[q], v))])); end
            mh[:, v] = parityCode!(ex, nm, n, "M$v"); reads += nq
        else
            need = [q for q in 1:nq if any(a -> abs(Mb[a, q]) > 1e-12, kept)]; reads += length(need)
            for q in need; push!(ex, :($(nm[q]) = m[$(addr(offs[q], v))])); end
            for a in kept
                s = Symbol("M$(v)c_", a); mh[a, v] = s; e = nothing
                for q in need
                    w = Mb[a, q]; abs(w) > 1e-12 || continue
                    e = e === nothing ? :($(T(w)) * $(nm[q])) : :(muladd($(T(w)), $(nm[q]), $e))
                end
                push!(ex, :($s = $e))
            end
        end
    end
    nnz_ = 0
    # split: one component and one pair of z planes at a time, so that few values are live (125-point stencils
    # otherwise spill the registers of the GPU)
    split && for e in 1:3; push!(ex, :($(Symbol("a", e)) = zero($T))); end
    split && for f in 1:3, j in 0:h
        sums = Matrix{Any}(undef, n * n, j == 0 ? 1 : 2)
        for q in 1:n*n
            i1, i2 = offs[q][1], offs[q][2]
            if j == 0
                x = gensym(:x); push!(ex, :($x = u[$(addr((i1, i2, 0), f))])); sums[q, 1] = x
            else
                x, y, sp, sm = gensym(:x), gensym(:y), gensym(:s), gensym(:d)
                push!(ex, :($x = u[$(addr((i1, i2, j), f))]), :($y = u[$(addr((i1, i2, -j), f))]), :($sp = $x + $y), :($sm = $x - $y))
                sums[q, 1] = sp; sums[q, 2] = sm
            end
        end
        hat = [parityCode2!(ex, sums[:, l], n) for l in axes(sums, 2)]
        for e in 1:3, v in vs, a in kept
            s = nothing
            for l in axes(sums, 2), b2 in 1:n*n
                w = That[a, v, e, f, b2+n*n*(j == 0 ? 0 : 2j - 2 + l)]; w == 0 && continue
                nnz_ += 1
                s = s === nothing ? :($(T(w)) * $(hat[l][b2])) : :(muladd($(T(w)), $(hat[l][b2]), $s))
            end
            s === nothing && continue
            push!(ex, :(tmp = $s), :($(Symbol("a", e)) = muladd($(mh[a, v]), tmp, $(Symbol("a", e)))))
        end
    end
    for e in 1:(split ? 0 : 3)
        push!(ex, :($(Symbol("a", e)) = zero($T)))
        for v in vs, a in kept
            s = nothing
            for f in 1:3, b in 1:nq
                w = That[a, v, e, f, b]; w == 0 && continue
                nnz_ += 1
                s = s === nothing ? :($(T(w)) * $(uh[b, f])) : :(muladd($(T(w)), $(uh[b, f]), $s))
            end
            s === nothing && continue
            push!(ex, :(tmp = $s), :($(Symbol("a", e)) = muladd($(mh[a, v]), tmp, $(Symbol("a", e)))))
        end
    end
    name = Symbol("row_", _GEN[] += 1)
    @eval @inline function $name(u, m, p::Int32, nx::Int32, nxy::Int32)
        @inbounds begin; $(ex...); end
        (a1, a2, a3)
    end
    Base.invokelatest(getfield, @__MODULE__, name), (nnz=nnz_, matReads=reads, vs=vs)
end

"""
    rowFunctionRot(W5, n, T; degree) : same row, the code of field component 1 run in a loop over the 3 components
with the axes rotated (cubic symmetry of the scheme: T[σa, v, σe, σf, σb] = T[a, v, e, f, b], checked): a third of the
code, and only one component of the stencil is live at a time.
"""
function rowFunctionRot(W5, n, ::Type{T}; degree=-1, tol=(T == Float32 ? 1e-8 : 1e-12), split=true, ms=3) where {T}   # ms: material values per node
    That, Mb, kept = sparseRow(W5, n; degree, tol=0.0); nq = n^3; h = (n - 1) ÷ 2
    LI = LinearIndices((n, n, n)); CI = CartesianIndices((n, n, n))
    rot(a) = (I = CI[a]; LI[I[3], I[1], I[2]])                    # power/basis i on axis 1 -> on axis 2, ...
    ra = rot.(1:nq); sym = 0.0
    for v in 1:3, e in 1:3
        X = That[:, v, e, 1, :]; Y = That[ra, v, mod1(e + 1, 3), 2, ra]; Z = That[ra[ra], v, mod1(e + 2, 3), 3, ra[ra]]
        s = maximum(abs, That[kept, v, :, :, :]); s == 0 && continue
        sym = max(sym, maximum(abs, (X-Y)[kept, :]) / s, maximum(abs, (X-Z)[kept, :]) / s)
    end
    sym < 1e-6 || error("scheme without cubic symmetry ($sym)")
    offs = vec([(i, j, k) for i in -h:h, j in -h:h, k in -h:h]); ex = Expr[]
    vs = [v for v in 1:3 if any(!iszero, That[kept, v, :, :, :])]
    # material coefficients L_v_a, global axes = local axes of component 1
    push!(ex, :(p0 = Int32(3) * (p - Int32(1))), :(g2 = Int32(3) * nx), :(g3 = Int32(3) * nxy), :(pm = $(Int32(ms)) * (p - Int32(1))))
    L(v, a) = Symbol("L", v, "_", a); reads = 0
    for v in vs
        nm = [Symbol("m$(v)_", q) for q in 1:nq]
        need = degree < 0 ? (1:nq) : [q for q in 1:nq if any(a -> abs(Mb[a, q]) > 1e-12, kept)]; reads += length(need)
        for q in need; o = offs[q]; push!(ex, :($(nm[q]) = m[pm+$(Int32(ms * o[1] + v))+$(Int32(ms * o[2]))*nx+$(Int32(ms * o[3]))*nxy])); end
        if degree < 0
            r = parityCode!(ex, nm, n, "M$v"); for a in 1:nq; push!(ex, :($(L(v, a)) = $(r[a]))); end
        else
            for a in kept
                e = nothing
                for q in need; w = Mb[a, q]; abs(w) > 1e-12 || continue
                    e = e === nothing ? :($(T(w)) * $(nm[q])) : :(muladd($(T(w)), $(nm[q]), $e)); end
                push!(ex, :($(L(v, a)) = $e))
            end
        end
    end
    body = Expr[]; nnz_ = 0
    addr(o) = :(p0 + f + $(Int32(o[1])) * s1 + $(Int32(o[2])) * s2 + $(Int32(o[3])) * s3)
    big = [maximum(abs, That[kept, v, :, :, :]) for v in 1:3]
    function contract!(hat)                                       # hat: (basis index, name)
        for e in 1:3, v in vs, a in kept
            s = nothing
            for (b, name) in hat
                w = That[a, v, e, 1, b]; abs(w) <= tol * big[v] && continue
                nnz_ += 3; s = s === nothing ? :($(T(w)) * $name) : :(muladd($(T(w)), $name, $s))
            end
            s === nothing || push!(body, :($(Symbol("A", e)) = muladd($(L(v, a)), $s, $(Symbol("A", e)))))
        end
    end
    if split
        for j in 0:h
            sums = Matrix{Any}(undef, n * n, j == 0 ? 1 : 2)
            for q in 1:n*n
                i1, i2 = offs[q][1], offs[q][2]; x, y, sp, sm = gensym(:x), gensym(:y), gensym(:s), gensym(:d)
                push!(body, :($x = u[$(addr((i1, i2, j)))])); sums[q, 1] = x
                j == 0 && continue
                push!(body, :($y = u[$(addr((i1, i2, -j)))]), :($sp = $x + $y), :($sm = $x - $y)); sums[q, 1] = sp; sums[q, 2] = sm
            end
            contract!([(b2 + n * n * (j == 0 ? 0 : 2j - 2 + l), nm) for l in axes(sums, 2) for (b2, nm) in enumerate(parityCode2!(body, sums[:, l], n))])
        end
    else
        nm = [Symbol("u_", q) for q in 1:nq]
        for q in 1:nq; push!(body, :($(nm[q]) = u[$(addr(offs[q]))])); end
        contract!(collect(enumerate(parityCode!(body, nm, n, "U"))))
    end
    # rotation of the local axes: L(i,j,k) <- L(k,i,j) (kept is closed under rotation)
    lhs = Any[:A1, :A2, :A3, :s1, :s2, :s3]; rhs = Any[:A2, :A3, :A1, :s2, :s3, :s1]
    for v in vs, a in kept; ra[a] == a && continue; push!(lhs, L(v, a)); push!(rhs, L(v, ra[a])); end
    push!(body, Expr(:(=), Expr(:tuple, lhs...), Expr(:tuple, rhs...)))
    name = Symbol("rowrot_", _GEN[] += 1)
    @eval @inline function $name(u, m, p::Int32, nx::Int32, nxy::Int32)
        @inbounds begin
            $(ex...)
            A1 = zero($T); A2 = zero($T); A3 = zero($T); s1 = Int32(3); s2 = g2; s3 = g3
            f = Int32(1)
            while f <= Int32(3); $(body...); f += Int32(1); end
        end
        (A1, A2, A3)
    end
    Base.invokelatest(getfield, @__MODULE__, name), (nnz=nnz_, matReads=reads, vs=vs, symmetry=sym)
end

"fastest form measured on Metal: rotated loop for the Taylor variants, straight-line code for the full OPT3 row."
bestRow(W5, n, T; degree=-1, ms=3) = degree < 0 && ms == 3 ? rowFunction(W5, n, T; degree) : rowFunctionRot(W5, n, T; degree, split=false, ms)

# ------------------------------------------------------------------ grid helpers
struct HGrid; n::NTuple{3,Int}; h::Int; N::NTuple{3,Int}; end
HGrid(n, h) = HGrid(n, h, n .+ 2h)
@inline padIndex(i, j, k, h::Int32, nx::Int32, nxy::Int32) =
    Int32(i) + h + (Int32(j) + h - Int32(1)) * nx + (Int32(k) + h - Int32(1)) * nxy
"Nodal arrays (n) -> interleaved padded (clamped) material."
function padMaterial(g::HGrid, mods, T)
    m = Array{T}(undef, 3, g.N...)
    Threads.@threads for k in 1:g.N[3]
        for j in 1:g.N[2], i in 1:g.N[1], v in 1:3
            I = clamp.((i, j, k) .- g.h, 1, g.n); m[v, i, j, k] = mods[v][I...]
        end
    end
    vec(m)
end
"Field (n..., 3) -> interleaved padded with zeros, and back."
function padField(g::HGrid, u, T)
    x = zeros(T, 3, g.N...); h = g.h
    for c in 1:3; x[c, h+1:h+g.n[1], h+1:h+g.n[2], h+1:h+g.n[3]] .= u[:, :, :, c]; end
    vec(x)
end
unpadField(g::HGrid, x) = (h = g.h; y = reshape(Array(x), 3, g.N...); permutedims(y[:, h+1:h+g.n[1], h+1:h+g.n[2], h+1:h+g.n[3]], (2, 3, 4, 1)))

"y = row(u) on every grid node (straight-line row function `f`)."
@kernel function k_product!(y, @Const(u), @Const(m), f::F, h::Int32, nx::Int32, nxy::Int32) where {F}
    i, j, k = @index(Global, NTuple)
    p = padIndex(i, j, k, h, nx, nxy)
    a1, a2, a3 = f(u, m, p, nx, nxy)
    q = Int32(3) * (p - Int32(1))
    @inbounds begin; y[q+Int32(1)] = a1; y[q+Int32(2)] = a2; y[q+Int32(3)] = a3; end
end
function product!(backend, y, u, m, f, g::HGrid; wg=(32, 4, 2))
    nx, nxy = Int32(g.N[1]), Int32(g.N[1] * g.N[2])
    k_product!(backend, wg)(y, u, m, f, Int32(g.h), nx, nxy; ndrange=g.n)
end

# ------------------------------------------------------------------ variant c: stored coefficients
# C[(e,f,q) , node], node numbered on the unpadded grid; layout "aos" (9nq, N) or "soa" (N, 9nq)
@kernel function k_storeC!(C, @Const(W), @Const(m), @Const(lin), nq::Int32, n::NTuple{3,Int32}, h::Int32, nx::Int32, nxy::Int32, ::Val{SOA}, kOff::Int32) where {SOA}
    i, j, k0 = @index(Global, NTuple); k = Int32(k0) + kOff
    p = padIndex(i, j, k, h, nx, nxy); T = eltype(C)
    c0 = Int32(i) + n[1] * (Int32(j) - Int32(1) + n[2] * (Int32(k) - Int32(1))); nc = Int32(9) * nq; N = n[1] * n[2] * n[3]
    @inbounds for a in Int32(1):nc
        s = zero(T); b = Int32(3) * nq * (a - Int32(1))
        for q in Int32(1):nq
            r = Int32(3) * (p + lin[q] - Int32(1)); w = b + Int32(3) * (q - Int32(1))
            s += W[w+Int32(1)] * m[r+Int32(1)] + W[w+Int32(2)] * m[r+Int32(2)] + W[w+Int32(3)] * m[r+Int32(3)]
        end
        SOA ? (C[c0+N*(a-Int32(1))] = s) : (C[a+nc*(c0-Int32(1))] = s)
    end
end
@kernel function k_productC!(y, @Const(u), @Const(C), @Const(lin), nq::Int32, n::NTuple{3,Int32}, h::Int32, nx::Int32, nxy::Int32, ::Val{SOA}) where {SOA}
    i, j, k = @index(Global, NTuple)
    p = padIndex(i, j, k, h, nx, nxy); T = eltype(y)
    c0 = Int32(i) + n[1] * (Int32(j) - Int32(1) + n[2] * (Int32(k) - Int32(1))); N = n[1] * n[2] * n[3]
    st = SOA ? N : Int32(1); c = SOA ? c0 : Int32(1) + Int32(9) * nq * (c0 - Int32(1))
    a1 = zero(T); a2 = zero(T); a3 = zero(T)
    @inbounds for q in Int32(1):nq
        r = Int32(3) * (p + lin[q] - Int32(1)); u1 = u[r+Int32(1)]; u2 = u[r+Int32(2)]; u3 = u[r+Int32(3)]
        a1 += C[c] * u1 + C[c+Int32(3)*st] * u2 + C[c+Int32(6)*st] * u3
        a2 += C[c+st] * u1 + C[c+Int32(4)*st] * u2 + C[c+Int32(7)*st] * u3
        a3 += C[c+Int32(2)*st] * u1 + C[c+Int32(5)*st] * u2 + C[c+Int32(8)*st] * u3
        c += Int32(9) * st
    end
    r = Int32(3) * (p - Int32(1))
    @inbounds begin; y[r+Int32(1)] = a1; y[r+Int32(2)] = a2; y[r+Int32(3)] = a3; end
end
"Stored coefficients of the row table W5 on the device."
function storeC(backend, W5, n1, off, m, g::HGrid, T; soa=true)
    dev(v) = (a = KA.allocate(backend, eltype(v), size(v)); copyto!(a, v); a); nq = n1^3
    Wd = dev(T.(vec(permutedims(W5, (2, 1, 3, 4, 5)))))              # (v, q1, e, f, q)
    lin = dev(Int32[o[1] + o[2] * g.N[1] + o[3] * g.N[1] * g.N[2] for o in off])
    C = KA.allocate(backend, T, 9nq * prod(g.n)); n = Int32.(g.n)
    for k in 1:g.n[3]
        k_storeC!(backend, (16, 4, 1))(C, Wd, m, lin, Int32(nq), n, Int32(g.h), Int32(g.N[1]), Int32(g.N[1] * g.N[2]), Val(soa), Int32(k - 1); ndrange=(g.n[1], g.n[2], 1))
        KA.synchronize(backend)                       # short command buffers: the display shares this GPU
    end
    C, lin
end
productC!(backend, y, u, C, lin, nq, g::HGrid; soa=true, wg=(32, 4, 2)) = k_productC!(backend, wg)(y, u, C, lin, Int32(nq),
    Int32.(g.n), Int32(g.h), Int32(g.N[1]), Int32(g.N[1] * g.N[2]), Val(soa); ndrange=g.n)

# ------------------------------------------------------------------ variant a by a coefficient list (OPT5: ~4e4
# non-zero coefficients, too many for straight-line code): parity transforms generated, contraction in a loop
struct RowList{V,VI,F}; coef::V; iu::VI; im::VI; ptr::VI; tr::F; ng::NTuple{3,Int32}; nnz::Int; end
using StaticArrays
"entries grouped by (e, (v, im)): a_e = Σ_groups m̂ Σ coef û; û, m̂ from generated parity transforms."
function rowList(backend, W5, n, ::Type{T}; tol=1e-8) where {T}
    That, _, _ = sparseRow(W5, n; degree=-1, tol); nq = n^3
    coef, iu, im, ptr, ng = T[], Int32[], Int32[], Int32[0], Int32[]
    for e in 1:3
        for v in 1:3, a in 1:nq
            k0 = length(coef)
            for f in 1:3, b in 1:nq
                w = That[a, v, e, f, b]; w == 0 && continue
                push!(coef, w); push!(iu, b + (f - 1) * nq)
            end
            length(coef) > k0 && (push!(im, a + (v - 1) * nq); push!(ptr, length(coef)))
        end
        push!(ng, length(im))
    end
    h = (n - 1) ÷ 2; offs = vec([(i, j, k) for i in -h:h, j in -h:h, k in -h:h]); ex = Expr[]
    for f in 1:3
        nm = [Symbol("w", f, "_", q) for q in 1:nq]
        for q in 1:nq; o = offs[q]; push!(ex, :($(nm[q]) = x[p0+$(Int32(3o[1] + f))+$(Int32(o[2]))*sx+$(Int32(o[3]))*sxy])); end
        r = parityCode!(ex, nm, n, "W$f")
        for q in 1:nq; push!(ex, :(z[$(q + (f - 1) * nq)] = $(r[q]))); end
    end
    name = Symbol("parity_", _GEN[] += 1)
    @eval @inline function $name(z, x, p::Int32, nx::Int32, nxy::Int32)
        @inbounds begin; p0 = Int32(3) * (p - Int32(1)); sx = Int32(3) * nx; sxy = Int32(3) * nxy; $(ex...); end
        nothing
    end
    dev(v) = (a = KA.allocate(backend, eltype(v), length(v)); copyto!(a, v); a)
    RowList(dev(coef), dev(iu), dev(im), dev(ptr), Base.invokelatest(getfield, @__MODULE__, name), Tuple(ng), length(coef))
end
@kernel function k_productList!(y, @Const(u), @Const(m), @Const(coef), @Const(iu), @Const(im), @Const(ptr), tr::F, ng::NTuple{3,Int32},
        h::Int32, nx::Int32, nxy::Int32, ::Val{NZ}) where {F,NZ}
    i, j, k = @index(Global, NTuple)
    p = padIndex(i, j, k, h, nx, nxy); T = eltype(y)
    uh = MVector{NZ,T}(undef); mh = MVector{NZ,T}(undef)
    tr(uh, u, p, nx, nxy); tr(mh, m, p, nx, nxy)
    q = Int32(3) * (p - Int32(1)); g0 = Int32(1)
    @inbounds for e in Int32(1):Int32(3)
        a = zero(T)
        for g in g0:ng[e]
            s = zero(T)
            for l in ptr[g]+Int32(1):ptr[g+1]; s = muladd(coef[l], uh[iu[l]], s); end
            a = muladd(mh[im[g]], s, a)
        end
        g0 = ng[e] + Int32(1); y[q+e] = a
    end
end
productList!(backend, y, u, m, L::RowList, n1, g::HGrid; wg=(8, 4, 2)) = k_productList!(backend, wg)(y, u, m, L.coef, L.iu, L.im, L.ptr, L.tr, L.ng,
    Int32(g.h), Int32(g.N[1]), Int32(g.N[1] * g.N[2]), Val(3n1^3); ndrange=g.n)
