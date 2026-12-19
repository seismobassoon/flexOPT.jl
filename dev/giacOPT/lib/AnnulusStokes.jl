# Stokes flow in an annulus with OPT recipes on polar blocks, with angular refinement.
# Requires StaggeredStokes.jl (numRecipe, nodeCount, pickNodes) to be included first.
#
# Equations. Polar components (v_r, v_θ), ∇·σ = g, σ = −p I + η (∇v + ∇vᵀ):
#   r-row  (× r) : ∂r(r σrr) + ∂θ σrθ − σθθ = r g_r
#   θ-row  (× r²): ∂r(r² σrθ) + ∂θ(r σθθ)   = r² g_θ
#   continuity (× r): r ∂r v_r + v_r + ∂θ v_θ = 0
#   σrr = −p + 2η ∂r v_r,  σθθ = −p + 2η (∂θ v_θ + v_r)/r,  σrθ = η (∂r v_θ − v_θ/r + ∂θ v_r / r).
# Every term is ∂_s(m ∂_D u) or m ∂_D u with m = m(η, r): the OPT recipes of StaggeredStokes
# apply on the logical lattice (θ, r) unchanged (coordinate 1 = θ, 2 = r).
#
# Grid. Blocks stacked in r, each periodic in θ, with its own number of cells Nθ (e.g. twice
# as many in the outer block: the cells stay close to square). Fine lattice (spacing h/2) per
# block: v_θ at (even, odd), v_r at (odd, even), p at (odd, odd).
#
# Block interfaces (circles r = r_k). A stencil that reaches across the circle reads
# positions of its own lattice beyond it (ghosts); a ghost value is the Lagrange interpolant
# (K + 2 points per direction) of the neighbouring block's nodes of the same field. v_r nodes
# on the circle exist in both blocks: those of the block with more cells carry the momentum
# rows, those of the other block are constrained to the interpolant of the former.

const ARING_R = [(:vr, :flux, 2, 2, (η, r) -> 2η * r), (:p, :flux, 2, 0, (η, r) -> -r),
    (:vt, :flux, 1, 2, (η, r) -> η), (:vt, :flux, 1, 0, (η, r) -> -η / r), (:vr, :flux, 1, 1, (η, r) -> η / r),
    (:p, :rem, 0, 0, (η, r) -> 1.0), (:vt, :rem, 0, 1, (η, r) -> -2η / r), (:vr, :rem, 0, 0, (η, r) -> -2η / r)]
const ARING_T = [(:vt, :flux, 2, 2, (η, r) -> η * r^2), (:vt, :flux, 2, 0, (η, r) -> -η * r), (:vr, :flux, 2, 1, (η, r) -> η * r),
    (:p, :flux, 1, 0, (η, r) -> -r), (:vt, :flux, 1, 1, (η, r) -> 2η), (:vr, :flux, 1, 0, (η, r) -> 2η)]
const ARING_C = [(:vr, :rem, 0, 2, (η, r) -> r), (:vr, :rem, 0, 0, (η, r) -> 1.0), (:vt, :rem, 0, 1, (η, r) -> 1.0)]

"""
    AnnulusProblem(; rs, Nθ, Nr, eta, g, exact)

Blocks k = 1…length(Nθ) between radii rs[k] and rs[k+1], with Nθ[k] × Nr[k] cells. eta(x, y),
g(x, y) → (g_r, g_θ) (∇·σ = g), exact(x, y) → (v_r, v_θ, p) (Dirichlet velocity on both rims).
"""
Base.@kwdef struct AnnulusProblem
    rs::Vector{Float64}
    Nθ::Vector{Int}
    Nr::Vector{Int}
    eta::Function = (x, y) -> 1.0
    g::Function = (x, y) -> (0.0, 0.0)
    exact::Function
end

_aθ(f) = f === :vt ? 0 : 1          # parity of the θ index
_ar(f) = f === :vr ? 0 : 1          # parity of the r index

"Periodic θ offsets: the n nearest positions of parity par to I on a lattice of period X."
function _pickPeriodic(I, n, par, X)
    cand = [d for d in -(n + 2):(n + 2) if mod(I + d, 2) == par]
    sort!(cand, by=d -> (abs(d), d))
    sort(cand[1:n])
end

"The n lattice positions of parity par nearest to t (just one if t is such a position)."
function _nearestPar(t, n, par)
    c = [I for I in floor(Int, t)-n-2:ceil(Int, t)+n+2 if mod(I, 2) == par]
    j = findfirst(I -> abs(I - t) < 1e-9, c)
    j === nothing ? sort(sort(c, by=I -> abs(I - t))[1:n]) : [c[j]]
end

"Lagrange weights at t for the nodes ts."
_lagr(ts, t) = [prod((t - ts[m]) / (ts[k] - ts[m]) for m in eachindex(ts) if m != k; init=1.0) for k in eachindex(ts)]

"""
    solveAnnulus(pb; K=2, W=:hat) -> NamedTuple

Assemble and solve (sparse LU, full pivoting, mean pressure matched to the exact one).
"""
function solveAnnulus(pb::AnnulusProblem; K=2, W=:hat)
    nb = length(pb.Nθ)
    X = 2 .* pb.Nθ; Y = 2 .* pb.Nr
    hθ = [2π / X[k] for k in 1:nb]; hr = [(pb.rs[k+1] - pb.rs[k]) / Y[k] for k in 1:nb]   # fine spacings (h/2)
    pos(k, I, J) = (I * hθ[k], pb.rs[k] + J * hr[k])                    # (θ, r)
    cart(θ, r) = (r * cos(θ), r * sin(θ))
    # which block carries the momentum rows of the v_r nodes on circle k|k+1
    circOwner(k) = pb.Nθ[k+1] >= pb.Nθ[k] ? k + 1 : k
    # ---- unknowns: (k, f, I, J)
    nodes = Tuple{Int,Symbol,Int,Int}[]; id = Dict{Tuple{Int,Symbol,Int,Int},Int}()
    known = Dict{Tuple{Int,Symbol,Int,Int},Float64}()
    function exactAt(k, f, I, J)
        θ, r = pos(k, I, J); e = pb.exact(cart(θ, r)...)
        f === :vr ? e[1] : f === :vt ? e[2] : e[3]
    end
    for k in 1:nb, f in (:vt, :vr, :p)
        for J in 0:Y[k], I in 0:X[k]-1
            (mod(I, 2) == _aθ(f) && mod(J, 2) == _ar(f)) || continue
            wall = (k == 1 && J == 0) || (k == nb && J == Y[k])
            if wall
                known[(k, f, I, J)] = exactAt(k, f, I, J)
            else
                push!(nodes, (k, f, I, J)); id[(k, f, I, J)] = length(nodes)
            end
        end
        if f === :vt     # tangential wall nodes on the rims (known), for one-sided stencils
            k == 1 && for I in 0:2:X[k]-2; known[(k, :vt, I, 0)] = exactAt(k, :vt, I, 0); end
            k == nb && for I in 0:2:X[k]-2; known[(k, :vt, I, Y[k])] = exactAt(k, :vt, I, Y[k]); end
        end
    end
    n = length(nodes)
    # r positions available to stencils of block k, field f: own lattice (+ rim nodes) and
    # ghosts beyond interior circles
    G = 12
    function availR(k, f)
        a = [J for J in 0:Y[k] if mod(J, 2) == _ar(f)]
        f === :vt && (k == 1 && pushfirst!(a, 0); k == nb && push!(a, Y[k]))
        k > 1 && (a = vcat([J for J in -G:-1 if mod(J, 2) == _ar(f)], a))
        k < nb && (a = vcat(a, [J for J in Y[k]+1:Y[k]+G if mod(J, 2) == _ar(f)]))
        sort(unique(a))
    end
    AV = Dict((k, f) => availR(k, f) for k in 1:nb, f in (:vt, :vr, :p))
    # value of (k, f, I, J) as [(col, w)] + constant; ghosts and constrained nodes resolved
    function resolve(k, f, I, J)
        I = mod(I, X[k])
        if 0 <= J <= Y[k]
            key = (k, f, I, J)
            haskey(id, key) && return ([(id[key], 1.0)], 0.0)
            haskey(known, key) && return (Tuple{Int,Float64}[], known[key])
            error("no node $key")
        end
        # ghost: interpolate from the neighbouring block
        kk = J < 0 ? k - 1 : k + 1
        θ, r = pos(k, I, J)
        interpFrom(kk, f, θ, r)
    end
    function interpFrom(kk, f, θ, r)
        # r: own positions of block kk for field f (no ghosts)
        rJ = [J for J in AV[(kk, f)] if 0 <= J <= Y[kk]]
        tr = (r - pb.rs[kk]) / hr[kk]
        jc = findfirst(J -> abs(J - tr) < 1e-9, rJ)
        if jc !== nothing
            Js = [rJ[jc]]; wr = [1.0]
        else
            Js = sort(sort(rJ, by=J -> abs(J - tr))[1:K+2]); wr = _lagr(Float64.(Js), tr)
        end
        tθ = θ / hθ[kk]
        Is = _nearestPar(tθ, K + 2, _aθ(f))
        wθ = length(Is) == 1 ? [1.0] : _lagr(Float64.(Is), tθ)
        cols = Tuple{Int,Float64}[]; c0 = 0.0
        for (a, Ia) in enumerate(Is), (bb, Jb) in enumerate(Js)
            w = wθ[a] * wr[bb]; iszero(w) && continue
            cs, v0 = resolve(kk, f, Ia, Jb)
            for (cl, ww) in cs; push!(cols, (cl, w * ww)); end
            c0 += w * v0
        end
        (cols, c0)
    end
    Is_ = Int[]; Js_ = Int[]; Vs = Float64[]; b = zeros(n + 1)
    add!(row, cs, c0, c) = (for (cl, w) in cs; push!(Is_, row); push!(Js_, cl); push!(Vs, c * w); end; b[row] -= c * c0)
    nodeN(col, q) = nodeCount(col, q, K)
    nConstr = 0
    for (row, (k, f, I, J)) in enumerate(nodes)
        # v_r on a circle, in the block that does not own it: interpolation constraint
        if f === :vr && ((J == Y[k] && k < nb && circOwner(k) != k) || (J == 0 && k > 1 && circOwner(k - 1) != k))
            kk = J == 0 ? k - 1 : k + 1
            θ, r = pos(k, I, J)
            push!(Is_, row); push!(Js_, row); push!(Vs, 1.0)
            cs, c0 = interpFrom(kk, f, θ, r); add!(row, cs, c0, -1.0)
            nConstr += 1
            continue
        end
        terms = f === :vr ? ARING_R : f === :vt ? ARING_T : ARING_C
        for (fld, kind, s, D, fn) in terms
            qx = (kind === :flux && s == 1) + (D == 1); qy = (kind === :flux && s == 2) + (D == 2)
            nx = _pickPeriodic(I, nodeN(mod(I, 2) == _aθ(fld), qx), _aθ(fld), X[k])
            ny = pickNodes(AV[(k, fld)], J, nodeN(mod(J, 2) == _ar(fld), qy), Y[k])
            rec = numRecipe(kind, s, D, nx, ny, nothing, nothing, W)
            hs = (hθ[k], hr[k])            # fine-lattice spacings
            scale = (kind === :flux ? hs[s] : 1.0) * (D == 0 ? 1.0 : hs[D])
            for (db, ws) in rec
                c = 0.0
                for (da, w, _) in ws
                    θa, ra = pos(k, I + da[1], J + da[2]); c += w * fn(pb.eta(cart(θa, ra)...), ra)
                end
                c /= scale
                iszero(c) && continue
                cs, c0 = resolve(k, fld, I + db[1], J + db[2]); add!(row, cs, c0, c)
            end
        end
        if f !== :p       # body force: Γ (r g_r) or Γ (r² g_θ)
            nx = _pickPeriodic(I, K + 1, _aθ(f), X[k]); ny = pickNodes(AV[(k, f)], J, K + 1, Y[k])
            for (db, ws) in numRecipe(:rem, 0, 0, nx, ny, nothing, nothing, W)
                θa, ra = pos(k, I + db[1], J + db[2])
                x, y = cart(θa, ra); gx, gy = pb.g(x, y)
                gr = gx * cos(θa) + gy * sin(θa); gt = -gx * sin(θa) + gy * cos(θa)
                b[row] += sum(w for (_, w, _) in ws) * (f === :vr ? ra * gr : ra^2 * gt)
            end
        end
    end
    # mean pressure (plain mean over the p nodes) = that of the exact solution
    pidx = [i for (i, nd) in enumerate(nodes) if nd[2] === :p]
    for i in pidx
        push!(Is_, i); push!(Js_, n + 1); push!(Vs, 1.0); push!(Is_, n + 1); push!(Js_, i); push!(Vs, 1.0)
    end
    b[n+1] = sum(exactAt(nodes[i]...) for i in pidx)
    A = sparse(Is_, Js_, Vs, n + 1, n + 1)
    ctl = SparseArrays.UMFPACK.get_umfpack_control(Float64, Int)
    ctl[SparseArrays.UMFPACK.JL_UMFPACK_PIVOT_TOLERANCE] = 1.0
    ctl[SparseArrays.UMFPACK.JL_UMFPACK_SYM_PIVOT_TOLERANCE] = 1.0
    x = lu(A; control=ctl) \ b
    res = norm(A * x - b) / norm(b)
    res < 1e-8 || error("sparse solve failed: relative residual $res")
    ex = [exactAt(nd...) for nd in nodes]
    (sol=x[1:n], nodes=nodes, exact=ex, pb=pb, K=K, W=W, hθ=hθ, hr=hr, pos=pos, nconstr=nConstr, A=A)
end

"""
    annulusErrors(r) -> (vr, vt, p, vrInf, vtInf, pInf)

L1 errors weighted by the physical area of a cell of the node's block (r hθ hr), and L∞.
"""
function annulusErrors(r)
    nt = NamedTuple()
    for f in (:vr, :vt, :p)
        e = [(r.sol[i] - r.exact[i], nd) for (i, nd) in enumerate(r.nodes) if nd[2] === f]
        L1 = sum(abs(v) * r.pos(nd[1], nd[3], nd[4])[2] * 4r.hθ[nd[1]] * r.hr[nd[1]] for (v, nd) in e)   # cell area r (2hθ)(2hr)
        nt = merge(nt, NamedTuple{(f, Symbol(f, :Inf))}((L1, maximum(abs(v) for (v, _) in e))))
    end
    nt
end
