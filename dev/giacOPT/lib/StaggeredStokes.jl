# dev/giacOPT/lib/StaggeredStokes.jl  (Claude-authored, 18 Dec 2026)
#
# 2-D incompressible Stokes on a staggered grid with OPT recipes (GiacOPT), term by term.
# Include after GiacOPT (nbsetup.jl does it).
#
# Lattice. The reference domain [x0, x0+Lx] × [y0, y0+Ly] has Nx × Ny cells; every
# position is an index (I, J) of the fine lattice of spacing (hx/2, hy/2):
#   vx at (even, odd), vy at (odd, even), p at (odd, odd).
# Boundary nodes are lattice nodes too: vx on the left/right walls (I = 0, 2Nx) and vy on
# the bottom/top (J = 0, 2Ny) belong to their lattice; the tangential component gets extra
# nodes on the boundary line (vx at J = 0 or 2Ny, vy at I = 0 or 2Nx).
#
# Boundary types per side (left, right, bottom, top):
#   :noslip   v = 0 (or the exact value)                 → both components known
#   :exact    v = exact solution                          → both components known
#   :freeslip v·n = 0, zero tangential traction           → normal known, tangential unknown
#   :free     zero traction (free surface)                → both unknown
# A node on a side where its component is known is not an unknown (its value goes to the
# right-hand side). Natural conditions (zero traction) come from the weak form: the test
# function of a row is clipped at the sides where its momentum component is traction-free,
# so −⟨∂W, Φ⟩ carries no boundary term (hat). With the Dirac test function a node on such a
# side gets a strong row instead: the traction Φ·n of its momentum equation = 0.
#
# Reconstruction. Each term rebuilds its field from the nearest available nodes of that
# field along each direction: K+1 of them where the field is co-located with the row node,
# K where it is staggered (K = 2: second order, K = 4: fourth order). Near a boundary the
# stencil becomes one-sided: no ghost values.
#
# Geometry. A smooth map (x̂, ŷ) → (x, y) with x = x̂ (topography: y depends on x̂, ŷ). With
# J = ∂y/∂ŷ, a = ∂ŷ/∂x, c = ∂ŷ/∂y (J c = 1), ∇·σ = g becomes, in flux form (eq. × J),
#   ∂x̂(J σ·∇x̂) + ∂ŷ(J σ·∇ŷ) = J g,   ∇x̂ = (1, 0), ∇ŷ = (a, c),
# with ∂x = ∂x̂ + a ∂ŷ, ∂y = c ∂ŷ inside σ. The products of η and the metric factors are the
# "materials" of each term, sampled at the nodes as in OPT. J σ·∇ŷ is the traction on the
# surface ŷ = const (scaled), so the free surface at the top is "flux in ŷ = 0".

using SparseArrays, LinearAlgebra

# ------------------------------------------------------------------ problems

Base.@kwdef struct StokesProblem
    name::String
    x0::Float64 = 0.0; Lx::Float64 = 1.0; y0::Float64 = 0.0; Ly::Float64 = 1.0
    geometry::Function = (x̂, ŷ) -> (x̂, ŷ, 1.0, 0.0, 1.0)     # → (x, y, J, a, c)
    eta::Function = (x, y) -> 1.0
    g::Function = (x, y) -> (0.0, 0.0)                         # ∇·σ = g
    exact::Union{Nothing,Function} = nothing                   # (x, y) → (vx, vy, p)
    bc::NTuple{4,Symbol} = (:noslip, :noslip, :noslip, :noslip) # left, right, bottom, top
end

# ------------------------------------------------------------------ recipes (cached)

const RECIPES = Dict{Any,Any}()

_ustr(D) = D == 0 ? "u(x,y)" : D == 1 ? "diff(u(x,y),x)" : "diff(u(x,y),y)"
_parselist(s) = [parseq(strip(t)) for t in split(strip(s, ['[', ']', ' ']), ",")]

"""
    numRecipe(kind, s, D, nx, ny, cx, cy, W) -> [(db, [(da, w)])]

One term `m · ∂_D u` (D = 0: u itself), as the flux along coordinate s (kind = :flux) or
as a plain term (kind = :rem), reconstructed from the node offsets nx × ny about the row
node, test function W ∈ (:hat, :dirac) clipped to cx = (a, b) along x (nothing = not
clipped), cy along y. Row value = Σ_db u(db) Σ_da w · m(da), in fine index units; each
weight is stored as (da, Float64, exact rational).
"""
function numRecipe(kind::Symbol, s::Int, D::Int, nx::Vector{Int}, ny::Vector{Int}, cx, cy, W::Symbol)
    key = (kind, s, D, nx, ny, cx, cy, W)
    haskey(RECIPES, key) && return RECIPES[key]
    ext(n, c) = maximum(abs, vcat(n, c === nothing ? Int[] : [v for v in c if v !== nothing]))
    R = [ext(nx, cx), ext(ny, cy)]
    P = 2 .* R .+ 1; ν = R .+ 1
    e = "m*" * _ustr(D)
    flux = kind === :flux ? (s == 1 ? [e, "0"] : ["0", e]) : ["0", "0"]
    pde = FluxPDE(coords=["x", "y"], fields=["u"], materials=["m" => ["x", "y"]], flux=[flux],
        rem=[kind === :rem ? e : "0"], sources=["f"], force=["0"])
    Wf = W === :hat ? hat(2) : dirac()
    seg(n, c) = [Segment1D(c === nothing ? nothing : c[1], c === nothing ? nothing : c[2], n)]
    r = buildRecipe(pde, RecipeOptions(points=P, testFunctions=[Wf, Wf], nu=ν, segments=[seg(nx, cx), seg(ny, cy)]))
    pts = [(i, j) for i in nx for j in ny]
    syms = [GiacOPT.nodeSymbol("m", ["x", "y"], ["x", "y"], (ν[1] + i, ν[2] + j)) for (i, j) in pts]
    out = Tuple{NTuple{2,Int},Vector{Tuple{NTuple{2,Int},Float64,Rational{BigInt}}}}[]
    for (b, nb) in enumerate(r.nodes)
        ex = string(r.A[1][1][b]); ex == "0" && continue
        vals = _parselist(string(giac_eval("[" * join(("diff($ex,$sy)" for sy in syms), ",") * "]")))
        push!(out, (Tuple(nb) .- Tuple(ν), [(pts[k], Float64(vals[k]), vals[k]) for k in eachindex(vals) if !iszero(vals[k])]))
    end
    RECIPES[key] = out
    return out
end

# ------------------------------------------------------------------ the equations

# (field, kind, s, D, coefficient) per row type. Coefficients: functions of (η, J, a, c).
const XMOM = [(:vx, :flux, 1, 1, (η, J, a, c) -> 2η * J), (:vx, :flux, 1, 2, (η, J, a, c) -> 2η * J * a),
    (:p, :flux, 1, 0, (η, J, a, c) -> -J),
    (:vx, :flux, 2, 1, (η, J, a, c) -> 2η * J * a), (:vx, :flux, 2, 2, (η, J, a, c) -> 2η * J * a^2 + η * c),
    (:p, :flux, 2, 0, (η, J, a, c) -> -J * a), (:vy, :flux, 2, 1, (η, J, a, c) -> η), (:vy, :flux, 2, 2, (η, J, a, c) -> η * a)]
const YMOM = [(:vx, :flux, 1, 2, (η, J, a, c) -> η), (:vy, :flux, 1, 1, (η, J, a, c) -> η * J),
    (:vy, :flux, 1, 2, (η, J, a, c) -> η * J * a),
    (:vx, :flux, 2, 2, (η, J, a, c) -> η * a), (:vy, :flux, 2, 1, (η, J, a, c) -> η * J * a),
    (:vy, :flux, 2, 2, (η, J, a, c) -> η * J * a^2 + 2η * c), (:p, :flux, 2, 0, (η, J, a, c) -> -1.0)]
const CONT = [(:vx, :rem, 0, 1, (η, J, a, c) -> J), (:vx, :rem, 0, 2, (η, J, a, c) -> J * a),
    (:vy, :rem, 0, 2, (η, J, a, c) -> 1.0)]

# ------------------------------------------------------------------ grid

struct StokesGrid
    Nx::Int; Ny::Int
    avail::Dict{Symbol,NTuple{2,Vector{Int}}}   # 1-D node positions per field and direction
    id::Dict{Symbol,Matrix{Int}}                # unknown number (0: known / absent), index (I+1, J+1)
    nodes::Vector{Tuple{Symbol,Int,Int}}        # unknown → (field, I, J)
end

_component(f) = f === :vx ? 1 : 2
_normalDir(side) = side <= 2 ? 1 : 2                 # left/right: x, bottom/top: y
known(bc, side, comp) = bc[side] in (:noslip, :exact) || (bc[side] === :freeslip && _normalDir(side) == comp)
natural(bc, side, comp) = !known(bc, side, comp)     # traction-free along this side for this component

function stokesGrid(pb::StokesProblem, Nx, Ny)
    bc = pb.bc; X = 2Nx; Y = 2Ny
    tangentNodes(f) = f === :vx ? (collect(0:2:X), sort(vcat(collect(1:2:Y), [0, Y]))) :
                                  (sort(vcat(collect(1:2:X), [0, X])), collect(0:2:Y))
    avail = Dict(:vx => tangentNodes(:vx), :vy => tangentNodes(:vy), :p => (collect(1:2:X), collect(1:2:Y)))
    id = Dict(f => zeros(Int, X + 1, Y + 1) for f in (:vx, :vy, :p))
    nodes = Tuple{Symbol,Int,Int}[]
    for f in (:vx, :vy, :p), J in avail[f][2], I in avail[f][1]
        if f !== :p
            sides = [I == 0, I == X, J == 0, J == Y]
            any(k -> sides[k] && known(bc, k, _component(f)), 1:4) && continue
        end
        push!(nodes, (f, I, J)); id[f][I+1, J+1] = length(nodes)
    end
    StokesGrid(Nx, Ny, avail, id, nodes)
end

"""
Number of reconstruction nodes along one direction for a term of accuracy order K with q
derivatives along it (outer flux + inner derivative). Symmetric stencils: co-located (odd n)
give order n − q + [q even], staggered (even n) n − q + [q odd]. At least the OPT default
(K + 1 co-located, K staggered). On a Cartesian grid q ≤ 1 along every staggered direction;
a mapped grid has terms such as ∂ŷ(ηa ∂ŷ vy) in the x-momentum row (q = 2, staggered),
which 2 nodes cannot represent at all.
"""
function nodeCount(colocated::Bool, q::Int, K::Int)
    if colocated
        n = max(K + 1, K + q - (iseven(q) ? 1 : 0)); isodd(n) ? n : n + 1
    else
        n = max(K, K + q - (isodd(q) ? 1 : 0)); iseven(n) ? n : n + 1
    end
end

"The n nearest positions of `avail` to r (ties: the one farther from the boundary)."
function pickNodes(avail::Vector{Int}, r::Int, n::Int, L::Int)
    s = sort(avail, by=a -> (abs(a - r), -min(a, L - a)))
    sort(s[1:n]) .- r
end

# ------------------------------------------------------------------ solve

"""
    solveStokes(pb, Nx, Ny; K=2, W=:hat, qrule=true, pivot=1.0) -> NamedTuple

Assemble and solve with sparse LU. `qrule = false`: the OPT default node counts (K + 1, K)
for every term; `pivot`: UMFPACK pivot tolerance (nothing = its default). The mean
pressure is fixed (Lagrange multiplier) when
no side is :free; with an exact solution the mean of p is matched to it.
"""
function solveStokes(pb::StokesProblem, Nx, Ny; K=2, W=:hat, qrule=true, pivot=1.0)
    gr = stokesGrid(pb, Nx, Ny); X = 2Nx; Y = 2Ny; bc = pb.bc
    nodeN(col, q) = qrule ? nodeCount(col, q, K) : (col ? K + 1 : K)
    hfx = pb.Lx / X; hfy = pb.Ly / Y
    # node tables on the fine lattice [0, X] × [0, Y]
    geo = [pb.geometry(pb.x0 + I * hfx, pb.y0 + J * hfy) for I in 0:X, J in 0:Y]
    xy = [(g[1], g[2]) for g in geo]
    ηt = [pb.eta(p...) for p in xy]
    gt = [pb.g(p...) for p in xy]
    ext = pb.exact === nothing ? nothing : [pb.exact(p...) for p in xy]
    value(f, I, J) = ext === nothing ? 0.0 : ext[I+1, J+1][f === :vx ? 1 : f === :vy ? 2 : 3]
    coef(fn, I, J) = (g = geo[I+1, J+1]; fn(ηt[I+1, J+1], g[3], g[4], g[5]))
    Ls = (X, Y)
    clip(r, L, lo, hi) = (lo && r - 2 < 0 ? -r : nothing, hi && r + 2 > L ? L - r : nothing)
    n = length(gr.nodes)
    mult = !any(==(:free), bc)
    Is = Int[]; Js = Int[]; Vs = Float64[]; b = zeros(n + mult)
    for (row, (f, I, J)) in enumerate(gr.nodes)
        comp = f === :p ? 0 : _component(f)
        terms = f === :vx ? XMOM : f === :vy ? YMOM : CONT
        # test function: clipped where this momentum component is traction-free
        cx = W === :hat && comp > 0 ? clip(I, X, natural(bc, 1, comp), natural(bc, 2, comp)) : nothing
        cy = W === :hat && comp > 0 ? clip(J, Y, natural(bc, 3, comp), natural(bc, 4, comp)) : nothing
        cx == (nothing, nothing) && (cx = nothing); cy == (nothing, nothing) && (cy = nothing)
        # Dirac on a traction-free side: strong row Φ·n = 0
        strongSide = 0
        if W === :dirac && comp > 0
            for (k, on) in enumerate((I == 0, I == X, J == 0, J == Y))
                on && natural(bc, k, comp) && (strongSide = k)
            end
        end
        for (fld, kind, s, D, fn) in terms
            if strongSide > 0
                s == _normalDir(strongSide) || continue
                kind = :rem
            end
            av = gr.avail[fld]
            qx = (kind === :flux && s == 1) + (D == 1); qy = (kind === :flux && s == 2) + (D == 2)
            nx = pickNodes(av[1], I, nodeN(I in av[1], qx), X)
            ny = pickNodes(av[2], J, nodeN(J in av[2], qy), Y)
            rec = numRecipe(kind, s, D, nx, ny, cx, cy, strongSide > 0 ? :dirac : W)
            scale = (kind === :flux ? (s == 1 ? hfx : hfy) : 1.0) * (D == 1 ? hfx : D == 2 ? hfy : 1.0)
            for (db, ws) in rec
                c = 0.0
                for (da, w) in ws; c += w * coef(fn, I + da[1], J + da[2]); end
                c /= scale
                iszero(c) && continue
                col = gr.id[fld][I+db[1]+1, J+db[2]+1]
                if col > 0
                    push!(Is, row); push!(Js, col); push!(Vs, c)
                else
                    b[row] -= c * value(fld, I + db[1], J + db[2])
                end
            end
        end
        # body force: Γ (J g) on the row lattice
        if comp > 0 && strongSide == 0
            av = gr.avail[f]
            nx = pickNodes(av[1], I, K + 1, X); ny = pickNodes(av[2], J, K + 1, Y)
            rec = numRecipe(:rem, 0, 0, nx, ny, cx, cy, W)    # ⟨W, m u⟩ with m ≡ 1: Γ
            for (db, ws) in rec
                Γ = sum(w for (_, w, _) in ws)
                gg = geo[I+db[1]+1, J+db[2]+1][3] * gt[I+db[1]+1, J+db[2]+1][comp]
                b[row] += Γ * gg
            end
        end
    end
    pidx = [k for (k, nd) in enumerate(gr.nodes) if nd[1] === :p]
    if mult
        for k in pidx
            push!(Is, k); push!(Js, n + 1); push!(Vs, 1.0); push!(Is, n + 1); push!(Js, k); push!(Vs, 1.0)
        end
        b[n+1] = ext === nothing ? 0.0 : sum(value(:p, gr.nodes[k][2], gr.nodes[k][3]) for k in pidx)
    end
    A = sparse(Is, Js, Vs, n + mult, n + mult)
    # UMFPACK's default threshold pivoting can fail on this saddle-point matrix (zero p and
    # multiplier blocks): residual 1e8 for a matrix with σmin/σmax ≈ 1e-5. Full partial
    # pivoting is robust; the residual is checked.
    ctl = SparseArrays.UMFPACK.get_umfpack_control(Float64, Int)
    if pivot !== nothing     # nothing: UMFPACK's default thresholds
        ctl[SparseArrays.UMFPACK.JL_UMFPACK_PIVOT_TOLERANCE] = pivot
        ctl[SparseArrays.UMFPACK.JL_UMFPACK_SYM_PIVOT_TOLERANCE] = pivot
    end
    x = lu(A; control=ctl) \ b
    res = norm(A * x - b) / max(norm(b), 1e-300)
    res < 1e-8 || error("sparse solve failed: relative residual $res")
    sol = x[1:n]
    return (sol=sol, gr=gr, xy=xy, geo=geo, ext=ext, pb=pb, K=K, W=W, A=A, b=b)
end

# ------------------------------------------------------------------ results

"Numerical and exact values of field f at its unknown nodes: (I, J, num, exact)."
function fieldValues(r, f)
    out = [(I, J, r.sol[k], r.ext === nothing ? NaN : r.ext[I+1, J+1][f === :vx ? 1 : f === :vy ? 2 : 3])
           for (k, (g, I, J)) in enumerate(r.gr.nodes) if g === f]
    if f === :p && r.ext !== nothing && !any(==(:free), r.pb.bc)
        mn = sum(o[3] for o in out) / length(out); me = sum(o[4] for o in out) / length(out)
        out = [(I, J, v - mn, e - me) for (I, J, v, e) in out]
    end
    out
end

"L1 (cell area × Σ|e|) and L∞ errors of vx, vy, p."
function stokesErrors(r)
    hA = r.pb.Lx * r.pb.Ly / (r.gr.Nx * r.gr.Ny)
    nt = NamedTuple()
    for f in (:vx, :vy, :p)
        v = fieldValues(r, f); e = [o[3] - o[4] for o in v]
        nt = merge(nt, NamedTuple{(f, Symbol(f, :Inf))}((hA * sum(abs, e), maximum(abs, e))))
    end
    nt
end

"Cell-centre values (vx, vy averaged from the faces) on the Nx × Ny cells, plus exact."
function cellFields(r)
    Nx, Ny = r.gr.Nx, r.gr.Ny
    val(f, I, J) = (k = r.gr.id[f][I+1, J+1]; k > 0 ? r.sol[k] :
                    r.ext === nothing ? 0.0 : r.ext[I+1, J+1][f === :vx ? 1 : 2])
    vx = [(val(:vx, 2i - 2, 2j - 1) + val(:vx, 2i, 2j - 1)) / 2 for i in 1:Nx, j in 1:Ny]
    vy = [(val(:vy, 2i - 1, 2j - 2) + val(:vy, 2i - 1, 2j)) / 2 for i in 1:Nx, j in 1:Ny]
    p = [r.sol[r.gr.id[:p][2i, 2j]] for i in 1:Nx, j in 1:Ny]
    xc = [r.xy[2i, 2j][1] for i in 1:Nx, j in 1:Ny]; yc = [r.xy[2i, 2j][2] for i in 1:Nx, j in 1:Ny]
    (vx=vx, vy=vy, p=p, x=xc, y=yc)
end

"""
Field f on its whole lattice (unknown and boundary nodes): x, y positions (vectors, Cartesian
grids only) and matrices num, exact. The pressure means are removed when the level is free.
"""
function latticeField(r, f)
    av = r.gr.avail[f]; ci = f === :vx ? 1 : f === :vy ? 2 : 3
    get(I, J) = (k = r.gr.id[f][I+1, J+1]; k > 0 ? r.sol[k] : (r.ext === nothing ? 0.0 : r.ext[I+1, J+1][ci]))
    num = [get(I, J) for I in av[1], J in av[2]]
    ex = r.ext === nothing ? fill(NaN, size(num)) : [r.ext[I+1, J+1][ci] for I in av[1], J in av[2]]
    if f === :p && !any(==(:free), r.pb.bc)
        num .-= sum(num) / length(num); ex .-= sum(ex) / length(ex)
    end
    (x=[r.xy[I+1, 1][1] for I in av[1]], y=[r.xy[1, J+1][2] for J in av[2]], num=num, exact=ex)
end

# ================================================================== cut cells
#
# Free surface y = h(x) on a Cartesian box, as flexOPT's src/cutCells does for waves: the
# weak form of every row is integrated over the material part of its test-function support
# only (traction-free by the natural condition), while the Taylor reconstruction still reads
# the whole stencil. Hat test function only (the Dirac has no weak form to restrict).
#   material node (y ≤ h(x))            → its own (cut) row
#   void node whose support reaches material → value extended from the material along the
#       grid direction closest to the inward normal (linear for K = 2, cubic for K = 4), and
#       its cut row added to the row of the first material node on that line (aggregation)
#   other void node read by a stencil   → value extended only

const TAYLOR = Dict{Any,Matrix{Float64}}()

"Taylor pseudo-inverse C (nodes × orders, GiacOPT's hierarchicalInverse) of the tensor stencil nx × ny."
function taylorInverse(nx::Vector{Int}, ny::Vector{Int})
    get!(TAYLOR, (nx, ny)) do
        Q_ = Rational{BigInt}
        orders = vec([Tuple(I) .- 1 for I in CartesianIndices((length(nx), length(ny)))])
        nodes = [CartesianIndex(i, j) for j in ny for i in nx]
        μ = [Q_(sum(nx), length(nx)), Q_(sum(ny), length(ny))]
        T = GiacOPT.taylorMatrix(orders, nodes, μ)
        Float64.(GiacOPT.hierarchicalInverse(T, orders, [length(nx), length(ny)]))
    end
end

const _GL = Dict{Int,Tuple{Vector{Float64},Vector{Float64}}}()
"Gauss–Legendre nodes and weights on [-1, 1] (Golub–Welsch)."
function gaussLegendre(n)
    get!(_GL, n) do
        β = [k / sqrt(4k^2 - 1) for k in 1:n-1]
        E = eigen(SymTridiagonal(zeros(n), β))
        (E.values, 2 .* E.vectors[1, :] .^ 2)
    end
end

"""
Quadrature of the material part of the hat support of a row, in fine index units about the
row node: points (ξx, ξy) and weights. `top(ξx)` is the surface height in the same units
(material below). Pieces between the kinks of the hat; x split where the surface crosses
the piece's bottom or top, so every sub-integral has a smooth integrand.
"""
function cutQuadrature(top::Function; nx=12, ny=10)
    X, Wx = gaussLegendre(nx); Yg, Wy = gaussLegendre(ny)
    pts = NTuple{2,Float64}[]; wts = Float64[]
    for (xa, xb) in ((-2.0, 0.0), (0.0, 2.0)), (ya, yb) in ((-2.0, 0.0), (0.0, 2.0))
        # crossings of the surface with y = ya and y = yb inside (xa, xb)
        cuts = [xa, xb]
        s = range(xa, xb, length=65)
        for lev in (ya, yb), k in 1:64
            f1 = top(s[k]) - lev; f2 = top(s[k+1]) - lev
            if f1 * f2 < 0
                a, b = s[k], s[k+1]
                for _ in 1:60
                    m = (a + b) / 2; (top(a) - lev) * (top(m) - lev) <= 0 ? (b = m) : (a = m)
                end
                push!(cuts, (a + b) / 2)
            end
        end
        sort!(cuts)
        for k in 1:length(cuts)-1
            a, b = cuts[k], cuts[k+1]
            (b - a) < 1e-14 && continue
            tm = top((a + b) / 2)
            tm <= ya && continue                              # void over this sub-interval
            for (x̃, wx) in zip(X, Wx)
                x = (a + b) / 2 + (b - a) / 2 * x̃
                U = clamp(top(x), ya, yb); U <= ya && continue
                for (ỹ, wy) in zip(Yg, Wy)
                    push!(pts, (x, (ya + U) / 2 + (U - ya) / 2 * ỹ)); push!(wts, wx * (b - a) / 2 * wy * (U - ya) / 2)
                end
            end
        end
    end
    pts, wts
end

_hat2(t) = max(0.0, 1 - abs(t) / 2)
_dhat2(t) = abs(t) >= 2 ? 0.0 : (t < 0 ? 0.5 : -0.5)
_kern(t, l) = t^l / factorial(l)

"""
Cut version of `numRecipe`: same output layout, moments by quadrature (`pts`, `wts`) instead
of GiacOPT's exact 1-D moments. Equal to `numRecipe(...; W = :hat)` when the support is all
material (checked in the notebook).
"""
function cutRecipe(kind::Symbol, s::Int, D::Int, nx::Vector{Int}, ny::Vector{Int}, pts, wts)
    C = taylorInverse(nx, ny)
    orders = vec([Tuple(I) .- 1 for I in CartesianIndices((length(nx), length(ny)))])
    μ = (sum(nx) / length(nx), sum(ny) / length(ny))
    L = length(orders); M = zeros(L, L)
    Kv = zeros(L); Kd = zeros(L)
    for (p, w) in zip(pts, wts)
        tx = p[1] - μ[1]; ty = p[2] - μ[2]
        Wf = kind === :flux ? -(s == 1 ? _dhat2(p[1]) * _hat2(p[2]) : _hat2(p[1]) * _dhat2(p[2])) : _hat2(p[1]) * _hat2(p[2])
        for (k, (lx, ly)) in enumerate(orders)
            Kv[k] = _kern(tx, lx) * _kern(ty, ly)
            mx = lx - (D == 1); my = ly - (D == 2)
            Kd[k] = (mx < 0 || my < 0) ? 0.0 : _kern(tx, mx) * _kern(ty, my)
        end
        f = w * Wf
        for b in 1:L, a in 1:L; M[a, b] += f * Kv[a] * Kd[b]; end
    end
    w = C * M * transpose(C)                    # w[ϕ node, u node]
    pl = [(i, j) for j in ny for i in nx]
    out = Tuple{NTuple{2,Int},Vector{Tuple{NTuple{2,Int},Float64,Rational{BigInt}}}}[]
    for b in eachindex(pl)
        ws = [(pl[a], w[a, b], 0 // 1) for a in eachindex(pl) if abs(w[a, b]) > 1e-15]
        isempty(ws) || push!(out, (pl[b], ws))
    end
    out
end

"""
    solveStokesCut(pb, Nx, Ny, h; K=2) -> NamedTuple

Cartesian box of `pb` (bc: walls on left, right, bottom; the top side lies in the void),
free surface y = h(x), material below. Hat test function. See the block comment above.
"""
function solveStokesCut(pb::StokesProblem, Nx, Ny, h::Function; K=2, qrule=true)
    g0 = stokesGrid(pb, Nx, Ny); X = 2Nx; Y = 2Ny
    hfx = pb.Lx / X; hfy = pb.Ly / Y
    xyf(I, J) = (pb.x0 + I * hfx, pb.y0 + J * hfy)
    ηt = [pb.eta(xyf(I, J)...) for I in 0:X, J in 0:Y]
    gt = [pb.g(xyf(I, J)...) for I in 0:X, J in 0:Y]
    nodeN(col, q) = qrule ? nodeCount(col, q, K) : (col ? K + 1 : K)
    material(I, J) = (p = xyf(I, J); p[2] <= h(p[1]))
    hmax(I) = maximum(h(pb.x0 + (I + t) * hfx) for t in range(-2, 2, length=41))
    hmin(I) = minimum(h(pb.x0 + (I + t) * hfx) for t in range(-2, 2, length=41))
    reaches(I, J) = xyf(I, J)[2] - 2hfy < hmax(I)            # support touches material
    inside(I, J) = xyf(I, J)[2] + 2hfy <= hmin(I)             # support all material
    isKnown(f, I, J) = f !== :p && g0.id[f][I+1, J+1] == 0    # wall nodes (no slip)
    terms(f) = filter(t -> t[5](1.0, 1.0, 0.0, 1.0) != 0, f === :vx ? XMOM : f === :vy ? YMOM : CONT)
    fields = (:vx, :vy, :p)
    # ---- classification
    rowNodes = Tuple{Symbol,Int,Int}[]; merged = Tuple{Symbol,Int,Int}[]
    for f in fields, J in g0.avail[f][2], I in g0.avail[f][1]
        isKnown(f, I, J) && continue
        material(I, J) ? push!(rowNodes, (f, I, J)) : reaches(I, J) && push!(merged, (f, I, J))
    end
    stencilOfRow(f, I, J) = begin
        out = Tuple{Symbol,Int,Int}[]
        for (fld, kind, s, D, _) in terms(f)
            av = g0.avail[fld]
            qx = (kind === :flux && s == 1) + (D == 1); qy = (kind === :flux && s == 2) + (D == 2)
            for i in pickNodes(av[1], I, nodeN(I in av[1], qx), X), j in pickNodes(av[2], J, nodeN(J in av[2], qy), Y)
                push!(out, (fld, I + i, J + j))
            end
        end
        out
    end
    # extension of a void node: direction closest to the inward normal, first material node
    deg = K == 2 ? 1 : 3
    function extension(f, I, J)
        x, y = xyf(I, J); dh = (h(x + 1e-6) - h(x - 1e-6)) / 2e-6
        nin = (dh, -1.0) ./ hypot(dh, 1.0)
        dirs = [(0, -1), (-1, -1), (1, -1), (-1, 0), (1, 0)]
        sort!(dirs, by=o -> -(o[1] * nin[1] + o[2] * nin[2]) / hypot(o...))
        av = g0.avail[f]
        for o in dirs
            step(t) = (I + 2t * o[1], J + 2t * o[2])      # lattice steps of 2 fine units
            ok(n) = n[1] in av[1] && n[2] in av[2]
            for k in 1:8
                n = step(k); ok(n) || break
                material(n...) || continue
                chain = [step(k + t) for t in 0:deg]
                d = count(ok, chain) - 1; d < 0 && break
                d = min(d, deg); chain = chain[1:d+1]
                # Lagrange extrapolation from t = k … k+d to t = 0
                c = [prod((0 - (k + m)) / ((k + t) - (k + m)) for m in 0:d if m != t; init=1.0) for t in 0:d]
                return (target=(f, chain[1]...), nodes=[(f, n...) for n in chain], c=c)
            end
        end
        error("no extension for $f at ($I, $J)")
    end
    # ---- closure: every node read by a row or an extension is an unknown or a known value
    ext = Dict{Tuple{Symbol,Int,Int},Any}()
    for n in merged; ext[n] = extension(n...); end
    rowSet = Set(rowNodes); todo = vcat(rowNodes, merged); seen = Set(todo)
    while !isempty(todo)
        n = pop!(todo)
        reads = n in rowSet || haskey(ext, n) && n in merged ? stencilOfRow(n...) : Tuple{Symbol,Int,Int}[]
        haskey(ext, n) && append!(reads, ext[n].nodes)
        for m in reads
            (m in seen || isKnown(m...)) && continue
            push!(seen, m)
            if !(m in rowSet) && !haskey(ext, m)
                material(m[2], m[3]) && error("material node $m outside the row set")
                ext[m] = extension(m...)
            end
            push!(todo, m)
        end
    end
    nodes = vcat(rowNodes, sort(collect(keys(ext))))
    id = Dict(n => k for (k, n) in enumerate(nodes))
    n = length(nodes)
    Is = Int[]; Js = Int[]; Vs = Float64[]; b = zeros(n)
    nCut = 0
    function addRow!(row, f, I, J)
        top(ξ) = (h(xyf(I, J)[1] + ξ * hfx) - xyf(I, J)[2]) / hfy
        full = inside(I, J)
        pts, wts = full ? (nothing, nothing) : cutQuadrature(top)
        full || (nCut += 1)
        for (fld, kind, s, D, fn) in terms(f)
            av = g0.avail[fld]
            qx = (kind === :flux && s == 1) + (D == 1); qy = (kind === :flux && s == 2) + (D == 2)
            nx = pickNodes(av[1], I, nodeN(I in av[1], qx), X); ny = pickNodes(av[2], J, nodeN(J in av[2], qy), Y)
            rec = full ? numRecipe(kind, s, D, nx, ny, nothing, nothing, :hat) : cutRecipe(kind, s, D, nx, ny, pts, wts)
            scale = (kind === :flux ? (s == 1 ? hfx : hfy) : 1.0) * (D == 1 ? hfx : D == 2 ? hfy : 1.0)
            for (db, ws) in rec
                c = 0.0
                for (da, w) in ws; c += w * fn(ηt[I+da[1]+1, J+da[2]+1], 1.0, 0.0, 1.0); end
                c /= scale
                m = (fld, I + db[1], J + db[2])
                if haskey(id, m)
                    push!(Is, row); push!(Js, id[m]); push!(Vs, c)
                end                                      # known wall nodes: v = 0
            end
        end
        if f !== :p
            comp = _component(f); av = g0.avail[f]
            nx = pickNodes(av[1], I, K + 1, X); ny = pickNodes(av[2], J, K + 1, Y)
            rec = full ? numRecipe(:rem, 0, 0, nx, ny, nothing, nothing, :hat) : cutRecipe(:rem, 0, 0, nx, ny, pts, wts)
            for (db, ws) in rec
                b[row] += sum(w for (_, w) in ws) * gt[I+db[1]+1, J+db[2]+1][comp]
            end
        end
    end
    for (k, nd) in enumerate(rowNodes); addRow!(k, nd...); end
    for nd in merged; addRow!(id[ext[nd].target], nd...); end           # aggregation (test side)
    for (nd, e) in ext                                                   # extension rows
        r = id[nd]; push!(Is, r); push!(Js, r); push!(Vs, 1.0)
        for (m, c) in zip(e.nodes, e.c)
            haskey(id, m) && (push!(Is, r); push!(Js, id[m]); push!(Vs, -c))
        end
    end
    A = sparse(Is, Js, Vs, n, n)
    ctl = SparseArrays.UMFPACK.get_umfpack_control(Float64, Int)
    ctl[SparseArrays.UMFPACK.JL_UMFPACK_PIVOT_TOLERANCE] = 1.0
    ctl[SparseArrays.UMFPACK.JL_UMFPACK_SYM_PIVOT_TOLERANCE] = 1.0
    x = lu(A; control=ctl) \ b
    res = norm(A * x - b) / norm(b)
    res < 1e-8 || error("sparse solve failed: relative residual $res")
    (sol=x, nodes=nodes, id=id, nrows=length(rowNodes), nmerged=length(merged), next=length(ext), ncut=nCut,
     xy=xyf, h=h, Nx=Nx, Ny=Ny, K=K, A=A, pb=pb)
end

"Value of field f at fine index (I, J) of a cut-cell solution (walls: 0; absent: NaN)."
cutValue(r, f, I, J) = (k = get(r.id, (f, I, J), 0); k > 0 ? r.sol[k] : f !== :p ? 0.0 : NaN)

# ================================================================== material interfaces
#
# Piecewise-constant viscosity with a sharp interface Γ that the grid does not follow
# (flexOPT's src/cutCells stage 3, Ovcharenko 2015 §3.3.1, in OPT form).
#
# Every row uses the viscosity of its own side, constant over the stencil, and reads the
# field of its own side: a stencil node m on the other side enters through the extension
#     z_m  →  z_m + (Z_row − Z_other)(x_m − x_Γ),   z = η v (velocities), z = p (pressure),
# i.e. v_m → (η_o/η_r) v_m + (P_row − (η_o/η_r) P_other)(x_m − x_Γ): the Taylor remainder of
# the other side enters divided by the contrast (extending v itself multiplies it by it),
# where P± are Taylor polynomials of (vx, vy, p) of each side about the foot point x_Γ of the
# row node on Γ. P± are not fitted separately: they are tied together by linear conditions
# on their Taylor coefficients at x_Γ,
#   * the Stokes equations on each side (momentum, ∇·v and its gradient),
#   * continuity of v, ∂s v, ∂ss v along Γ and of the traction σn and ∂s(σn),
# which leave a family of 10 parameters (degree 2 in v, 1 in p); the family is fitted by least
# squares to the nodes of both sides near x_Γ. The jump P_row − P_other is then a linear
# function of nodal unknowns (no hand-derived jump formulas; a new condition is a new row).

"Interface: φ < 0 on side 1 (η[1], g[1]), φ ≥ 0 on side 2; `foot(x, y)` → (xΓ, yΓ, n, κ) with n along ∇φ."
Base.@kwdef struct Interface
    phi::Function
    foot::Function
    eta::NTuple{2,Float64}
    g::NTuple{2,NTuple{2,Float64}} = ((0.0, 0.0), (0.0, 0.0))
    R::Float64 = 2.5          # fit radius, in cells
    pweight::Float64 = 1.0    # weight of the pressure data (× h/η of the node's side)
    zweight::Bool = true      # weight the data of each side by its η (fit z = η v): the stiff side dominates
    zext::Bool = true         # extend z = η v (false: extend v itself, for comparison)
    exactFit::Union{Nothing,Function} = nothing    # diagnostic: (xΓ, n) → exact 30 coefficients [P1; P2]
end

"Circle of radius rc centred at (x0, y0): φ = r − rc, n outward, κ = 1/rc."
circleInterface(rc, ηin, ηout; x0=0.0, y0=0.0, kw...) = Interface(; phi=(x, y) -> hypot(x - x0, y - y0) - rc,
    foot=(x, y) -> (r = hypot(x - x0, y - y0); n = ((x - x0) / r, (y - y0) / r); (x0 + rc * n[1], y0 + rc * n[2], n, 1 / rc)),
    eta=(ηin, ηout), kw...)

const _VO = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))   # Taylor orders of v
const _PO = ((0, 0), (1, 0), (0, 1))                           # Taylor orders of p
_kern2(δ, o) = δ[1]^o[1] * δ[2]^o[2] / (factorial(o[1]) * factorial(o[2]))
_fieldIdx(f) = f === :vx ? 1 : f === :vy ? 2 : 3

"Column of coefficient (side s, field f, order o) in the 30-vector [side 1: vx vy p | side 2: vx vy p]."
function _col(s, f, o)
    base = (s - 1) * 15
    f === :vx ? base + findfirst(==(o), _VO) : f === :vy ? base + 6 + findfirst(==(o), _VO) : base + 12 + findfirst(==(o), _PO)
end

"""
    interfaceConditions(iface, n, κ) -> (B, r)

Linear conditions B c = r on the 30 Taylor coefficients at a point of Γ with unit normal n
(from side 1 to side 2) and curvature κ (dt/ds = −κ n, dn/ds = κ t).
"""
function interfaceConditions(iface::Interface, n, κ)
    t = (-n[2], n[1])
    rows = Vector{Vector{Float64}}(); rhs = Float64[]
    newrow() = zeros(30)
    vf = (:vx, :vy)
    d1(k) = k == 1 ? (1, 0) : (0, 1)
    d2(k, l) = k == l ? (k == 1 ? (2, 0) : (0, 2)) : (1, 1)
    # side functionals, as (vector, constant); jump = side 2 − side 1
    function add!(row, s, f, o, c); row[_col(s, f, o)] += c; row; end
    for s in 1:2                                        # Stokes equations on each side
        η = iface.eta[s]; g = iface.g[s]
        r = newrow(); add!(r, s, :vx, (2, 0), 2η); add!(r, s, :vx, (0, 2), η); add!(r, s, :vy, (1, 1), η); add!(r, s, :p, (1, 0), -1.0)
        push!(rows, r); push!(rhs, g[1])
        r = newrow(); add!(r, s, :vx, (1, 1), η); add!(r, s, :vy, (2, 0), η); add!(r, s, :vy, (0, 2), 2η); add!(r, s, :p, (0, 1), -1.0)
        push!(rows, r); push!(rhs, g[2])
        r = newrow(); add!(r, s, :vx, (1, 0), 1.0); add!(r, s, :vy, (0, 1), 1.0); push!(rows, r); push!(rhs, 0.0)
        r = newrow(); add!(r, s, :vx, (2, 0), 1.0); add!(r, s, :vy, (1, 1), 1.0); push!(rows, r); push!(rhs, 0.0)
        r = newrow(); add!(r, s, :vx, (1, 1), 1.0); add!(r, s, :vy, (0, 2), 1.0); push!(rows, r); push!(rhs, 0.0)
    end
    jump(fill!) = (r = newrow(); fill!(r, 2, 1.0); fill!(r, 1, -1.0); push!(rows, r); push!(rhs, 0.0))
    for (i, f) in enumerate(vf)
        jump((r, s, σ) -> add!(r, s, f, (0, 0), σ))                                       # [v] = 0
        jump((r, s, σ) -> (for k in 1:2; add!(r, s, f, d1(k), σ * t[k]); end))            # [∂s v] = 0
        jump((r, s, σ) -> (for k in 1:2, l in 1:2; add!(r, s, f, d2(k, l), σ * t[k] * t[l]); end;   # [∂ss v] = 0
                           for k in 1:2; add!(r, s, f, d1(k), -σ * κ * n[k]); end))
    end
    # σ_ij = −p δij + η (∂j v_i + ∂i v_j);  traction T_i = σ_ij n_j
    function sigma!(r, s, i, j, c)            # add c σ_ij
        η = iface.eta[s]
        i == j && add!(r, s, :p, (0, 0), -c)
        add!(r, s, vf[i], d1(j), c * η); add!(r, s, vf[j], d1(i), c * η)
    end
    function dsigma!(r, s, i, j, c)           # add c t·∇σ_ij
        η = iface.eta[s]
        for k in 1:2
            i == j && add!(r, s, :p, d1(k), -c * t[k])
            add!(r, s, vf[i], d2(k, j), c * η * t[k]); add!(r, s, vf[j], d2(k, i), c * η * t[k])
        end
    end
    for i in 1:2
        jump((r, s, σ) -> (for j in 1:2; sigma!(r, s, i, j, σ * n[j]); end))                          # [T_i] = 0
        jump((r, s, σ) -> (for j in 1:2; dsigma!(r, s, i, j, σ * n[j]); sigma!(r, s, i, j, σ * κ * t[j]); end))  # [∂s T_i] = 0
    end
    (reduce(vcat, transpose.(rows)), rhs)
end

"""
    interfaceFit(iface, gr, xy, xΓ, n, κ, h, sideOf) -> (c0, G, cols)

Two-sided Taylor reconstruction at x_Γ: the 30 coefficients [P1; P2] (each vx(6), vy(6),
p(3)) as an affine function of the unknowns `cols`: c = c0 + G * u[cols].
"""
function interfaceFit(iface::Interface, gr, xy, xΓ, n, κ, h, sideOf)
    B, r = interfaceConditions(iface, n, κ)
    c0 = pinv(B) * r
    N = nullspace(B)
    size(N, 2) == 10 || error("interface conditions: null space of dimension $(size(N, 2)), expected 10")
    # data: nodes of vx, vy, p within R h of x_Γ, both sides
    rowsA = Vector{Vector{Float64}}(); w = Float64[]; cols = Int[]
    for f in (:vx, :vy, :p), (k, nd) in enumerate(gr.nodes)
        nd[1] === f || continue
        x = xy[nd[2]+1, nd[3]+1]; δ = (x[1] - xΓ[1], x[2] - xΓ[2])
        hypot(δ...) <= iface.R * h || continue
        s = sideOf(x...)
        a = zeros(30)
        for o in (f === :p ? _PO : _VO); a[_col(s, f, o)] = _kern2(δ, o); end
        push!(rowsA, a); push!(cols, k)
        ws = iface.zweight ? iface.eta[s] : 1.0
        push!(w, ws * (f === :p ? iface.pweight * h / iface.eta[s] : 1.0))
    end
    A = reduce(vcat, transpose.(rowsA))
    W = Diagonal(w)
    # c = c0 + N θ, θ = argmin |W (A (c0 + N θ) − u)|  →  θ = M (u − A c0), M = pinv(W A N) W
    M = pinv(W * A * N) * W
    cG = N * M                       # 30 × ndata
    cc0 = c0 - cG * (A * c0)
    (cc0, cG, cols)
end

"""
    solveStokesInterface(pb, Nx, Ny, iface; K=2, W=:hat) -> NamedTuple

Cartesian grid, viscosity iface.eta per side (pb.eta is not used), body force iface.g per
side; stencil nodes across Γ extended with the two-sided reconstruction (see above).
Interface away from the walls. Same output as `solveStokes`.
"""
function solveStokesInterface(pb::StokesProblem, Nx, Ny, iface::Interface; K=2, W=:hat, qrule=true)
    gr = stokesGrid(pb, Nx, Ny); X = 2Nx; Y = 2Ny; bc = pb.bc
    nodeN(col, q) = qrule ? nodeCount(col, q, K) : (col ? K + 1 : K)
    hfx = pb.Lx / X; hfy = pb.Ly / Y; h = 2max(hfx, hfy)
    xy = [(pb.x0 + I * hfx, pb.y0 + J * hfy) for I in 0:X, J in 0:Y]
    geo = [(p[1], p[2], 1.0, 0.0, 1.0) for p in xy]
    ext = pb.exact === nothing ? nothing : [pb.exact(p...) for p in xy]
    value(f, I, J) = ext === nothing ? 0.0 : ext[I+1, J+1][_fieldIdx(f)]
    sideOf(x, y) = iface.phi(x, y) < 0 ? 1 : 2
    n = length(gr.nodes)
    mult = !any(==(:free), bc)
    Is = Int[]; Js = Int[]; Vs = Float64[]; b = zeros(n + mult)
    jumps = Dict{Tuple{Int,Int},Any}(); nCut = Ref(0)
    function jumpAt(I, J)          # cached per row node
        get!(jumps, (I, J)) do
            nCut[] += 1
            x = xy[I+1, J+1]; fx = iface.foot(x...)
            (xΓ=(fx[1], fx[2]), J=iface.exactFit === nothing ?
                interfaceFit(iface, gr, xy, (fx[1], fx[2]), fx[3], fx[4], h, sideOf) :
                (iface.exactFit((fx[1], fx[2]), fx[3]), zeros(30, 0), Int[]))
        end
    end
    for (row, (f, I, J)) in enumerate(gr.nodes)
        comp = f === :p ? 0 : _component(f)
        terms = f === :vx ? XMOM : f === :vy ? YMOM : CONT
        sr = sideOf(xy[I+1, J+1]...); η = iface.eta[sr]
        for (fld, kind, s, D, fn) in terms
            av = gr.avail[fld]
            qx = (kind === :flux && s == 1) + (D == 1); qy = (kind === :flux && s == 2) + (D == 2)
            nx = pickNodes(av[1], I, nodeN(I in av[1], qx), X)
            ny = pickNodes(av[2], J, nodeN(J in av[2], qy), Y)
            rec = numRecipe(kind, s, D, nx, ny, nothing, nothing, W)
            scale = (kind === :flux ? (s == 1 ? hfx : hfy) : 1.0) * (D == 1 ? hfx : D == 2 ? hfy : 1.0)
            for (db, ws) in rec
                c = sum(w for (_, w, _) in ws) * fn(η, 1.0, 0.0, 1.0) / scale
                iszero(c) && continue
                Im, Jm = I + db[1], J + db[2]
                col = gr.id[fld][Im+1, Jm+1]
                sm = sideOf(xy[Im+1, Jm+1]...)
                ratio = (iface.zext && sm != sr && fld !== :p) ? iface.eta[sm] / η : 1.0
                if col > 0
                    push!(Is, row); push!(Js, col); push!(Vs, c * ratio)
                else
                    b[row] -= c * ratio * value(fld, Im, Jm)
                end
                if sm != sr                          # extension: + (P_row − ratio P_other)(x_m)
                    col > 0 || error("interface too close to a wall")
                    jr = jumpAt(I, J); xΓ = jr.xΓ; (c0, G, cols) = jr.J
                    δ = (xy[Im+1, Jm+1][1] - xΓ[1], xy[Im+1, Jm+1][2] - xΓ[2])
                    off = fld === :vx ? 0 : fld === :vy ? 6 : 12
                    ords = fld === :p ? _PO : _VO
                    e = zeros(30)
                    for (k, o) in enumerate(ords)
                        K_ = _kern2(δ, o)
                        e[(sr-1)*15+off+k] += K_; e[(sm-1)*15+off+k] -= ratio * K_
                    end
                    wts = c * (transpose(e) * G)
                    for (k, cl) in enumerate(cols)
                        iszero(wts[k]) || (push!(Is, row); push!(Js, cl); push!(Vs, wts[k]))
                    end
                    b[row] -= c * dot(e, c0)
                end
            end
        end
        if comp > 0                                  # body force of the row's side
            av = gr.avail[f]
            nx = pickNodes(av[1], I, K + 1, X); ny = pickNodes(av[2], J, K + 1, Y)
            Γ = sum(sum(w for (_, w, _) in ws) for (_, ws) in numRecipe(:rem, 0, 0, nx, ny, nothing, nothing, W))
            b[row] += Γ * iface.g[sr][comp]
        end
    end
    pidx = [k for (k, nd) in enumerate(gr.nodes) if nd[1] === :p]
    if mult
        for k in pidx
            push!(Is, k); push!(Js, n + 1); push!(Vs, 1.0); push!(Is, n + 1); push!(Js, k); push!(Vs, 1.0)
        end
        b[n+1] = ext === nothing ? 0.0 : sum(value(:p, gr.nodes[k][2], gr.nodes[k][3]) for k in pidx)
    end
    A = sparse(Is, Js, Vs, n + mult, n + mult)
    ctl = SparseArrays.UMFPACK.get_umfpack_control(Float64, Int)
    ctl[SparseArrays.UMFPACK.JL_UMFPACK_PIVOT_TOLERANCE] = 1.0
    ctl[SparseArrays.UMFPACK.JL_UMFPACK_SYM_PIVOT_TOLERANCE] = 1.0
    x = lu(A; control=ctl) \ b
    res = norm(A * x - b) / max(norm(b), 1e-300)
    res < 1e-8 || error("sparse solve failed: relative residual $res")
    (sol=x[1:n], gr=gr, xy=xy, geo=geo, ext=ext, pb=pb, K=K, W=W, A=A, b=b, ncut=nCut[])
end
