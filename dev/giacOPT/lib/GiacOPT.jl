# dev/giacOPT/lib/GiacOPT.jl  (Claude-authored, 18 Dec 2026)
#
# Prototype of the OPT recipe engine (src/motorsOPT/makeOPTrecette.jl) with Giac.jl
# as the computer-algebra layer instead of Symbolics.jl. src/ is not modified.
#
# What Giac does here (exactly, in rational arithmetic):
#   * reads the PDE in flux form (paper eq. 10): Φ_j (one entry per spatial
#     coordinate) and R_j, written as Giac expressions; the coefficients ϕ_mji, r_mji
#     are extracted by substituting the field by the Taylor kernels K_m (eq. 15)
#     and evaluating at the centre: ∂^m' K_m(0) = δ_mm'. No expression-tree walking,
#     and the outer divergence is never expanded (no ∇ϕ appears, as in the paper);
#   * builds the test functions W (B-splines by Cox-de Boor, or mixtures of them,
#     possibly with symbolic weights or knots) and their derivative;
#   * computes the 1-D moment integrals ⟨W^(δ), K_p' K_p⟩ (eq. 54, 60) from exact
#     antiderivatives;
#   * computes the hierarchical Taylor inverse C⋆ (eq. 25-26) with exact rref /
#     inverse (the exact pseudo-inverse is written here: Giac has no pinv);
#   * assembles A and Γ (eq. 57-58) as exact expressions in the nodal material values.
# Only the moment contraction C·M·Cᵀ (pure rational numbers, no symbol) is done in
# Julia with Rational{BigInt} matrices, because it is plain number crunching.
#
# Conventions copied from src (so that the two engines can be compared one to one):
# stencil nodes 1..P per coordinate, ν = (P-1)÷2+1 (time: P-1), single Taylor centre
# μ = μ' = (P+1)/2, Taylor orders 0..P-1+supplementaryOrder in every coordinate,
# exact set D0 = total degree ≤ min_d(P_d - 1), uniform supplementary weights
# (taylor_inverse_mode = :hierarchical_constrained), Δ = 1 (dimensionless recipe,
# paper eq. 30-31). Material values that do not depend on a coordinate are collapsed
# to index 1 along it (as varMmaker in src).

module GiacOPT

using Giac, LinearAlgebra

export FluxPDE, RecipeOptions, Segment1D, buildRecipe, hat, bspline, dirac, mixture,
       evaluateRecipe, stencil, gsubst, linearForm, parseq, qstr, evaluateTestFunction

const Q = Rational{BigInt}

# ------------------------------------------------------------------ conversions

"Giac literal of an exact rational."
qstr(q) = (q = Q(q); denominator(q) == 1 ? string(numerator(q)) : "($(numerator(q))/$(denominator(q)))")

"Julia Rational{BigInt} from a printed Giac rational (\"-5/7\", \"(-5)/7\", \"3\")."
function parseq(s::AbstractString)
    t = replace(strip(s), "(" => "", ")" => "", " " => "")
    if occursin('/', t)
        a, b = split(t, '/')
        return Q(parse(BigInt, a), parse(BigInt, b))
    end
    return Q(parse(BigInt, t))
end
parseq(g::GiacExpr) = parseq(string(g))

"Giac matrix from a Julia matrix of rationals."
gmat(M::AbstractMatrix) = giac_eval("[" * join(("[" * join(qstr.(M[i, :]), ",") * "]"
                                               for i in axes(M, 1)), ",") * "]")

"Julia Matrix{Rational{BigInt}} from a Giac matrix of rationals."
function jmat(G::GiacExpr)
    s = replace(string(G), "matrix" => "", " " => "")
    s == "[]" && return zeros(Q, 0, 0)
    rows = split(s[3:end-2], "],[")
    vals = [parseq.(split(r, ",")) for r in rows]
    return permutedims(reduce(hcat, vals))
end

# ------------------------------------------------------------------ exact linear algebra

"Pivot columns of a reduced row echelon form (Julia rationals)."
function pivots(R::Matrix{Q})
    piv = Int[]
    for i in axes(R, 1)
        j = findfirst(!iszero, R[i, :])
        j === nothing && break
        push!(piv, j)
    end
    return piv
end

"""
    gpinv(M) -> Matrix{Q}

Exact Moore-Penrose inverse through the rank factorisation M = F G
(F: pivot columns of M, G: non-zero rows of rref(M)), computed by Giac:
pinv(M) = Gᵀ (G Gᵀ)⁻¹ (Fᵀ F)⁻¹ Fᵀ.
"""
function gpinv(M::Matrix{Q})
    isempty(M) && return zeros(Q, size(M, 2), size(M, 1))
    R = jmat(invoke_cmd(:rref, gmat(M)))
    p = pivots(R)
    isempty(p) && return zeros(Q, size(M, 2), size(M, 1))
    F = gmat(M[:, p]); G = gmat(R[1:length(p), :])
    Ft = invoke_cmd(:tran, F); Gt = invoke_cmd(:tran, G)
    return jmat(Gt * invoke_cmd(:inv, G * Gt) * invoke_cmd(:inv, Ft * F) * Ft)
end

grank(M::Matrix{Q}) = isempty(M) ? 0 : Int(parseq(invoke_cmd(:rank, gmat(M))))

# ------------------------------------------------------------------ Taylor inverse (eq. 19-29)

"Taylor matrix T[l, η] = K_l(η) = Π_d η_d^l_d / l_d! (rows: orders, columns: nodes)."
function taylorMatrix(orders, nodes, μ)
    T = zeros(Q, length(orders), length(nodes))
    for (j, node) in enumerate(nodes), (i, e) in enumerate(orders)
        η = Q.(Tuple(node)) .- μ
        T[i, j] = prod(η[d]^e[d] // factorial(big(e[d])) for d in eachindex(e); init=Q(1))
    end
    return T
end

"""
    hierarchicalInverse(T, orders, P; exact_total_degree=nothing) -> C (nodes × orders)

Exact port of src exactHierarchicalTaylorPseudoInverse (paper eq. 25-26): the
downward-closed set D0 (total degree ≤ min_d(P_d-1) over the active coordinates) is
reproduced exactly, the supplementary orders are fitted (minimum norm, uniform
weights) inside the null space of the exact constraints.
"""
function hierarchicalInverse(T::Matrix{Q}, orders, P; exact_total_degree=nothing)
    active = findall(>(1), P)
    req = exact_total_degree === nothing ?
        (isempty(active) ? 0 : minimum(P[d] - 1 for d in active)) : exact_total_degree
    tdeg(e) = sum((e[d] for d in active); init=0)
    candidates = sort(findall(e -> tdeg(e) <= req, orders); by=i -> (tdeg(orders[i]), orders[i]))
    exact_rows = Int[]; selected = Set{Tuple}(); current = 0
    for row in candidates
        e = orders[row]
        all(d -> e[d] == 0 || ntuple(k -> e[k] - (k == d), length(e)) in selected, eachindex(e)) || continue
        r = grank(T[[exact_rows; row], :])
        r > current || continue
        push!(exact_rows, row); push!(selected, e); current = r
    end
    supp = setdiff(1:size(T, 1), exact_rows)
    T0 = T[exact_rows, :]
    C = zeros(Q, size(T, 2), size(T, 1))
    pinv0 = gpinv(T0)
    C[:, exact_rows] .= pinv0
    proj = Matrix{Q}(I, size(T, 2), size(T, 2)) - pinv0 * T0
    if !isempty(supp) && !iszero(proj)
        Th = T[supp, :]
        target = zeros(Q, length(supp), size(T, 1))
        for (r, g) in enumerate(supp); target[r, g] = 1; end
        C .+= gpinv(Th * proj) * (target - Th * C)
    end
    target0 = zeros(Q, length(exact_rows), size(T, 1))
    for (r, g) in enumerate(exact_rows); target0[r, g] = 1; end
    T0 * C == target0 || error("exact Taylor constraints not preserved")
    return C
end

# ------------------------------------------------------------------ test functions

"""
One numeric component of a 1-D test function, coordinates relative to ν (Δ = 1):
`kind = :pieces`: polynomial `pieces[k]` (Giac, in `y`) on [breaks[k], breaks[k+1]];
`kind = :dirac`: the Dirac distribution δ(y) (finite differences, paper eq. 38);
its derivative acts as ⟨δ^(k), f⟩ = (-1)^k f^(k)(0).
"""
struct Piece1D
    kind::Symbol
    breaks::Vector{Q}
    pieces::Vector{GiacExpr}
end

"""
A 1-D test function W = Σ_k coeffs[k] · components[k]: numeric components, coefficients
that are Giac expressions (numbers, or symbols such as a mixture weight `w`). The
recipe is then polynomial in those symbols: the contraction is done per component.
"""
struct TestFamily1D
    components::Vector{Piece1D}
    coeffs::Vector{String}
end

const Y = Ref{GiacExpr}()
yvar() = (isassigned(Y) || (Y[] = giac_eval("y")); Y[])

"B-spline of degree length(knots)-2 on numeric `knots` (relative to ν), Cox-de Boor in Giac."
function bspline(knots)
    t = Q.(collect(knots)); issorted(t) || throw(ArgumentError("knots must be sorted"))
    p = length(t) - 2
    p >= 0 || throw(ArgumentError("a B-spline needs at least two knots"))
    y = yvar()
    g(q) = giac_eval(qstr(q))
    pieces = GiacExpr[]
    for k in 1:length(t)-1
        t[k+1] == t[k] && continue
        B = [giac_eval(i == k ? "1" : "0") for i in 1:p+1]          # degree 0 on [t_k, t_k+1]
        for r in 1:p
            B = [begin
                    term = giac_eval("0")
                    t[i+r] != t[i] && (term = term + (y - g(t[i])) / g(t[i+r] - t[i]) * B[i])
                    t[i+r+1] != t[i+1] && (term = term + (g(t[i+r+1]) - y) / g(t[i+r+1] - t[i+1]) * B[i+1])
                    term
                 end for i in 1:p+1-r]
        end
        push!(pieces, invoke_cmd(:normal, B[1]))
    end
    return TestFamily1D([Piece1D(:pieces, unique(t), pieces)], ["1"])
end

"Hat of half-width a (degree-1 B-spline, knots -a, 0, a)."
hat(a=1) = bspline([-a, 0, a])

"Dirac test function at ν: with it, the OPT recipe is a collocation (finite differences)."
dirac() = TestFamily1D([Piece1D(:dirac, Q[0], GiacExpr[])], ["1"])

"∫ component (exact rational)."
function integral(c::Piece1D)
    c.kind === :dirac && return Q(1)
    return sum(parseq(definite(c.pieces[k], c.breaks[k], c.breaks[k+1])) for k in eachindex(c.pieces))
end

"∫ W as a Giac string (may contain the symbolic coefficients)."
integralString(W::TestFamily1D) =
    join(("($(c))*($(qstr(integral(p))))" for (c, p) in zip(W.coeffs, W.components)), "+")

"""
    mixture(weights, Ws)

W = Σ wᵢ Wᵢ/∫Wᵢ: each member normalised to unit integral (paper Sec. 3, src
testFunctionMoments.jl). Weights: numbers or Giac strings, e.g. ["1-w", "w"]: the
recipe then stays symbolic in w.
"""
function mixture(weights, Ws::Vector{TestFamily1D})
    comps = Piece1D[]; coeffs = String[]
    for (w, W) in zip(weights, Ws)
        wstr = w isa AbstractString ? w : qstr(w)
        norm = integralString(W)
        for (c, p) in zip(W.coeffs, W.components)
            push!(comps, p)
            push!(coeffs, string(giac_eval("normal(($wstr)*($c)/($norm))")))
        end
    end
    return TestFamily1D(comps, coeffs)
end

"∫ f(y) dy on [a, b] from the exact antiderivative (eq. 60)."
function definite(f::GiacExpr, a, b)
    F = giac_eval("int($(f),y)")
    return giac_eval("normal(subst($F,y,$(qstr(b)))-subst($F,y,$(qstr(a))))")
end

"Value of W at y (relative to ν), for plots; symbols must be given in `params`."
function evaluateTestFunction(W::TestFamily1D, yv; params=Dict{String,Any}())
    s = Q(0) * 0.0
    total = 0.0
    for (c, p) in zip(W.coeffs, W.components)
        p.kind === :dirac && continue
        cv = Float64(parseq(giac_eval("normal(subst($c, [$(join(keys(params), ","))], [$(join(qstr.(values(params)), ","))]))")))
        isempty(params) && (cv = Float64(parseq(giac_eval(c))))
        for k in eachindex(p.pieces)
            if p.breaks[k] <= yv <= p.breaks[k+1]
                total += cv * Float64(parseq(giac_eval("subst($(p.pieces[k]),y,$(qstr(rationalize(BigInt, yv))))")))
                break
            end
        end
    end
    return total
end

"""
    moments1D(c, ν, μ, a, b, pmax; δmax=1) -> I[δ+1, p'+1, p+1] (Rational{BigInt})

⟨c^(δ)(y-ν), K_p'(y-μ) K_p(y-μ)⟩ on [ν+a, ν+b] ∩ supp(c) (a, b relative to ν,
`nothing` = unbounded), node coordinates absolute (1..P). μ is the centre of the local
reconstruction (shared by field and material).
"""
function moments1D(c::Piece1D, ν, μ, a, b, pmax; δmax=1)
    I = zeros(Q, δmax + 1, pmax + 1, pmax + 1)
    y = yvar()
    if c.kind === :dirac
        ((a === nothing || a <= 0) && (b === nothing || 0 <= b)) || return I
        for δ in 0:δmax, pp in 0:pmax, p in 0:pmax
            K = giac_eval("(y-($(qstr(μ))))^$(pp+p)/($(factorial(big(pp)))*$(factorial(big(p))))")
            dK = δ == 0 ? K : invoke_cmd(:diff, K, y, δ)
            I[δ+1, pp+1, p+1] = (-1)^δ * parseq(giac_eval("normal(subst($dK,y,$(qstr(ν))))"))
        end
        return I
    end
    for k in eachindex(c.pieces)
        lo = a === nothing ? c.breaks[k] : max(c.breaks[k], Q(a))
        hi = b === nothing ? c.breaks[k+1] : min(c.breaks[k+1], Q(b))
        lo < hi || continue
        for δ in 0:δmax
            Wk = δ == 0 ? c.pieces[k] : invoke_cmd(:diff, c.pieces[k], y, δ)
            Wabs = giac_eval("subst($(Wk),y,y-($(qstr(ν))))")      # W(y - ν)
            for pp in 0:pmax, p in 0:pmax
                K = giac_eval("(y-($(qstr(μ))))^$(pp+p)/($(factorial(big(pp)))*$(factorial(big(p))))")
                I[δ+1, pp+1, p+1] += parseq(definite(invoke_cmd(:normal, Wabs * K), ν + lo, ν + hi))
            end
        end
    end
    return I
end

# ------------------------------------------------------------------ PDE in flux form

"""
    FluxPDE(; coords, fields, materials, flux, rem, sources, force, spatial)

L_j u = Σ_s ∂_s Φ_js + R_j (paper eq. 10), F_j f = force_j.
* `coords`: coordinate names, e.g. ["x","y","t"];
* `spatial`: indices of the coordinates that carry the outer divergence (default:
  every coordinate but "t");
* `fields`, `sources`: names; written in the expressions as u(x,y,t), f(x,y,t);
* `materials`: name => names of the coordinates it depends on (ρ => ["x","y"],
  a constant or a parameter such as ω => []). Written as plain symbols (rho).
* `flux[j]`: one Giac string per spatial coordinate ("0" if absent);
* `rem[j]`, `force[j]`: Giac strings.
"""
Base.@kwdef struct FluxPDE
    coords::Vector{String}
    fields::Vector{String}
    materials::Vector{Pair{String,Vector{String}}}
    flux::Vector{Vector{String}}
    rem::Vector{String}
    sources::Vector{String}
    force::Vector{String}
    spatial::Vector{Int} = findall(!=("t"), coords)
end

"""
Coefficient of ∂^m u_i in expression `expr` (exact, by substitution of the Taylor
kernel K_m for u_i and 0 for the other unknowns, at the centre).
"""
function coefficientOf(expr::String, unknowns, i, m, coords)
    # The kernel is put into the text before Giac parses it: in several variables
    # Giac turns diff(u(x,t),t) into the positional diff(u,1)(x,t) at parse time,
    # which neither subst(u(x,t)=...) nor a lambda substitution evaluates.
    args = join(coords, ",")
    K = join(("$(c)^$(m[d])/$(factorial(big(m[d])))" for (d, c) in enumerate(coords)), "*")
    e = expr
    for (k, u) in enumerate(unknowns)
        call = Regex("\\b" * u * "\\(" * replace(args, "," => "\\s*,\\s*") * "\\)")
        e = replace(e, call => "(" * (k == i ? K : "0") * ")")
    end
    return giac_eval("normal(subst($e, [$args], [$(join(fill("0", length(coords)), ","))]))")
end

"One term of the weak form: (sign, test-function derivative δ, field i, m, ϕ)."
struct WeakTerm
    sign::Int
    δ::Vector{Int}
    i::Int
    m::Vector{Int}
    ϕ::GiacExpr
end

"""
Natural weak form (eq. 37): -⟨∂_s W, Φ_js⟩ + ⟨W, R_j⟩, split into terms
ϕ ∂^m u_i, for every multi-index m with m_d ≤ mmax.
"""
function weakTerms(exprsFlux, exprsRem, unknowns, coords, spatial, mmax)
    n = length(coords)
    terms = WeakTerm[]
    for m in CartesianIndices(Tuple(fill(mmax + 1, n))), i in eachindex(unknowns)
        mv = collect(Tuple(m)) .- 1
        for (s, d) in enumerate(spatial)
            (exprsFlux === nothing || exprsFlux[s] == "0") && continue
            ϕ = coefficientOf(exprsFlux[s], unknowns, i, mv, coords)
            string(ϕ) == "0" && continue
            δ = zeros(Int, n); δ[d] = 1
            push!(terms, WeakTerm(-1, δ, i, mv, ϕ))
        end
        exprsRem == "0" && continue
        ϕ = coefficientOf(exprsRem, unknowns, i, mv, coords)
        string(ϕ) == "0" || push!(terms, WeakTerm(1, zeros(Int, n), i, mv, ϕ))
    end
    return terms
end

# ------------------------------------------------------------------ recipe

"""
    Segment1D(a, b, nodes)

Part [ν+a, ν+b] of the support of W (`nothing` = unbounded) on which the field and the
material are reconstructed from the stencil nodes ν + `nodes` (offsets), about their
midpoint. The default, one unbounded segment with every stencil node, is the OPT
recipe of the paper (and of src). Two segments [-1,0] with nodes [-1,0] and [0,1]
with nodes [0,1] give the piecewise-linear (P1) reconstruction of Galerkin FEM; a
single segment [0,1] at ν = 1 is a boundary row with W clipped by the domain edge.
"""
struct Segment1D
    a::Union{Nothing,Q}
    b::Union{Nothing,Q}
    nodes::Vector{Int}
end
Segment1D(a, b, nodes) = Segment1D(a === nothing ? nothing : Q(a), b === nothing ? nothing : Q(b), collect(nodes))

Base.@kwdef struct RecipeOptions
    points::Vector{Int}                       # P_d per coordinate
    supplementaryOrder::Int = 0
    testFunctions::Union{Nothing,Vector{TestFamily1D}} = nothing   # default: hat per coordinate
    segments::Union{Nothing,Vector{Vector{Segment1D}}} = nothing   # default: one per coordinate
    nu::Union{Nothing,Vector{Int}} = nothing  # test-function node (default: src convention)
    mmax::Int = 2                             # highest derivative order looked for, per coordinate
    exact_total_degree::Union{Nothing,Int} = nothing
end

"Name of the nodal value of material `name` at stencil node `node` (collapsed)."
function nodeSymbol(name, deps, coords, node)
    idx = [c in deps ? node[d] : 1 for (d, c) in enumerate(coords)]
    return name * "_" * join(idx, "_")
end

"""
    buildRecipe(pde, opts) -> NamedTuple

A[j][i][ν'] and Γ[j][k][ν'] (eq. 57-58) as Giac expressions in the nodal material
values (symbols `rho_2_1`, ...) and in the symbols of the test functions (mixture
weights), plus the intermediate objects.

For each combination of segments (one per coordinate) the local Taylor inverse C⋆ is
computed on the sub-stencil, and for each combination of test-function components the
numeric moment matrix M is contracted, w = C M Cᵀ (Rational{BigInt}); the symbolic
coefficients of the components multiply w only in the final Giac assembly.
"""
function buildRecipe(pde::FluxPDE, opts::RecipeOptions)
    coords = pde.coords; n = length(coords); P = opts.points
    length(P) == n || throw(DimensionMismatch("one point count per coordinate"))
    timeIndex = findfirst(==("t"), coords)
    ν = opts.nu === nothing ?
        [d == timeIndex && P[d] > 1 ? P[d] - 1 : (P[d] - 1) ÷ 2 + 1 for d in 1:n] : copy(opts.nu)
    nodes = vec(collect(CartesianIndices(Tuple(P))))
    linear = LinearIndices(Tuple(P))
    segs = opts.segments === nothing ?
        [[Segment1D(nothing, nothing, collect(1:P[d]) .- ν[d])] for d in 1:n] : opts.segments
    Ws = opts.testFunctions === nothing ? [hat() for _ in 1:n] : opts.testFunctions
    for d in 1:n, s in segs[d]
        all(k -> 1 <= ν[d] + k <= P[d], s.nodes) || throw(ArgumentError("segment nodes outside the stencil"))
    end
    timings = Dict{String,Float64}("taylor" => 0.0, "moments" => 0.0)

    # ---- per combination of segments: C⋆ embedded in the full stencil, and moments
    combos = map(vec(collect(CartesianIndices(Tuple(length.(segs)))))) do sc
        sd = [segs[d][sc[d]] for d in 1:n]
        Psub = [length(s.nodes) for s in sd]
        absnodes = [ν[d] .+ sort(sd[d].nodes) for d in 1:n]
        μ = [sum(Q.(absnodes[d])) / length(absnodes[d]) for d in 1:n]
        subnodes = vec(collect(CartesianIndices(Tuple(Psub))))
        orders = vec([Tuple(I) .- 1 for I in CartesianIndices(Tuple(Psub .+ opts.supplementaryOrder))])
        local Cfull
        timings["taylor"] += @elapsed begin
            T = taylorMatrix(orders, [CartesianIndex(Tuple(absnodes[d][s[d]] for d in 1:n)) for s in subnodes], μ)
            Csub = hierarchicalInverse(T, orders, Psub; exact_total_degree=opts.exact_total_degree)
            Cfull = zeros(Q, length(nodes), length(orders))
            for (r, s) in enumerate(subnodes)
                Cfull[linear[CartesianIndex(Tuple(absnodes[d][s[d]] for d in 1:n))], :] .= Csub[r, :]
            end
        end
        pmax = Psub .- 1 .+ opts.supplementaryOrder
        local mom
        timings["moments"] += @elapsed begin
            mom = [[moments1D(c, ν[d], μ[d], sd[d].a, sd[d].b, pmax[d]; δmax=(d in pde.spatial ? 1 : 0))
                    for c in Ws[d].components] for d in 1:n]
        end
        (C=Cfull, orders=orders, mom=mom, pmax=pmax, μ=μ)
    end

    local lhsTerms, rhsTerms
    timings["terms"] = @elapsed begin
        lhsTerms = [weakTerms(pde.flux[j], pde.rem[j], pde.fields, coords, pde.spatial, opts.mmax)
                    for j in eachindex(pde.rem)]
        rhsTerms = [weakTerms(nothing, pde.force[j], pde.sources, coords, pde.spatial, opts.mmax)
                    for j in eachindex(pde.force)]
    end

    materialNames = first.(pde.materials)
    function nodalϕ(ϕ::GiacExpr, η)
        isempty(materialNames) && return string(ϕ)
        syms = [nodeSymbol(name, deps, coords, Tuple(η)) for (name, deps) in pde.materials]
        return "subst($(ϕ), [$(join(materialNames, ","))], [$(join(syms, ","))])"
    end

    componentCombos = vec(collect(CartesianIndices(Tuple(length.(getfield.(Ws, :components))))))
    coeffString = Dict(kc => begin
            cs = [Ws[d].coeffs[kc[d]] for d in 1:n]
            all(==("1"), cs) ? "1" : join(("($c)" for c in cs if c != "1"), "*")
        end for kc in componentCombos)

    # w_kc[η', ν'] = Σ_segments C M_kc Cᵀ (eq. 57), M_kc[l', l] = Π_d I_d,kc_d[δ_d, l'_d, l_d - m_d]
    function weights(term)
        out = Dict{CartesianIndex,Matrix{Q}}()
        for cb in combos, kc in componentCombos
            L = length(cb.orders)
            M = zeros(Q, L, L)
            for (b, l) in enumerate(cb.orders)
                all(d -> l[d] >= term.m[d], 1:n) || continue
                for (a, lp) in enumerate(cb.orders)
                    M[a, b] = prod(cb.mom[d][kc[d]][term.δ[d]+1, lp[d]+1, l[d]-term.m[d]+1] for d in 1:n)
                end
            end
            iszero(M) && continue
            w = cb.C * M * transpose(cb.C)
            out[kc] = haskey(out, kc) ? out[kc] + w : w
        end
        return out
    end

    function assemble(terms, nunknowns)
        parts = [[String[] for _ in nodes] for _ in 1:nunknowns]
        for term in terms
            wk = weights(term)
            isempty(wk) && continue
            for b in eachindex(nodes), a in eachindex(nodes)
                pieces = String[]
                for (kc, w) in wk
                    iszero(w[a, b]) && continue
                    cs = coeffString[kc]
                    push!(pieces, cs == "1" ? qstr(w[a, b]) : "($cs)*$(qstr(w[a, b]))")
                end
                isempty(pieces) && continue
                push!(parts[term.i][b], "$(term.sign)*(" * join(pieces, "+") * ")*($(nodalϕ(term.ϕ, nodes[a])))")
            end
        end
        return [[isempty(parts[i][b]) ? giac_eval("0") : giac_eval("normal(" * join(parts[i][b], "+") * ")")
                 for b in eachindex(nodes)] for i in 1:nunknowns]
    end
    local A, Γ
    timings["assembly"] = @elapsed begin
        A = [assemble(lhsTerms[j], length(pde.fields)) for j in eachindex(lhsTerms)]
        Γ = [assemble(rhsTerms[j], length(pde.sources)) for j in eachindex(rhsTerms)]
    end
    return (A=A, Γ=Γ, nodes=nodes, ν=ν, combos=combos, testFunctions=Ws, segments=segs,
            lhsTerms=lhsTerms, rhsTerms=rhsTerms, timings=timings, pde=pde)
end

# ------------------------------------------------------------------ reading a recipe

"""
    stencil(r, A; j=1, i=1) -> Vector{Pair{NTuple,GiacExpr}}

Non-zero coefficients of row j, unknown i of `A` (`r.A` or `r.Γ`), keyed by the
offset of the node from ν.
"""
function stencil(r, A; j=1, i=1)
    out = Pair{NTuple{length(r.ν),Int},GiacExpr}[]
    for (b, node) in enumerate(r.nodes)
        e = A[j][i][b]
        string(e) == "0" && continue
        push!(out, (Tuple(node) .- Tuple(r.ν)) => e)
    end
    return out
end

"Giac substitution of symbols by values (numbers or Giac strings), normalised."
gsubst(e, pairs::AbstractDict) = isempty(pairs) ? e :
    giac_eval("normal(subst($(e), [$(join(keys(pairs), ","))], [$(join((v isa AbstractString ? v : qstr(v) for v in values(pairs)), ","))]))")

"""
    linearForm(e, symbols) -> (constant, weights)

e = constant + Σ weights[k] symbols[k] (exact); error if e is not affine in them.
"""
function linearForm(e, symbols::Vector{String})
    zero = Dict(s => 0 for s in symbols)
    c = parseq(gsubst(e, zero))
    w = [parseq(gsubst(giac_eval("diff($(e),$(s))"), zero)) for s in symbols]
    for s in symbols
        string(giac_eval("normal(diff(diff($(e),$(s)),$(s)))")) == "0" || error("not affine in $s")
    end
    return c, w
end

"""
    evaluateRecipe(recipe, value) -> (A, Γ) as Rational{BigInt} arrays

Substitute every nodal material symbol by `value(materialIndex, collapsedNode)`;
A[j, i, node], Γ[j, k, node].
"""
function evaluateRecipe(r, value)
    pde = r.pde
    names = String[]; vals = String[]
    for (k, (name, deps)) in enumerate(pde.materials), node in r.nodes
        s = nodeSymbol(name, deps, pde.coords, Tuple(node))
        s in names && continue
        idx = Tuple(c in deps ? node[d] : 1 for (d, c) in enumerate(pde.coords))
        push!(names, s); push!(vals, qstr(value(k, idx)))
    end
    ev(e) = isempty(names) ? parseq(e) :
        parseq(giac_eval("normal(subst($(e), [$(join(names, ","))], [$(join(vals, ","))]))"))
    A = [ev(r.A[j][i][b]) for j in eachindex(r.A), i in eachindex(pde.fields), b in eachindex(r.nodes)]
    Γ = [ev(r.Γ[j][k][b]) for j in eachindex(r.Γ), k in eachindex(pde.sources), b in eachindex(r.nodes)]
    return A, Γ
end

end # module
