# dev/cutCells/nitsche3D/nitsche3D.jl   (Claude, 21 Dec 2026, asked by N. Fuji: "Nitsche-OPT en 3-D, important pour Rawil")
#
# Welded interface Γ_I between two elastic materials, 3-D, time domain, OPT3 / OPT5, matrix-free. Same formulation as the
# 1-D test of 20 Dec 2026 (dev/cutCells/boundaryMoments, bar1D.jl): each side keeps its own field, material and cut rows, and
# the two sides are joined by the symmetric Nitsche terms written with the ingredients of the OPT rows:
#   rows of A (φ_I ≤ 0, normal n from A to B), [u] = u_A - u_B, {F} = (F_A(u_A) + F_B(u_B)) / 2:
#     A:  K_A u_A - ∮ W {F}·n - θ/2 ∮ σ_A(W)n·[u] + γ M ∮ W·[u]        B:  K_B u_B + ∮ W {F}·n - θ/2 ∮ σ_B(W)n·[u] - γ M ∮ W·[u]
#   * K: cut-cell volume rows of each side; ∮ W F_d n_d: the block of ∂_d W with the test derivative lowered by one, contracted
#     with the boundary moments ∫_Γ s^a n_d; ∮ W u and ∮ ∂_d W u n_c: the block of u (no derivative) with test order 0 / 1.
#   * Γ_h: zero set of φ_I linear on the Kuhn tetrahedra, i.e. the boundary of the volume moments of src/cutCells/cellMoments.jl.
#   * other side of Γ: continuation of each field by a two-sided least-squares fit under the jump conditions [u] = 0, [σ·n] = 0,
#     [∇·σ/ρ] = 0 (jointWeights3D; option :own = one-sided fit as in bar1D.jl: exact too, but unstable in time in 3-D, README),
#     transposed test side: the row of side s at a
#     node owned by the other side is sent back to the nodes of side s with the same weights.
# Nothing in src/ changes. The rows of the nodes near Γ_I enter flexOPT.mfBuild as cut rows; the transposed rows are appended to
# the ghost slots (gA, gL, gT) of the MFOperator, so that the CPU and GPU marches run unchanged.
using SparseArrays, LinearAlgebra, StaticArrays, Printf, Serialization
using DrWatson: datadir
include(joinpath(@__DIR__, "..", "cutRowsRecipe.jl"))

"CutCellScheme whose l.h.s. blocks are the boundary integrands: :flux (axis d), :value, :testgrad (axis d)."
function boundaryScheme3D(params::Dict, base, kind::Symbol; axis::Int=1)
    get_(k, d) = flexOPT._opt_paramget(params, k, d)
    mode = Symbol(get_(:taylorInverseMode, get_(:taylor_inverse_mode, :hierarchical_constrained)))
    trial = (orderBtime=params["orderBtime"], orderBspace=params["orderBspace"], pointsInSpace=params["pointsInSpace"],
        pointsInTime=params["pointsInTime"], nuGeometryMode=:middle, nuCentre=get_(:nuCentre, nothing),
        exactTaylorTotalDegree=get_(:exactTaylorTotalDegree, nothing))
    TOμ = flexOPT.TaylorOptions(params["fieldItpl"], params["supplementaryOrder"])
    TOμᶜ = flexOPT.TaylorOptions(params["materItpl"], params["supplementaryOrder"])
    eqL, _ = flexOPT.famousEquations(params["famousEquationType"])
    Δ = SVector(params["Δ"])
    if kind === :flux
        groups = flexOPT.weakTermGroups(flexOPT.naturalWeakForm(eqL))
        key = ntuple(d -> d == axis ? 1 : 0, 4)
        exprs = Tuple(groups[key]); order = zeros(Int, 4)
    else            # ρ u_i without derivative; ρ is the first material variable (set to 1 or to the penalty)
        exprs = ntuple(i -> eqL.vars[1] * eqL.fields[i], 3)
        order = [kind === :testgrad && d == axis ? 1 : 0 for d in 1:4]
    end
    b, g = flexOPT._cutCellBlock(merge(eqL, (exprs=exprs,)), trial, TOμ, TOμᶜ, Δ, mode, order)
    g.pointsShape == base.pointsShape || error("boundary block: stencil $(g.pointsShape) ≠ $(base.pointsShape)")
    deg = maximum(size(p, 6) - 1 for p in b.spacePieces)
    B = flexOPT.CutCellBlock
    if kind !== :flux       # three identical scalar blocks: component 1 only
        k = findall(i -> b.alphaExpr[i] == 1 && b.alphaField[i] == 1, eachindex(b.alphaNodes))
        b = B(b.alphaNodes[k], b.alphaExpr[k], b.alphaField[k], b.vars, b.table[:, :, k], b.tableμ, b.tableμᶜ, b.C, b.Cc,
            b.spacePieces, b.cellOffsets, b.timeIntegral, b.NExpr, b.NField)
    end
    # no force block (the src contraction always evaluates one: made empty)
    P = size(b.C, 1); one_ = ones(Int32, 4, 1)
    none = B(Any[], Int[], Int[], b.vars, zeros(Int32, 10, 0, 0), one_, one_, zeros(P, 1, 1), zeros(P, 1, 1),
        [zeros(1, 1, 1, 1, 1, 1) for _ in 1:3], [[0] for _ in 1:3], zeros(1, 1, 1, 1), 3, 3)
    flexOPT.CutCellScheme(params, [b], none, base.pointsShape, base.pointsIndices, base.ν, base.nSpace, max(deg, base.maxDegree))
end

"The seven boundary schemes (flux and test gradient per axis, value), cached on disk (they depend on the recipe only)."
function boundarySchemes3D(params, base)
    key = string(hash(sort([(k, string(v)) for (k, v) in params if k != "recipe_backend"])); base=16)
    file = datadir("dev/cutCells/nitsche3D", "boundarySchemes_v2_$(key).jls")
    if isfile(file)
        try; return deserialize(file); catch err; println("  boundary schemes: cache not readable, rebuilt"); end
    end
    t = @elapsed out = (flux=[boundaryScheme3D(params, base, :flux; axis=d) for d in 1:3], value=boundaryScheme3D(params, base, :value),
        tgrad=[boundaryScheme3D(params, base, :testgrad; axis=d) for d in 1:3])
    mkpath(dirname(file)); serialize(file, out)
    @printf("  boundary schemes built in %.0f s\n", t)
    out
end

# Gauss rule on a triangle (collapsed square), positive weights, exact for total degree 3p; ∫ = 2|T| Σ w f. (21 Dec 2026: replaces the
# Grundmann-Möller rule, whose ~10⁴ points with alternating weights made tilted interfaces slow for OPT5, p = 13.)
const _TRI_RULES = Dict{Int,Tuple{Matrix{Float64},Vector{Float64}}}(); const _TRI_LOCK = ReentrantLock()
triangleRule(p) = lock(_TRI_LOCK) do
    get!(_TRI_RULES, p) do
        n = cld(3p + 2, 2); E = eigen(SymTridiagonal(zeros(n), [k / sqrt(4k^2 - 1) for k in 1:n-1]))
        x = (E.values .+ 1) ./ 2; g = E.vectors[1, :] .^ 2                      # Gauss-Legendre on [0, 1]
        L = zeros(n^2, 3); w = zeros(n^2); q = 0
        for i in 1:n, j in 1:n; q += 1; u, v = x[i], x[j] * (1 - x[i]); L[q, :] .= (1 - u - v, u, v); w[q] = g[i] * g[j] * (1 - x[i]); end
        L, w
    end
end
function _addTriangle!(B::Vector{Array{Float64,3}}, Λ::Matrix{Float64}, w::Vector{Float64}, P, Q, R, J::Float64, n, p::Int)
    nq = length(w); pw = [ones(nq, p + 1) for _ in 1:3]
    for d in 1:3
        s = 2 .* (Λ[:, 1] .* P[d] .+ Λ[:, 2] .* Q[d] .+ Λ[:, 3] .* R[d]) .- 1
        for a in 1:p; pw[d][:, a+1] .= pw[d][:, a] .* s; end
    end
    M = zeros(p + 1, p + 1); W = zeros(nq, p + 1)
    for c in 1:p+1
        W .= (J .* w .* view(pw[3], :, c)) .* pw[2]; mul!(M, transpose(pw[1]), W)
        view(B[1], :, :, c) .+= M; for d in 1:3; view(B[1+d], :, :, c) .+= n[d] .* M; end
    end
end

"""
    cellBoundaryMoments3D(φcorners, p) -> (B0, B1, B2, B3)

∫_{Γ_h ∩ cell} s₁^a s₂^b s₃^c {1, n₁, n₂, n₃} dΓ (cell units, s = 2y − 1, n out of φ ≤ 0).
"""
function cellBoundaryMoments3D(φc::AbstractArray{<:Real,3}, p::Int)
    B = [zeros(p + 1, p + 1, p + 1) for _ in 1:4]
    Λ, w = triangleRule(p)
    for verts in flexOPT.kuhnSimplices(3)
        V = [SVector{3,Float64}(Float64.(v)) for v in verts]
        f = [Float64(φc[CartesianIndex(v .+ 1)]) for v in verts]
        ins = findall(<=(0.0), f); out = findall(>(0.0), f)
        (isempty(ins) || isempty(out)) && continue
        cr(i, j) = V[i] + (f[i] / (f[i] - f[j])) * (V[j] - V[i])
        tris = length(ins) == 1 ? [(cr(ins[1], out[1]), cr(ins[1], out[2]), cr(ins[1], out[3]))] :
               length(out) == 1 ? [(cr(ins[1], out[1]), cr(ins[2], out[1]), cr(ins[3], out[1]))] :
               (a = cr(ins[1], out[1]); b = cr(ins[1], out[2]); c = cr(ins[2], out[2]); d = cr(ins[2], out[1]); [(a, b, c), (a, c, d)])
        M = permutedims(hcat(V[2] - V[1], V[3] - V[1], V[4] - V[1]))
        n = normalize(M \ SVector(f[2] - f[1], f[3] - f[1], f[4] - f[1]))
        for (P, Q, R) in tris
            area = norm(cross(Q - P, R - P)) / 2
            area < 1e-15 && continue
            _addTriangle!(B, Λ, w, P, Q, R, 2area, n, p)
        end
    end
    B
end

"Rows of `scheme` with per-cell moments `mom(cell)` at `nodes`, uniform material `mat`: computed once per configuration, translated."
function dedupRows3D(scheme, mom, nodes, mat, stub; label="")
    N = 3; shape = stub.spaceShape; LI = LinearIndices(shape); NF = stub.NField
    models = [fill(Float64(m), shape) for m in mat]
    νs = CartesianIndex(Tuple(scheme.ν[1:N]))
    stencil = unique([CartesianIndex(Tuple(Int.(pt[1:N]))) - νs for pt in scheme.pointsIndices])
    cellOff = unique(vec([CartesianIndex(ntuple(d -> b.cellOffsets[d][K[d]], N))
        for b in vcat(scheme.lhs, [scheme.rhs]) for K in CartesianIndices(Tuple(length(o) for o in b.cellOffsets))]))
    ids = Dict{Any,Int}()                                       # content of a cell -> small integer (cheap keys)
    idOf(c) = get!(ids, round.(mom(c); sigdigits=12), length(ids) + 1)
    groups = Dict{Any,Vector{CartesianIndex{N}}}()
    for G in nodes
        key = ([idOf(G + o) for o in cellOff], BitVector([checkbounds(Bool, LI, G + o) for o in stencil]))
        push!(get!(groups, key, CartesianIndex{N}[]), G)
    end
    reps = [first(v) for v in values(groups)]
    # general recipe (cutRowsRecipe.jl), FLEXOPT_ROWS_RECIPE=0: contraction of src
    t = @elapsed rr = get(ENV, "FLEXOPT_ROWS_RECIPE", "1") == "0" ? flexOPT._cutCellRowsWithMoments(scheme, mom, reps, models, stub) :
        cutCellRowsRecipe(scheme, mom, reps, mat, stub; verbose=false)
    out = (A=Dict{Int,Vector{Tuple{Int,Float64}}}(), L=Dict{Int,Vector{Tuple{Int,Float64}}}(), R=Dict{Int,Vector{Tuple{Int,Float64}}}())
    for members in values(groups), G in members, key in (:A, :L, :R)
        R0 = first(members); shift = LI[G] - LI[R0]
        for e in 1:NF
            row = (LI[R0] - 1) * NF + e
            getproperty(out, key)[row + shift * NF] = [(c + shift, v) for (c, v) in getproperty(rr, key)[row]]
        end
    end
    isempty(label) || @printf("    %-22s %6d nodes, %4d configurations, %.1f s\n", label, length(nodes), length(reps), t); flush(stdout)
    out
end

Base.@kwdef struct Nitsche3DOptions
    γ::Float64 = parse(Float64, get(ENV, "FLEXOPT_NITSCHE_GAMMA", "10"))
    θ::Float64 = parse(Float64, get(ENV, "FLEXOPT_NITSCHE_SYM", "1"))          # 1: symmetric term, 0: none
    q::Int = parse(Int, get(ENV, "FLEXOPT_NITSCHE_Q", "2"))                      # degree of the continuation
    radius::Float64 = parse(Float64, get(ENV, "FLEXOPT_NITSCHE_RADIUS", string(q + 1.5)))
    sigma::Float64 = parse(Float64, get(ENV, "FLEXOPT_NITSCHE_SIGMA", "2"))
    # continuation of a field beyond Γ: :joint = two-sided fit with the jump conditions (default), :own = one-sided LS
    cont::Symbol = Symbol(get(ENV, "FLEXOPT_NITSCHE_CONT", "joint"))
    terms::Bool = get(ENV, "FLEXOPT_NITSCHE_TERMS", "1") == "1"          # false: no Γ term at all (diagnosis)
end

"Least-squares continuation weights (degree q) at node J from the nodes of `own` around the foot point of J on Γ."
function lsWeights3D(J, xb, own, opt)
    ex = flexOPT._ghostExponents3(opt.q); R = ceil(Int, opt.radius) + 1; c0 = round.(Int, xb)
    pts = CartesianIndex{3}[]
    for o in CartesianIndices((-R:R, -R:R, -R:R))
        K = CartesianIndex(Tuple(c0)) + o
        checkbounds(Bool, own, K) && own[K] && sqrt(sum(abs2, Tuple(K) .- xb)) <= opt.radius && push!(pts, K)
    end
    length(pts) >= length(ex) || error("continuation at $J: $(length(pts)) nodes for $(length(ex)) monomials")
    V = reduce(vcat, [flexOPT._gMono3(Tuple(K), xb, ex)' for K in pts])
    w = [exp(-sum(abs2, Tuple(K) .- xb) / (2opt.sigma^2)) for K in pts]        # sqrt of exp(-(r/σ)²)
    row = (flexOPT._gMono3(Tuple(J), xb, ex)' * pinv(w .* V)) .* w'
    pts, vec(row)
end

"""
    jointWeights3D(J, s, xb, n, footc, ownA, ownB, mats, opt) -> (pts, W)

Two-sided continuation: value at node J (owned by the other side) of the field of side s,
    u_s(J) = u(J) + (p_s − p_o)(J),     (p_A, p_B) polynomials of degree q fitted to the nodal values of BOTH sides under
[u] = 0 and [σ·n] = 0 on Γ and, for q ≥ 2, [∇·σ/ρ] = 0 at the foot point (acceleration continuous). Equal materials: p_A = p_B,
the standard row is recovered. W: 3 × 3 npts (component of the value, component of the node value field-major).
"""
function jointWeights3D(J, s, xb, footn, ownA, ownB, mats, opt)
    q = opt.q; ex = flexOPT._ghostExponents3(q); nb = length(ex); R = ceil(Int, opt.radius) + 1; c0 = CartesianIndex(round.(Int, xb))
    ptsA = CartesianIndex{3}[]; ptsB = CartesianIndex{3}[]
    for o in CartesianIndices((-R:R, -R:R, -R:R))
        K = c0 + o
        (checkbounds(Bool, ownA, K) && sqrt(sum(abs2, Tuple(K) .- xb)) <= opt.radius) || continue
        ownA[K] ? push!(ptsA, K) : ownB[K] && push!(ptsB, K)
    end
    pts = vcat(ptsA, ptsB); np = length(pts); nA = length(ptsA)
    (nA >= nb && np - nA >= nb) || error("two-sided continuation at $J: $nA + $(np - nA) nodes for $nb monomials")
    mono(x) = flexOPT._gMono3(x, xb, ex); D(x, j) = flexOPT._gD3(x, xb, ex, j)
    D2(i, j) = [(e = collect(ex[k]); c = e[i]; e[i] -= 1; c == 0 ? 0.0 : (c *= e[j]; e[j] -= 1; (c != 0 && all(==(0), e)) ? Float64(c) : 0.0)) for k in 1:nb]   # at xb
    trac(m, x, n) = (T = zeros(3, 3nb); g = [D(x, j) for j in 1:3];
        for i in 1:3, a in 1:3
            blk = m[2] * n[i] .* g[a] .+ m[3] * n[a] .* g[i]
            a == i && (blk = blk .+ m[3] .* (n[1] .* g[1] .+ n[2] .* g[2] .+ n[3] .* g[3]))
            T[i, (a-1)*nb+1:a*nb] .= blk
        end; T)
    M̄ = max(mats[1][2] + 2mats[1][3], mats[2][2] + 2mats[2][3])
    # collocation of the conditions on Γ around the foot point
    n0 = footn(xb)[2]; t1 = normalize(cross(n0, abs(n0[1]) < 0.9 ? SVector(1.0, 0, 0) : SVector(0.0, 1, 0))); t2 = cross(n0, t1)
    rows = Matrix{Float64}[]
    for a in -q:q, b in -q:q
        abs(a) + abs(b) <= q || continue
        y, ny = footn(Tuple(SVector(xb...) + 0.7a * t1 + 0.7b * t2)); m = mono(y)'; Z = zeros(1, nb)
        C0 = [m Z Z; Z m Z; Z Z m]
        push!(rows, hcat(C0, -C0)); push!(rows, hcat(trac(mats[1], y, ny), -trac(mats[2], y, ny)) ./ M̄)
    end
    nc = 3 * ((q + 1) * (q + 2) ÷ 2) + 3 * (q * (q + 1) ÷ 2)              # independent conditions on a plane
    if q >= 2
        div(m) = (T = zeros(3, 3nb);
            for i in 1:3, a in 1:3; T[i, (a-1)*nb+1:a*nb] .= (m[2] + m[3]) .* D2(i, a) .+ (i == a ? m[3] .* (D2(1, 1) .+ D2(2, 2) .+ D2(3, 3)) : zeros(nb)); end; T ./ m[1])
        push!(rows, hcat(div(mats[1]), -div(mats[2])) ./ M̄); nc += 3
    end
    F = svd(reduce(vcat, rows); full=true); Z = F.V[:, nc+1:end]
    w = [exp(-sum(abs2, Tuple(K) .- xb) / (2opt.sigma^2)) for K in pts]
    B = zeros(3np, 6nb)
    for (i, K) in enumerate(pts), f in 1:3
        o = (i <= nA ? 0 : 3nb) + (f - 1) * nb
        B[i+(f-1)*np, o+1:o+nb] .= w[i] .* mono(Tuple(K))
    end
    m = mono(Tuple(J)); e = zeros(3, 6nb); sg = s == 1 ? 1.0 : -1.0
    for f in 1:3; e[f, (f-1)*nb+1:f*nb] .= sg .* m; e[f, 3nb+(f-1)*nb+1:3nb+f*nb] .= -sg .* m; end
    W = (e * Z) * pinv(B * Z) .* repeat(w, 3)'
    k = findfirst(==(J), pts)
    if k === nothing; push!(pts, J); W2 = zeros(3, 3np + 3); for f in 1:3; W2[:, (f-1)*(np+1)+1:(f-1)*(np+1)+np] .= W[:, (f-1)*np+1:f*np]; end; W = W2; np += 1; k = np; end
    for f in 1:3; W[f, (f-1)*np+k] += 1.0; end
    pts, W
end

"""
    nitscheInterface3D(params, scheme, axes, φI, foot, solid, matA, matB, stub; opt) -> named tuple

`φI(x, y, z)` ≤ 0 on side A; `foot(p)` = foot point (physical) on Γ_I; `solid`: material nodes (both sides); `matA`, `matB` =
(ρ, λ, μ) as given to the volume operator (scaled, per side). Returns `owner` (true = A), `nodes` (material nodes with
interface rows), `rows` (their complete rows, columns = whole grid) and the transposed rows `v` (A, L, R) with weights `vT`
= [(node, weight)...] and components `ve`.
"""
function nitscheInterface3D(params, scheme, axes, φI, foot, solid, matA, matB, stub; opt=Nitsche3DOptions(), raw=false, pre=nothing, planar=false,
                            schemes=boundarySchemes3D(params, scheme))
    shape = stub.spaceShape; NP = prod(shape); NF = 3; T = stub.timePointsUsedForOneStep
    LI = LinearIndices(shape); CI = CartesianIndices(shape)
    ls = flexOPT.levelSetFromFunction(r -> φI(r[1], r[2], r[3]), axes)
    φ = ls.φ
    ownA = solid .& (φ .<= 0); ownB = solid .& .!(φ .<= 0)
    flux, value, tgrad = schemes.flux, schemes.value, schemes.tgrad      # θ = 0: the test-gradient rows are computed, not used
    p = maximum(s.maxDegree for s in vcat(flux, [value, scheme], tgrad))
    geom = flexOPT.CutCellGeometry(ls; maxDegree=scheme.maxDegree)
    ps = scheme.maxDegree
    full = flexOPT.fullCellMoments(3, ps); fullS = flexOPT._sMoments(full); zeroS = zeros(ps + 1, ps + 1, ps + 1)
    volA = Dict(c => flexOPT._sMoments(m[1:ps+1, 1:ps+1, 1:ps+1]) for (c, m) in geom.moments)
    volB = Dict(c => flexOPT._sMoments(full .- m[1:ps+1, 1:ps+1, 1:ps+1]) for (c, m) in geom.moments)
    inG(c) = checkbounds(Bool, geom.state, c)
    side(c) = (c2 = CartesianIndex(clamp.(Tuple(c), 1, size(geom.state))); geom.state[c2])
    momV(s) = c -> (st = inG(c) ? geom.state[c] : side(c);                # outside the grid: as the volume, side of the edge cell
        st == 2 ? (inG(c) ? (s == 1 ? volA[c] : volB[c]) : fullS) : ((st == 1) == (s == 1) ? fullS : zeroS))
    # boundary moments of the cells crossed by Γ (same corner values: computed once)
    bm = Dict{CartesianIndex{3},Vector{Array{Float64,3}}}(); pat = Dict{Any,Vector{Array{Float64,3}}}()
    zeroB = zeros(p + 1, p + 1, p + 1)
    for c in CartesianIndices(size(φ) .- 1)
        φc = [φ[c + CartesianIndex(i, j, k)] for i in 0:1, j in 0:1, k in 0:1]
        (all(<=(0.0), φc) || all(>(0.0), φc)) && continue
        m = get!(() -> cellBoundaryMoments3D(φc, p), pat, Tuple(φc))
        maximum(abs, m[1]) > 1e-14 && (bm[c] = m)
    end
    momB(k) = c -> haskey(bm, c) ? bm[c][k] : zeroB
    # node sets
    supp = [CartesianIndex(o) for o in Iterators.product((-1:0), (-1:0), (-1:0))]
    νs = CartesianIndex(Tuple(scheme.ν[1:3]))
    sten = unique([CartesianIndex(Tuple(Int.(pt[1:3]))) - νs for pt in scheme.pointsIndices])
    onΓ = [G for G in CI if any(haskey(bm, G + o) for o in supp)]
    touches(G, s) = any(o -> (c = G + o; inG(c) && (geom.state[c] == 2 || (geom.state[c] == 1) == (s == 1))), supp)
    setΓ = Set(onΓ); own(s) = s == 1 ? ownA : ownB
    rowNodes = map(1:2) do s
        O = own(s); X = s == 1 ? ownB : ownA
        [G for G in CI if (O[G] && (G in setΓ || any(o -> checkbounds(Bool, LI, G + o) && X[G + o], sten))) || (X[G] && G in setΓ && touches(G, s))]
    end
    # rows on the pair of extended fields: columns (side - 1) NP NF + column
    mats = (matA, matB); M̄ = maximum(m[2] + 2m[3] for m in mats)
    onv = collect(onΓ)
    nonzero(k) = any(maximum(abs, m[1+k]) > 1e-14 for m in values(bm))
    if pre === nothing            # `pre`: the rows of a previous call with other options, same geometry and materials
        pre = (KR=[dedupRows3D(scheme, momV(s), rowNodes[s], mats[s], stub; label="volume, side $("AB"[s])") for s in 1:2],
            F=[[nonzero(d) ? dedupRows3D(flux[d], momB(1 + d), onv, mats[s], stub; label="flux d=$d, side $("AB"[s])") : nothing for d in 1:3] for s in 1:2],
            Vv=dedupRows3D(value, momB(1), onv, (1.0, 0.0, 0.0), stub; label="value"),
            S=[nonzero(c) ? dedupRows3D(tgrad[d], momB(1 + c), onv, (1.0, 0.0, 0.0), stub; label="test gradient d=$d n$c") : nothing for d in 1:3, c in 1:3])
    end
    KR, F, Vv, S = pre.KR, pre.F, pre.Vv, pre.S
    pairRow(s, G, e, key) = begin
        r = (LI[G] - 1) * NF + e; nc = key === :A ? NP * NF : NP * NF * (T - 1)
        out = Tuple{Int,Float64}[(c + (s - 1) * nc, v) for (c, v) in getproperty(KR[s], key)[r]]
        (G in setΓ && opt.terms) || return out
        sg = s == 1 ? 1.0 : -1.0
        for sf in 1:2, d in 1:3
            F[sf][d] === nothing && continue
            for (c, v) in getproperty(F[sf][d], key)[r]; push!(out, (c + (sf - 1) * nc, -sg * v / 2)); end
        end
        for (c0, v) in getproperty(Vv, key)[(LI[G] - 1) * NF + 1]
            c = c0 + (e - 1) * NP
            push!(out, (c, sg * opt.γ * M̄ * v)); push!(out, (c + nc, -sg * opt.γ * M̄ * v))
        end
        if opt.θ != 0
            λ, μ = mats[s][2], mats[s][3]; r1 = (LI[G] - 1) * NF + 1            # scalar blocks: component 1 of the row and of u
            add(d, c, i, w) = (S[d, c] === nothing || w == 0) ? nothing :
                for (col, v) in getproperty(S[d, c], key)[r1]
                    x = -opt.θ / 2 * w * v; push!(out, (col + (i - 1) * NP, x)); push!(out, (col + (i - 1) * NP + nc, -x))
                end
            for i in 1:3
                add(e, i, i, λ); add(i, e, i, μ)
                i == e && for k in 1:3; add(k, k, i, μ); end
            end
        end
        out
    end
    # continuation of each side: columns of the pair -> whole grid
    need = [falses(shape) for _ in 1:2]
    for s in 1:2, G in rowNodes[s]
        for o in sten; J = G + o; checkbounds(Bool, LI, J) || continue
            for sf in (G in setΓ ? (1:2) : (s:s)); need[sf][J] = true; end
        end
        need[s][G] = true
    end
    X = map(1:2) do s
        O = own(s); Oth = s == 1 ? ownB : ownA
        gh = [J for J in CI if need[s][J] && Oth[J]]
        W = Vector{Any}(undef, length(gh))
        toC(q) = ntuple(d -> (q[d] - axes[d][1]) / (axes[d][2] - axes[d][1]) + 1, 3); toP(c) = ntuple(d -> axes[d][1] + (c[d] - 1) * (axes[d][2] - axes[d][1]), 3)
        g3(x) = SVector((φI(x[1] + δ, x[2], x[3]) - φI(x[1] - δ, x[2], x[3])), (φI(x[1], x[2] + δ, x[3]) - φI(x[1], x[2] - δ, x[3])), (φI(x[1], x[2], x[3] + δ) - φI(x[1], x[2], x[3] - δ)))
        δ = 1e-3 * (axes[1][2] - axes[1][1])
        footn(c) = (q = foot(toP(c)); (toC(q), normalize(g3(q))))          # foot point (cell units) and unit normal A -> B
        memo = Dict{Any,Any}(); lk = ReentrantLock(); Rk = ceil(Int, opt.radius) + 3
        Threads.@threads for i in eachindex(gh)
            J = gh[i]; q = foot(ntuple(d -> axes[d][J[d]], 3))
            xb = ntuple(d -> (q[d] - axes[d][1]) / (axes[d][2] - axes[d][1]) + 1, 3)
            if opt.cont === :own
                pts, v = lsWeights3D(J, xb, O, opt); W[i] = (pts, kron(Matrix(1.0I, 3, 3), v'))
            else                                                       # same position and same owners around: same weights
                win = CartesianIndices((-Rk:Rk, -Rk:Rk, -Rk:Rk))
                key = (round.(xb .- Tuple(J); digits=9), round.(footn(xb)[2]; digits=9), opt.radius > 0 ?
                    hash([checkbounds(Bool, ownA, J + o) ? (ownA[J+o] ? 1 : ownB[J+o] ? 2 : 0) : 3 for o in win]) : 0)
                hit = lock(() -> get(memo, key, nothing), lk)
                if hit === nothing || !planar
                    pts, w = jointWeights3D(J, s, xb, footn, ownA, ownB, mats, opt)
                    lock(() -> (memo[key] = (pts .- Ref(J), w)), lk); W[i] = (pts, w)
                else
                    W[i] = (hit[1] .+ Ref(J), hit[2])
                end
            end
        end
        Dict(gh[i] => W[i] for i in eachindex(gh))
    end
    amp = maximum(maximum(sum(abs, w[2]; dims=2)) for s in 1:2 for w in values(X[s]))
    # sparse maps: (NP NF) columns of side s -> whole-grid columns
    Xs = map(1:2) do s
        I_, J_, V_ = Int[], Int[], Float64[]
        for J in CI
            if haskey(X[s], J)
                pts, W = X[s][J]; np = length(pts)
                for f in 1:3, fs in 1:3, (i, K) in enumerate(pts)
                    w = W[f, (fs-1)*np+i]; abs(w) > 1e-13 || continue
                    push!(I_, LI[J] + (f - 1) * NP); push!(J_, LI[K] + (fs - 1) * NP); push!(V_, w)
                end
            elseif need[s][J]                    # own node, or void node beyond the free surface (its σ·n = 0 ghost)
                for f in 1:3; push!(I_, LI[J] + (f - 1) * NP); push!(J_, LI[J] + (f - 1) * NP); push!(V_, 1.0); end
            end
        end
        sparse(I_, J_, V_, 3NP, 3NP)
    end
    XA = vcat(Xs...)
    XL = vcat((kron(sparse(1.0I, T - 1, T - 1), x) for x in Xs)...)
    list = [(s, G, e) for s in 1:2 for G in rowNodes[s] for e in 1:NF]
    function expand(key, Xk)          # columns = rows of `list`, on whole-grid columns
        parts = Vector{Any}(undef, length(list))
        Threads.@threads for j in eachindex(list); s, G, e = list[j]; parts[j] = pairRow(s, G, e, key); end
        I_ = Int[]; J_ = Int[]; V_ = Float64[]
        for (j, pr) in enumerate(parts), (c, v) in pr; push!(I_, c); push!(J_, j); push!(V_, v); end
        Mt = sparse(I_, J_, V_, size(Xk, 1), length(list))
        raw && return Mt
        out = sparse(transpose(Xk)) * Mt
        droptol!(out, 1e-13 * maximum(abs, nonzeros(out)))
    end
    SA = expand(:A, XA); SL = expand(:L, XL)
    @printf("  Nitsche 3-D: %d nodes on Γ, rows %d (A) + %d (B) nodes, %s continuation q = %d, radius %.1f: largest Σ|w| %.1f; %.0f future entries per row\n",
        length(onΓ), length(rowNodes[1]), length(rowNodes[2]), opt.cont, opt.q, opt.radius, amp, nnz(SA) / length(list))
    (; ownA, ownB, list, SA, SL, X, KR, LI, opt, NP, pre)
end

"Rows of the material nodes (Dicts merged into `rows` = cut rows given to mfBuild) and the list of these nodes."
function nitscheMergeRows!(rows, ni)
    nodes = CartesianIndex{3}[]
    col(S, j) = [(rowvals(S)[k], nonzeros(S)[k]) for k in nzrange(S, j)]
    for (j, (s, G, e)) in enumerate(ni.list)
        (s == 1 ? ni.ownA : ni.ownB)[G] || continue
        r = (ni.LI[G] - 1) * 3 + e
        haskey(rows.A, r) && error("node $G carries a free-surface cut row and an interface row: Γ_I too close to the free surface")
        rows.A[r] = col(ni.SA, j); rows.L[r] = col(ni.SL, j); rows.R[r] = ni.KR[s].R[r]
        e == 1 && push!(nodes, G)
    end
    nodes
end

"MFOperator with the transposed rows of the two sides appended to its ghost slots."
function nitscheAppendVoid(op, ni)
    NF = op.NF; Ns = length(op.pts); reduced = zeros(Int, op.NP); reduced[op.pts] .= 1:Ns
    js = [j for (j, (s, G, e)) in enumerate(ni.list) if !(s == 1 ? ni.ownA : ni.ownB)[G]]
    n0 = size(op.gT, 2); I_, J_, V_ = Int[], Int[], Float64[]
    gR = copy(flexOPT.MF_GHOST_R[]); n0 == 0 && empty!(gR)
    for (jj, j) in enumerate(js)
        s, G, e = ni.list[j]
        pts, W = ni.X[s][G]; np = length(pts)
        for fs in 1:3, (i, K) in enumerate(pts)
            w = W[e, (fs-1)*np+i]; abs(w) > 1e-13 && (push!(I_, (reduced[ni.LI[K]] - 1) * NF + fs); push!(J_, jj); push!(V_, w))
        end
        gR[n0+jj] = ni.KR[s].R[(ni.LI[G] - 1) * NF + e]
    end
    flexOPT.MF_GHOST_R[] = gR
    gT = sparse(I_, J_, V_, Ns * NF, length(js))
    f = Dict{Symbol,Any}(k => getfield(op, k) for k in fieldnames(typeof(op)))
    f[:gA] = hcat(op.gA, ni.SA[:, js]); f[:gL] = hcat(op.gL, ni.SL[:, js]); f[:gT] = hcat(op.gT, gT); f[:gv] = zeros(n0 + length(js))
    @printf("  Nitsche 3-D: %d transposed rows appended, gA nnz %.1f M, gL nnz %.1f M\n", length(js), nnz(f[:gA]) / 1e6, nnz(f[:gL]) / 1e6)
    flexOPT.MFOperator((f[k] for k in fieldnames(typeof(op)))...)
end

"Uncut stencils of the two materials, chosen by the side of each node (any interface geometry)."
function twoSideStencils(scheme, matA, matB, ownA, stub)
    sh = stub.spaceShape
    a, la = flexOPT.mfStencils(scheme, [fill(m, sh) for m in matA], sh, stub)
    b, lb = flexOPT.mfStencils(scheme, [fill(m, sh) for m in matB], sh, stub)
    lev = [ownA[I] ? la[I] : Int32(lb[I] + size(a.A, 4)) for I in CartesianIndices(sh)]
    flexOPT.MFStencils(a.off, cat(a.A, b.A; dims=4), cat(a.L, b.L; dims=5), cat(a.R, b.R; dims=5)), lev
end
