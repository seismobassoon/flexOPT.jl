# 2-D SH, welded interface: Nitsche-OPT, the 2-D scalar version of dev/cutCells/nitsche3D (same formulation, nothing in src/ changed).
#   A (φ ≤ 0), n from A to B, [u] = u_A - u_B, {F} = (μ_A∇u_A + μ_B∇u_B)/2:
#     A:  K_A u_A - ∮W{F}·n - θ/2 ∮ μ_A ∂_nW [u] + γ M ∮W[u]          B:  K_B u_B + ∮W{F}·n - θ/2 ∮ μ_B ∂_nW [u] - γ M ∮W[u]
#   u_A beyond Γ, u_B before Γ: two-sided continuation X_A, X_B of the nodal values (jump conditions built in); global matrix X' M X.
# The rows are linear in the cell moments and in the nodal material values: one table per recipe block (kept in outputs/cache).
include(joinpath(EF_DIR, "lib", "cutSH.jl"))
const N_EQ = "lab2D_SH_div"; const N_Δ = (1.0, 1.0, 0.5)

"Rows of one integrand as a table: coefficient [material point, stencil point, cell, a, b] of the moment ∫ s₁ᵃ s₂ᵇ, per material variable."
struct RowTable; T::Vector{Matrix{Float64}}; off::Vector{NTuple{2,Int}}; tl::Vector{Int}; moff::Vector{NTuple{2,Int}}; cells::Vector{NTuple{2,Int}}; p::Int; end
function boundaryScheme(kind::Symbol, params, base; axis=1)
    g(k, d) = flexOPT._opt_paramget(params, k, d); mode = Symbol(g(:taylorInverseMode, :hierarchical_constrained))
    trial = (orderBtime=params["orderBtime"], orderBspace=params["orderBspace"], pointsInSpace=params["pointsInSpace"], pointsInTime=params["pointsInTime"], nuGeometryMode=:middle, nuCentre=nothing, exactTaylorTotalDegree=nothing)
    TO, TOc = flexOPT.TaylorOptions(params["fieldItpl"], params["supplementaryOrder"]), flexOPT.TaylorOptions(params["materItpl"], params["supplementaryOrder"])
    eq, _ = flexOPT.famousEquations(params["famousEquationType"])
    if kind === :flux; ex = Tuple(flexOPT.weakTermGroups(flexOPT.naturalWeakForm(eq))[ntuple(d -> d == axis ? 1 : 0, 3)]); o = zeros(Int, 3)
    else; ex = (eq.vars[1] * eq.fields[1],); o = [kind === :testgrad && d == axis ? 1 : 0 for d in 1:3]; end
    b, geo = flexOPT._cutCellBlock(merge(eq, (exprs=ex,)), trial, TO, TOc, SVector(params["Δ"]), mode, o)
    geo.pointsShape == base.pointsShape || error("boundary block: other stencil"); return b
end
function rowTable(blocks, sc)
    off = [Tuple(Int.(pt[1:2])) .- Tuple(sc.ν[1:2]) for pt in vec(collect(sc.pointsIndices))]; tl = [Int(pt[end]) for pt in vec(collect(sc.pointsIndices))]; moff = unique(off); im = [findfirst(==(o), moff) for o in off]
    p = maximum(size(q, 6) - 1 for b in blocks for q in b.spacePieces); cells = unique([(b.cellOffsets[1][i], b.cellOffsets[2][j]) for b in blocks for i in eachindex(b.cellOffsets[1]), j in eachindex(b.cellOffsets[2])] |> vec)
    P = length(off); nm = length(moff); basis = vec([(c, a, b) for c in eachindex(cells), a in 0:p, b in 0:p]); T = [zeros(nm * P, length(basis)) for _ in 1:2]
    for bl in blocks
        en = flexOPT._blockEntries(bl, 2); ci = CartesianIndices(Tuple(length.(bl.cellOffsets))); L = size(bl.C, 2); C = reshape(bl.C, P, :); Cc = reshape(bl.Cc, P, :)
        w = [Float64(flexOPT.Symbolics.value(flexOPT.Symbolics.substitute(nd, Dict(bl.vars[i] => Float64(i == v) for i in 1:2)))) for nd in bl.alphaNodes, v in 1:2]
        Threads.@threads for q in eachindex(basis)
            c, a, b = basis[q]; mo = Dict(K => zeros(p + 1, p + 1) for K in ci); hit = false
            for K in ci; (bl.cellOffsets[1][K[1]], bl.cellOffsets[2][K[2]]) == cells[c] && (mo[K][a+1, b+1] = 1.0; hit = true); end; hit || continue
            tab = flexOPT._spatialTable(bl, mo, ci); all(iszero, tab) && continue
            for v in 1:2; S = zeros(L * size(bl.Cc, 3), L * size(bl.C, 3)); any(!=(0), w[:, v]) || continue
                for iα in eachindex(en); e = en[iα]; (w[iα, v] == 0 || isempty(e.rows)) && continue; flexOPT._accumulateS!(S, e.rows, e.cols, e.factors .* w[iα, v], e.spatial, tab); end
                out = Cc * S * C'; for p2 in 1:P, p1 in 1:P; T[v][im[p1]+(p2-1)*nm, q] += out[p1, p2]; end
            end
        end
    end
    return RowTable(T, off, tl, moff, cells, p)
end
const N_TABLES = Dict{Symbol,Any}()
"Tables of a scheme: vol, flux (x, z), value, testgrad (x, z); divided by ΣΓ as the volume recipe."
function nitscheTables(s::Symbol)
    get!(N_TABLES, s) do
        par = efParams(N_EQ, s, N_Δ); f = joinpath(EF_CACHE, "nitscheSH_$(s)_$(bytes2hex(sha1(repr(sort(collect(par); by=first)) * EF_ENGINE * "n1"))[1:10]).jld2")
        if !isfile(f)
            sc = cutScheme(s); cs = 1 / efRecipe(N_EQ, s, N_Δ)["ΣΓraw"]; mk(b) = (t = rowTable(b, sc); foreach(x -> (x .*= cs), t.T); Dict(string(k) => getfield(t, k) for k in fieldnames(RowTable)))
            t0 = time(); d = Dict("vol" => mk(sc.lhs), ["flux$d" => mk([boundaryScheme(:flux, par, sc; axis=d)]) for d in 1:2]..., "value" => mk([boundaryScheme(:value, par, sc)]), ["tgrad$d" => mk([boundaryScheme(:testgrad, par, sc; axis=d)]) for d in 1:2]...)
            println("   tables ", s, " built in ", round(time() - t0), " s"); jldsave(f; d)
        end
        Dict(k => RowTable((v[string(n)] for n in fieldnames(RowTable))...) for (k, v) in JLD2.load(f, "d"))
    end
end
"Add rows (three time levels) at `nodes`: mom(cell) = moments (s-basis) or nothing; mats = (grid1, grid2) of the block's material variables."
function addRows!(out, t::RowTable, mom, nodes, mats, dims; w=1.0, rowof=identity, colshift=0)
    n1, n2 = dims; P = length(t.off); nm = length(t.moff); nc = length(t.cells); q = zeros(nc * (t.p + 1)^2)
    for (i, j) in nodes
        fill!(q, 0.0); hit = false
        for (c, o) in enumerate(t.cells); m = mom((i + o[1], j + o[2])); m === nothing && continue; hit = true; for b in 0:t.p, a in 0:t.p; q[c+nc*(a+(t.p+1)*b)] = m[a+1, b+1]; end; end; hit || continue
        co = zeros(P); for v in 1:2; mats[v] === nothing && continue; M = reshape(t.T[v] * q, nm, P); for (k, o) in enumerate(t.moff); x = mats[v][clamp(i + o[1], 1, n1), clamp(j + o[2], 1, n2)]; co .+= x .* view(M, k, :); end; end
        r = i + (j - 1) * n1
        for k in 1:P; a, b = i + t.off[k][1], j + t.off[k][2]; (1 <= a <= n1 && 1 <= b <= n2 && co[k] != 0) || continue; I, J, V = out[4-t.tl[k]]; push!(I, r); push!(J, a + (b - 1) * n1 + colshift); push!(V, w * co[k]); end
    end
end
"Moments ∫_Γ s₁ᵃ s₂ᵇ {1, n₁, n₂} dΓ of a cell (Γ linear on the Kuhn triangles, as the volume moments)."
function boundaryMoments(φc, p)
    B = [zeros(p + 1, p + 1) for _ in 1:3]; nq = p + 1; E = eigen(SymTridiagonal(zeros(nq), [k / sqrt(4k^2 - 1) for k in 1:nq-1])); x = (E.values .+ 1) ./ 2; g = E.vectors[1, :] .^ 2
    for vs in flexOPT.kuhnSimplices(2)
        V = [SVector{2,Float64}(Float64.(v)) for v in vs]; f = [Float64(φc[CartesianIndex(Tuple(v) .+ 1)]) for v in vs]; ins = findall(<=(0.0), f); ou = findall(>(0.0), f); (isempty(ins) || isempty(ou)) && continue
        c = [V[i] + (f[i] / (f[i] - f[o])) * (V[o] - V[i]) for i in ins for o in ou]; l = norm(c[2] - c[1]); l < 1e-14 && continue
        n = normalize(permutedims(hcat(V[2] - V[1], V[3] - V[1])) \ SVector(f[2] - f[1], f[3] - f[1]))
        for k in 1:nq; y = c[1] + x[k] * (c[2] - c[1]); s = 2 .* y .- 1; for b in 0:p, a in 0:p; v = l * g[k] * s[1]^a * s[2]^b; B[1][a+1, b+1] += v; B[2][a+1, b+1] += v * n[1]; B[3][a+1, b+1] += v * n[2]; end; end
    end
    return B
end
Base.@kwdef struct NOpt; γ::Float64 = 10.0; θ::Float64 = 1.0; q::Int = 2; radius::Float64 = q + 1.5; sigma::Float64 = 2.0; terms::Bool = true; band::Float64 = 5.0; end
# polynomials Σ a_ij xⁱ zʲ, i + j ≤ q. Products are truncated at degree q.
nEx(q) = [(i, j) for i in 0:q for j in 0:q-i]
_ev(ex, x) = [x[1]^e[1] * x[2]^e[2] for e in ex]
function _mulMat(c, ex, id); M = zeros(length(ex), length(ex)); for (k, (i, j)) in enumerate(ex), (l, (a, b)) in enumerate(ex); r = get(id, (i + a, j + b), 0); r > 0 && (M[r, k] += c[l]); end; return M; end
function _dMat(ex, id, d); M = zeros(length(ex), length(ex)); for (k, e) in enumerate(ex); e[d] > 0 && (M[id[d == 1 ? (e[1] - 1, e[2]) : (e[1], e[2] - 1)], k] = e[d]); end; return M; end
"""
p_b = T p_a in the frame (n, τ) of a foot point: [Lᵏu] = 0 and [μ ∂_n Lᵏu] = 0 on n = 0, L = ∇·(μ∇)/ρ (straight Γ). They fix all the coefficients.
ma, mb = (μ, 1/ρ), each given by its local polynomial (variable media).
"""
function jumpMap(q, ma, mb)
    ex = nEx(q); nb = length(ex); id = Dict(e => k for (k, e) in enumerate(ex)); Dn, Dt = _dMat(ex, id, 1), _dMat(ex, id, 2)
    cond(m) = begin; R = Vector{Float64}[]; Lk = Matrix(1.0I, nb, nb); Mμ, Mb = _mulMat(m[1], ex, id), _mulMat(m[2], ex, id); Fn = Mμ * Dn; Lo = Mb * (Dn * Fn + Dt * Mμ * Dt)
        for k in 0:q÷2; for j in 0:q-2k; push!(R, Lk[id[(0, j)], :]); end; Q = Fn * Lk; for j in 0:q-2k-1; push!(R, Q[id[(0, j)], :]); end; Lk = Lo * Lk; end; permutedims(reduce(hcat, R)); end
    return cond(mb) \ cond(ma)
end
"Coefficients (degree q basis) of a grid function around c in the frame n: quadratic fit on 5 × 5 nodes, constant if uniform."
function _localPoly(A, c, n, ex)
    n1, n2 = size(A); i0, j0 = clamp(round(Int, c[1]), 3, n1 - 2), clamp(round(Int, c[2]), 3, n2 - 2); v = [A[i, j] for i in i0-2:i0+2 for j in j0-2:j0+2]; o = zeros(length(ex)); k0 = findfirst(==((0, 0)), ex)
    if maximum(v) - minimum(v) <= 1e-12 * maximum(abs, v); o[k0] = v[1]; return o; end
    e2 = nEx(min(2, maximum(first, ex))); f(a, b) = ((a - c[1]) * n[1] + (b - c[2]) * n[2], -(a - c[1]) * n[2] + (b - c[2]) * n[1])
    x = reduce(vcat, [_ev(e2, f(i, j))' for i in i0-2:i0+2 for j in j0-2:j0+2]) \ v; for (k, e) in enumerate(e2); o[findfirst(==(e), ex)] = x[k]; end; return o
end
"""
Regions 1 … R separated by nested interfaces φ₁ ≥ φ₂ ≥ …: region 1 = {φ₁ ≤ 0}, region r = {φ_{r-1} > 0, φ_r ≤ 0}, region R = {φ_{R-1} > 0}. They may be closer than a cell,
not cross. Continuation of u_r to a node J of region o: u_r(J) = u(J) + (p_r - p_o)(J); the polynomials of all the regions around are ONE set of unknowns linked by
the jump maps, fitted to the nodal values of every region.
"""
function continuations(φs, dims, h, reg, mats, o::NOpt)
    n1, n2 = dims; nR = length(φs) + 1; ex = nEx(o.q); nb = length(ex); Rr = ceil(Int, o.radius) + 1; L(i, j) = i + (j - 1) * n1; inv_ = [1 ./ m.ρ for m in mats]
    cols = [(i, j) for j in 1:n2 for i in 1:n1 if any(φ -> abs(φ((i - 1) * h, (j - 1) * h)) <= (o.band + 1) * h * 1.5, φs)]; nt = max(1, min(4Threads.nthreads(), length(cols))); parts = Vector{Any}(undef, nt)
    Threads.@threads for it in 1:nt; local I, J, V, amp, i, j, s, x, ft, y, c, near, P, via; I = [Int[] for _ in 1:nR]; J = [Int[] for _ in 1:nR]; V = [Float64[] for _ in 1:nR]; amp = 0.0
        for q in it:nt:length(cols); i, j = cols[q]; s = reg[i, j]; s == 0 && continue; x = ((i - 1) * h, (j - 1) * h); ft = [abs(φ(x...)) <= 4 * (o.band + 1) * h ? footPoint(φ, x) : nothing for φ in φs]
            for t in 1:nR; t == s && continue; via = t > s ? (s:t-1) : (t:s-1); all(k -> ft[k] !== nothing && abs(ft[k][3]) <= o.band * h, via) || continue
                y = ft[t > s ? s : s - 1][1]; c = (y[1] / h + 1, y[2] / h + 1); near = [k for k in eachindex(φs) if k in via || (ft[k] !== nothing && (f = footPoint(φs[k], y); abs(f[3]) <= o.radius * h))]
                near = minimum(near):maximum(near); any(k -> ft[k] === nothing, near) && (near = via); P = Dict{Int,Matrix{Float64}}(near[1] => Matrix(1.0LinearAlgebra.I, nb, nb))         # local cartesian basis at c, region near[1]
                for k in near; f = footPoint(φs[k], y); cc = (f[1][1] / h + 1, f[1][2] / h + 1); n = f[2]; T = jumpMap(o.q, (_localPoly(mats[k].μ, cc, n, ex), _localPoly(inv_[k], cc, n, ex)), (_localPoly(mats[k+1].μ, cc, n, ex), _localPoly(inv_[k+1], cc, n, ex)))
                    G = frameMap(ex, c, cc, n); P[k+1] = (G \ (T * G)) * P[k]; end
                a0, b0 = round.(Int, c); pts = [(a, b) for a in max(1, a0 - Rr):min(n1, a0 + Rr) for b in max(1, b0 - Rr):min(n2, b0 + Rr) if hypot(a - c[1], b - c[2]) <= o.radius && haskey(P, reg[a, b])]
                w = [exp(-hypot(a - c[1], b - c[2])^2 / (2o.sigma^2)) for (a, b) in pts]; length(pts) >= nb || error("continuation: too few nodes at $((i, j))")
                B = reduce(vcat, [(_ev(ex, (a - c[1], b - c[2]))' * P[reg[a, b]]) .* w[k] for (k, (a, b)) in enumerate(pts)]); W = vec((_ev(ex, (i - c[1], j - c[2]))' * (P[t] - P[s])) * pinv(B)) .* w
                push!(I[t], L(i, j)); push!(J[t], L(i, j)); push!(V[t], 1.0); for (k, (a, b)) in enumerate(pts); push!(I[t], L(i, j)); push!(J[t], L(a, b)); push!(V[t], W[k]); end; amp = max(amp, sum(abs, W))
            end
        end; parts[it] = (I, J, V, amp); end
    N = n1 * n2; own(r) = [L(i, j) for j in 1:n2 for i in 1:n1 if reg[i, j] == r || (r == 1 && reg[i, j] == 0)]
    return [(k = own(r); sparse([k; [p[1][r] for p in parts]...], [k; [p[2][r] for p in parts]...], [ones(length(k)); [p[3][r] for p in parts]...], N, N)) for r in 1:nR], maximum(p[4] for p in parts)
end
"Coefficients about c (cartesian) -> coefficients in the frame (n, τ) at cc, by interpolation (exact for degree q)."
function frameMap(ex, c, cc, n)
    q = maximum(first, ex); X = [(a - q / 2, b - q / 2) for a in 0:q for b in 0:q]; F = reduce(vcat, [_ev(ex, ((x[1] - cc[1] + c[1]) * n[1] + (x[2] - cc[2] + c[2]) * n[2], -(x[1] - cc[1] + c[1]) * n[2] + (x[2] - cc[2] + c[2]) * n[1]))' for x in X])
    return F \ reduce(vcat, [_ev(ex, x)' for x in X])
end
function _threadRows!(o, t, mom, nodes, mats, dims; kw...)
    isempty(nodes) && return; nt = max(1, min(4Threads.nthreads(), length(nodes))); parts = [[(Int[], Int[], Float64[]) for _ in 1:3] for _ in 1:nt]
    Threads.@threads for it in 1:nt; addRows!(parts[it], t, mom, nodes[it:nt:end], mats, dims; kw...); end; for q in parts, l in 1:3, e in 1:3; append!(o[l][e], q[l][e]); end
end
"Simulation with the welded interfaces φs; mats[r] = (μ, ρ) grids of region r EXTENDED over the whole grid. `sea`: level set > 0 in the solid, ≤ 0 in the water (traction-free sea floor: ghosts of src/cutCells); region 1 then starts at the sea floor."
function nitscheSim(D::Disc, φs::Vector, mats::Vector, s::Symbol; opt=NOpt(), factor=true, sea=nothing)
    dims = (D.g.nx, D.g.nz); n1, n2 = dims; N = D.n; T = nitscheTables(s); p = maximum(t.p for t in values(T)); nR = length(mats); ms = [(m = scaled(D, x.μ; ρ=x.ρ); (m["ρ"], m["μ"])) for x in mats]
    LS = [flexOPT.levelSetFromFunction(r -> φ(r[1], r[2]), (collect((0:n1-1) .* D.h), collect((0:n2-1) .* D.h))) for φ in φs]; G = [flexOPT.CutCellGeometry(l; maxDegree=p) for l in LS]
    reg = [1 + count(l -> l.φ[i, j] > 0, LS) for i in 1:n1, j in 1:n2]; ax = (collect((0:n1-1) .* D.h), collect((0:n2-1) .* D.h)); sea === nothing || (l0 = flexOPT.levelSetFromFunction(r -> sea(r[1], r[2]), ax); G0 = flexOPT.CutCellGeometry(l0; maxDegree=p); m0 = Dict(Tuple(c) => flexOPT._sMoments(m) for (c, m) in G0.moments); reg[l0.φ .<= 0] .= 0); full = flexOPT._sMoments(flexOPT.fullCellMoments(2, p)); mo = [Dict(Tuple(c) => flexOPT._sMoments(m) for (c, m) in g.moments) for g in G]
    st(k, c) = k == 0 ? (sea === nothing ? Int8(0) : G0.state[clamp(c[1], 1, n1 - 1), clamp(c[2], 1, n2 - 1)]) : k == nR ? Int8(1) : G[k].state[clamp(c[1], 1, n1 - 1), clamp(c[2], 1, n2 - 1)]
    function rm(r, c); local a, b, q; a, b = st(r - 1, c), st(r, c); (b == 0 || a == 1) && return nothing; a == 0 && b == 1 && return full; q(k, z) = z == 2 ? get(k == 0 ? m0 : mo[k], c, full) : z == 1 ? full : zero(full); return q(r, b) - q(r - 1, a); end
    inr = [(i, j) for j in 2:n2-1 for i in 2:n1-1]; Mt = [spzeros(nR * N, nR * N) for _ in 1:3]; one_ = ones(dims); trip() = [(Int[], Int[], Float64[]) for _ in 1:3]; put(o, r) = [sparse(o[t][1] .+ (r - 1) * N, o[t][2], o[t][3], nR * N, nR * N) for t in 1:3]; nΓ = 0
    for r in 1:nR
        K = lightMatrices(D, Dict("ρ" => ms[r][1], "μ" => ms[r][2])); keep = zeros(N); cut = NTuple{2,Int}[]
        for g in inr; f = 0; e = 0; for a in -1:0, b in -1:0; c = (g[1] + a, g[2] + b); x, y = st(r - 1, c), st(r, c); (y == 0 || x == 1) ? (e += 1) : (x == 0 && y == 1) && (f += 1); end; f == 4 ? (keep[g[1]+(g[2]-1)*n1] = 1) : e == 4 || push!(cut, g); end
        o = trip(); _threadRows!(o, T["vol"], c -> rm(r, c), cut, ms[r], dims); q = put(o, r); for t in 1:3; a, b, v = findnz(Diagonal(keep) * K[t]); Mt[t] += sparse(a .+ (r - 1) * N, b .+ (r - 1) * N, v, nR * N, nR * N) + sparse(o[t][1] .+ (r - 1) * N, o[t][2] .+ (r - 1) * N, o[t][3], nR * N, nR * N); end
    end
    for k in eachindex(φs)
        ls = LS[k]; bm = Dict{NTuple{2,Int},Vector{Matrix{Float64}}}(); for j in 1:n2-1, i in 1:n1-1; f = ls.φ[i:i+1, j:j+1]; (all(<=(0), f) || all(>(0), f)) || (bm[(i, j)] = boundaryMoments(f, p)); end; mb(e) = c -> haskey(bm, c) ? bm[c][e] : nothing
        Γn = sort(unique([(c[1] + a, c[2] + b) for c in keys(bm) for a in 0:1 for b in 0:1 if 2 <= c[1] + a <= n1 - 1 && 2 <= c[2] + b <= n2 - 1])); nΓ += length(Γn); opt.terms || continue; M̄ = max.(ms[k][2], ms[k+1][2])
        for r in (k, k + 1); oB = trip(); sg = r == k ? 1.0 : -1.0
            for f in (k, k + 1), d in 1:2; _threadRows!(oB, T["flux$d"], mb(1 + d), Γn, ms[f], dims; w=-sg / 2, colshift=(f - 1) * N); end
            for f in (k, k + 1); e = f == k ? 1.0 : -1.0; opt.γ == 0 || _threadRows!(oB, T["value"], mb(1), Γn, (M̄, nothing), dims; w=sg * opt.γ * e, colshift=(f - 1) * N)
                opt.θ == 0 || for d in 1:2; _threadRows!(oB, T["tgrad$d"], mb(1 + d), Γn, (ms[r][2], nothing), dims; w=-opt.θ / 2 * e, colshift=(f - 1) * N); end; end
            q = put(oB, r); for t in 1:3; Mt[t] += q[t]; end
        end
    end
    X, amp = continuations(φs, dims, D.h, reg, mats, opt); E = vcat(X...); sea === nothing || (g = flexOPT.ghostMapScalar(ax, reg .> 0, x -> footPoint(sea, x)); E = E * (g[1] * sparse(1:length(g[2]), g[2], ones(length(g[2])), length(g[2]), N))); edge = Set(edgeRows(D.g, 1)); free = [k for k in 1:N if !(k in edge) && reg[k] > 0]; E = E[:, free]; a = [droptol!(E' * Mt[t] * E, 1e-14 * maximum(abs, nonzeros(Mt[1]))) for t in 1:3]
    return (; sim=CutSim(a[1], a[2], a[3], factor ? lu(a[1]) : nothing, E, ones(nR * N), free, D.nt, D.dt, 0.0, nΓ), amp, reg, Mt, X)
end
nitscheSim(D::Disc, φ::Function, A, B, s::Symbol; kw...) = nitscheSim(D, Function[φ], [A, B], s; kw...)
"March; volume Γ at the source (further than a stencil from Γ)."
function marchN(T::CutSim, src, rec; nt=T.nt, u0=nothing, stop=1e10)
    n = length(T.free); pos = Dict(k => i for (i, k) in enumerate(T.free)); um, u = zeros(n), u0 === nothing ? zeros(n) : copy(u0); tr = zeros(length(rec), nt); ir = [pos[r] for r in rec]; g = Float64[]; b = zeros(n)
    for it in 2:nt-1
        mul!(b, T.A0, u, -1.0, 0.0); mul!(b, T.Am, um, -1.0, 1.0); for (k, w) in src; b[pos[k]] += w[it]; end
        up = T.F \ b; um, u = u, up; tr[:, it+1] = u[ir]; push!(g, norm(u - um)); g[end] < stop || break
    end
    return tr, g
end
