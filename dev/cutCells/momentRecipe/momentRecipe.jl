# dev/cutCells/momentRecipe/momentRecipe.jl   (Claude, 21 Dec 2026, asked by N. Fuji: "une recette généraliste, stockée quelque part,
# pour n'importe quel plan dans le cube")
# The OPT row of a cut node is LINEAR in the moments of its cells: row = T · m, with
#   m = ∫_{cell ∩ side} s1^a s2^b s3^c   for the cells under the test function (2 × 2 × 2 around ν),
#   T = fixed table (stencil point, field, equation, material variable; cell, a, b, c) of the scheme, independent of the geometry.
# T is computed once per equation and scheme and stored; the rows of all cut nodes are then one matrix product. No configuration
# dictionary: plane, curved patch, several planes in the cube differ only by m. Material uniform on each side (as the Nitsche rows).
#   ENV FLEXOPT_CUT_SCHEME=OPT3|OPT5; prints the size and time of T and compares with flexOPT._cutCellRowsWithMoments.
import Pkg; flexopt_root = abspath(joinpath(@__DIR__, "..", "..", "..")); Pkg.activate(flexopt_root; io=devnull)
include(joinpath(flexopt_root, "dev", "cutCells", "env.jl"))
using LinearAlgebra, StaticArrays, Printf, Random
BLAS.set_num_threads(1)

"Entries of one α as flexOPT._blockEntries (3-D), typed and threaded."
function alphaEntries(tab::Matrix{Int32}, tμ::Matrix{Int32}, tμᶜ::Matrix{Int32}, tint::Array{Float64,4}, L::Int, sh::NTuple{3,NTuple{4,Int}})
    nP = Threads.nthreads(); n = size(tab, 2); Pμ, Pμᶜ = size(tμ, 2), size(tμᶜ, 2); ns = prod.(sh)
    parts = [(Int[], Int[], Float64[], Int[]) for _ in 1:nP]
    lin(q, a, b, c, d) = a + q[1] * (b - 1 + q[2] * (c - 1 + q[3] * (d - 1)))
    Threads.@threads for ip in 1:nP
        R, C_, F, Sp = parts[ip]
        @inbounds for i in (n * (ip - 1)) ÷ nP + 1:(n * ip) ÷ nP
            all(q -> tab[q, i] > 0, 1:10) || continue
            lc = Int(tab[1, i]); l = Int(tab[2, i]); kt = tab[6, i]; lpt = tab[10, i]
            for mc in 1:Pμᶜ, m in 1:Pμ
                f = tint[lpt, kt, tμ[4, m], tμᶜ[4, mc]]; f == 0.0 && continue
                s = ntuple(d -> lin(sh[d], Int(tab[6+d, i]), Int(tab[2+d, i]), Int(tμ[d, m]), Int(tμᶜ[d, mc])), 3)
                push!(R, lc + (mc - 1) * L); push!(C_, l + (m - 1) * L); push!(F, f); push!(Sp, s[1] + ns[1] * (s[2] - 1 + ns[2] * (s[3] - 1)))
            end
        end
    end
    (rows=reduce(vcat, getindex.(parts, 1)), cols=reduce(vcat, getindex.(parts, 2)), factors=reduce(vcat, getindex.(parts, 3)), spatial=reduce(vcat, getindex.(parts, 4)))
end

"One α: sum factorisation, entries grouped by slot 3 then slot 2; axis 1, field coefficients, axis 2, axis 3. Function barrier."
function contractAlpha(rows::Vector{Int}, cols::Vector{Int}, factors::Vector{Float64}, spatial::Vector{Int}, c̄::Vector{Float64},
                       Cm::Matrix{Float64}, M1::Matrix{Float64}, M2::Matrix{Float64}, M3::Matrix{Float64}, ns::NTuple{3,Int})
    P, nc = size(Cm); n1, n2, n3 = size(M1, 1), size(M2, 1), size(M3, 1); g = ns[2] * ns[3]
    start = zeros(Int, g + 1)                                          # counting sort by (slot 2, slot 3)
    for k in eachindex(spatial); start[(spatial[k] - 1) ÷ ns[1] + 2] += 1; end
    start[1] = 1; cumsum!(start, start); pos = copy(start); perm = Vector{Int}(undef, length(spatial))
    for k in eachindex(spatial); q = (spatial[k] - 1) ÷ ns[1] + 1; perm[pos[q]] = k; pos[q] += 1; end
    acc = zeros(P * n1 * n2, n3); lk = ReentrantLock()
    Threads.@threads :dynamic for s3 in 1:ns[3]
        start[(s3-1)*ns[2]+1] == start[s3*ns[2]+1] && continue
        tmp = zeros(n1, nc); t1 = zeros(P, n1); t2 = zeros(P * n1, n2)
        for s2 in 1:ns[2]
            q = (s3 - 1) * ns[2] + s2; start[q] == start[q+1] && continue
            fill!(tmp, 0.0)
            @inbounds for kk in start[q]:start[q+1]-1
                k = perm[kk]; f = factors[k] * c̄[rows[k]]; f == 0 && continue
                s1 = (spatial[k] - 1) % ns[1] + 1; col = cols[k]
                @simd for j in 1:n1; tmp[j, col] += f * M1[j, s1]; end
            end
            mul!(t1, Cm, transpose(tmp)); BLAS.ger!(1.0, vec(t1), M2[:, s2], t2)
        end
        lock(() -> BLAS.ger!(1.0, vec(t2), M3[:, s3], acc), lk)
    end
    acc
end

"T (P*NF, 3 NExpr, nvars, cells*(p+1)^3) of one block for a uniform material: see the header."
function momentTable(b, N=3; nv=3)
    P, L = size(b.C, 1), size(b.C, 2); Pμ, Pμᶜ = size(b.C, 3), size(b.Cc, 3)
    Cm = reshape(b.C, P, L * Pμ); c̄ = vec(sum(reshape(b.Cc, P, L * Pμᶜ); dims=1))
    mats = [reshape(q, prod(size(q)[1:4]), size(q, 5), size(q, 6)) for q in b.spacePieces]
    ns = Tuple(size(m, 1) for m in mats); nK = Tuple(size(m, 2) for m in mats); np = Tuple(size(m, 3) for m in mats)
    sh = Tuple(size(q)[1:4] for q in b.spacePieces); tE = 0.0; nE = 0
    unit(v) = [fill(Float64(i == v), 1) for i in 1:nv]
    nVars = min(length(b.vars), nv)
    out = Dict{NTuple{3,Int},Array{Float64}}()
    for iα in eachindex(b.alphaNodes)
        tE += @elapsed e = alphaEntries(b.table[:, :, iα], b.tableμ, b.tableμᶜ, b.timeIntegral, L, sh); nE += length(e.rows); isempty(e.rows) && continue
        w = [flexOPT._nodeValue(b.alphaNodes[iα], b.vars, unit(v), 1, nVars, Dict{Any,Float64}(), iα, b) for v in 1:nv]
        w1 = flexOPT._nodeValue(b.alphaNodes[iα], b.vars, [fill(1.7i, 1) for i in 1:nv], 1, nVars, Dict{Any,Float64}(), iα, b)
        isapprox(w1, sum(1.7i * w[i] for i in 1:nv); atol=1e-12) || error("coefficient not linear in the material variables")
        M1, M2, M3 = (permutedims(reshape(mats[d], ns[d], :)) for d in 1:3)          # (cell, power) × slot
        acc = contractAlpha(e.rows, e.cols, e.factors, e.spatial, c̄, Cm, M1, M2, M3, ns)
        # (P, K1, a, K2, b, K3, c) -> (P, K, a, b, c)
        g3 = reshape(permutedims(reshape(acc, P, nK[1], np[1], nK[2], np[2], nK[3], np[3]), (1, 2, 4, 6, 3, 5, 7)), P, prod(nK), np...)
        for v in 1:nv
            w[v] == 0 && continue
            t = get!(() -> zero(g3), out, (b.alphaField[iα], b.alphaExpr[iα], v)); t .+= w[v] .* g3
        end
    end
    @printf("  block: %d α, %.1f M entries (%.1f s), slots %s, cells %s, powers %s\n", length(b.alphaNodes), nE / 1e6, tE, ns, nK, np); flush(stdout)
    out, nK, np
end

P3 = schemeParameters(Dict{String,Any}("famousEquationType" => "3DsismoTimeIsoHeteroForce", "Δ" => (1.0, 1.0, 1.0, 1.0),
    "orderBtime" => 1, "orderBspace" => 1, "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => 2,
    "variationalForm" => DEFAULT_FORM[], "taylor_inverse_mode" => :weak_operator_optimized,
    "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "recipe_backend" => backend), CUT_SCHEME)
scheme = flexOPT.CutCellScheme(P3); p = scheme.maxDegree; q = p + 1
P = length(scheme.pointsIndices)
@printf("%s: %d stencil points (space-time), maxDegree %d, %d blocks\n", CUT_SCHEME, P, p, length(scheme.lhs)); flush(stdout)
offs = scheme.lhs[1].cellOffsets
all(b -> b.cellOffsets == offs, scheme.lhs) || error("blocks with different cells")
nC = prod(length.(offs)); M = nC * q^3
function addBlock!(T::Matrix{Float64}, g::Array{Float64,5}, r0::Int, q::Int)
    P, nC, na, nb, nc = size(g)
    for c in 1:nc, b in 1:nb, a in 1:na, K in 1:nC
        col = K + nC * (a - 1 + q * (b - 1 + q * (c - 1)))
        @inbounds @simd for r in 1:P; T[r0+r-1, col] += g[r, K, a, b, c]; end
    end
end
LIr = LinearIndices((P, 3, 3, 3)); LIc = LinearIndices((nC, q, q, q))
tT = @elapsed begin
    T = zeros(P * 9 * 3, M)                                # rows: point, field, expr, variable; columns: cell, a, b, c
    for b in scheme.lhs, ((f, e, v), g) in momentTable(b)[1]
        addBlock!(T, g, LIr[1, f, e, v], q)
    end
end
@printf("table T: %d × %d, %.0f MB, built once in %.1f s\n", size(T)..., sizeof(T) / 1e6, tT); flush(stdout)

# comparison: nodes cut by random planes (every cell its own plane: more general than one plane per cube)
Random.seed!(1); nn = CUT_SCHEME == "OPT5" ? 7 : 5; sh = (nn, nn, nn); stub = flexOPT.mfPreparedStub(sh); G = CartesianIndex((nn + 1) ÷ 2, (nn + 1) ÷ 2, (nn + 1) ÷ 2)
mat = (1.0, 0.031, 0.027); models = [fill(m, sh) for m in mat]; LIp = LinearIndices(sh); NP = nn^3
νs = CartesianIndex(Tuple(scheme.ν[1:3])); nt = scheme.pointsShape[end]
function planeCell()
    n = normalize(randn(3)); d = 0.6 * (rand() - 0.5)
    flexOPT._sMoments(flexOPT.cellMoments([dot(n, [i, j, k] .- 0.5) - d for i in 0:1, j in 0:1, k in 0:1], p))
end
cells = [CartesianIndex(ntuple(d -> offs[d][K[d]], 3)) for K in CartesianIndices(Tuple(length.(offs)))]
nTest = parse(Int, get(ENV, "MR_NODES", "3")); worst = 0.0; tOld = 0.0; moms = Matrix{Float64}(undef, M, nTest)
for it in 1:nTest
    mm = Dict(G + c => planeCell() for c in cells)
    for (K, c) in enumerate(cells), I in CartesianIndices((q, q, q)); moms[LIc[K, Tuple(I)...], it] = mm[G + c][I]; end
    global tOld += @elapsed rr = flexOPT._cutCellRowsWithMoments(scheme, c -> mm[c], [G], models, stub)
    y = reshape(T * moms[:, it], P, 3, 3, 3); co = sum(mat[v] .* y[:, :, :, v] for v in 1:3)
    for e in 1:3
        r = (LIp[G] - 1) * 3 + e; A = zeros(3NP); L = zeros(3NP * (nt - 1)); A2 = copy(A); L2 = copy(L)
        for (c, v) in rr.A[r]; A[c] += v; end
        for (c, v) in rr.L[r]; L[c] += v; end
        for (k, pt) in enumerate(scheme.pointsIndices), f in 1:3
            lp = LIp[G + CartesianIndex(Tuple(Int.(pt[1:3]))) - νs]
            pt[end] == nt ? (A2[lp + (f-1)NP] += co[k, f, e]) : (L2[lp + (f-1)NP + (pt[end]-1) * 3NP] += co[k, f, e])
        end
        global worst = max(worst, norm(A - A2, Inf) / norm(A, Inf), norm(L - L2, Inf) / norm(L, Inf))
    end
end
@printf("rows: largest relative difference to the present construction %.1e (%d nodes, a different random plane in every cell)\n", worst, nTest)
nB = parse(Int, get(ENV, "MR_BATCH", "1000")); BLAS.set_num_threads(Threads.nthreads()); X = repeat(moms, 1, cld(nB, nTest))[:, 1:nB]; Y = T * X[:, 1:10]
tNew = @elapsed Y = T * X
@printf("time per node: present %.3f s (1 thread, compilation in the first), table %.2e s (%d threads, batch of %d)\n", tOld / nTest, tNew / nB, BLAS.get_num_threads(), nB)
get(ENV, "MR_RANK", "0") == "1" && (sv = svdvals(T[:, 1:min(M, 4000)]); @printf("numerical rank of T (1e-10): %d of %d\n", count(>(1e-10 * sv[1]), sv), length(sv)))
