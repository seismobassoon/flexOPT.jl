# dev/cutCells/cutRowsRecipe.jl   (Claude, 21 Dec 2026; N. Fuji: one general recipe for any plane in the cube, stored once)
# Same result as flexOPT._cutCellRowsWithMoments where the material is uniform over the stencil. The row of a cut node is
#     row[point, field, equation] = Σ_slots Q[point, slot] · t[slot],      t[slot] = Σ_cells ∫_{cell ∩ side} (trial × test polynomial),
# Q = fixed small matrix of the scheme and of the material (independent of the geometry), t = the cell moments contracted axis by axis.
# It is linear in the moments: no dictionary of configurations is needed (plane, curved surface, several planes: only the moments differ).
# Uniform material: Σ over the material points of its Taylor coefficients keeps the constant term only (2 of 1715 for OPT5), so that
# almost all the entries of the general contraction vanish; that is where the time goes in src.
using LinearAlgebra, Printf

struct RecipeBlock
    R::NTuple{3,Array{Float64,3}}              # per axis: (used slot, cell, power)
    used::Vector{Int}                          # linear indices of the used slots in the (s1, s2, s3) tensor
    Q::Dict{Tuple{Int,Int},Matrix{Float64}}    # (field, expr) -> (stencil point, used slot)
    offs::Vector{CartesianIndex{3}}; nK::NTuple{3,Int}
end

"Entries (col, s1, s2, s3, value) of one α on the active material rows (typed, function barrier)."
function _recipeEntries!(acc::Dict{NTuple{4,Int},Float64}, tab::AbstractMatrix{Int32}, tμ::Matrix{Int32}, tμᶜ::Matrix{Int32}, tint::Array{Float64,4},
                         c̄::Vector{Float64}, tol::Float64, L::Int, sh::NTuple{3,NTuple{4,Int}}, w::Float64)
    lin(q, a, b, c, d) = a + q[1] * (b - 1 + q[2] * (c - 1 + q[3] * (d - 1)))
    act = [any(abs(c̄[l+(mc-1)*L]) > tol for mc in axes(tμᶜ, 2)) for l in 1:L]
    @inbounds for i in axes(tab, 2)
        lc = Int(tab[1, i]); (lc > 0 && act[lc]) || continue
        l = Int(tab[2, i]); l > 0 || continue
        all(q -> tab[q, i] > 0, 3:10) || continue
        kt = tab[6, i]; lpt = tab[10, i]
        for mc in axes(tμᶜ, 2), m in axes(tμ, 2)
            f = tint[lpt, kt, tμ[4, m], tμᶜ[4, mc]] * c̄[lc+(mc-1)*L]; f == 0.0 && continue
            s(d) = lin(sh[d], Int(tab[6+d, i]), Int(tab[2+d, i]), Int(tμ[d, m]), Int(tμᶜ[d, mc]))
            key = (l + (m - 1) * L, s(1), s(2), s(3)); acc[key] = get(acc, key, 0.0) + w * f
        end
    end
end

function RecipeBlock(b, mat)
    P, L = size(b.C, 1), size(b.C, 2); Cm = reshape(b.C, P, :); c̄ = vec(sum(reshape(b.Cc, P, :); dims=1)); tol = 1e-13 * maximum(abs, c̄)
    sh = Tuple(size(q)[1:4] for q in b.spacePieces); one_ = [fill(Float64(m), 1) for m in mat]; nVars = min(length(b.vars), length(mat))
    accs = Dict{Tuple{Int,Int},Dict{NTuple{4,Int},Float64}}()
    for iα in eachindex(b.alphaNodes)
        w = flexOPT._nodeValue(b.alphaNodes[iα], b.vars, one_, 1, nVars, Dict{Any,Float64}(), iα, b); w == 0 && continue
        acc = get!(() -> Dict{NTuple{4,Int},Float64}(), accs, (b.alphaField[iα], b.alphaExpr[iα]))
        _recipeEntries!(acc, view(b.table, :, :, iα), b.tableμ, b.tableμᶜ, b.timeIntegral, c̄, tol, L, sh, w)
    end
    S = [sort!(unique(k[d+1] for a in values(accs) for k in keys(a))) for d in 1:3]; pos = [Dict(s => i for (i, s) in enumerate(S[d])) for d in 1:3]
    R = ntuple(d -> (q = b.spacePieces[d]; reshape(q, prod(sh[d]), size(q, 5), size(q, 6))[S[d], :, :]), 3)
    LI = LinearIndices(Tuple(length.(S))); slot(k) = LI[pos[1][k[2]], pos[2][k[3]], pos[3][k[4]]]
    used = sort!(unique(slot(k) for a in values(accs) for k in keys(a))); up = Dict(s => i for (i, s) in enumerate(used))
    Q = Dict(fe => (g = zeros(size(Cm, 2), length(used)); for (k, v) in a; g[k[1], up[slot(k)]] += v; end; Cm * g) for (fe, a) in accs)
    nK = Tuple(length.(b.cellOffsets))
    RecipeBlock(R, used, Q, vec([CartesianIndex(ntuple(d -> b.cellOffsets[d][K[d]], 3)) for K in CartesianIndices(nK)]), nK)
end

"Contribution of cell K (moments A) to the slot tensor."
function _slots!(t::Array{Float64,3}, R::NTuple{3,Array{Float64,3}}, K::CartesianIndex{3}, A::Array{Float64,3})
    n = size(A, 1); s1, s2, s3 = size.(R, 1); np = min(n, size(R[1], 3))
    M1 = R[1][:, K[1], 1:np]; M2 = R[2][:, K[2], 1:np]; M3 = R[3][:, K[3], 1:np]
    B = M1 * reshape(A[1:np, 1:np, 1:np], np, :)                                   # s1 × (b c)
    B2 = zeros(s1 * s2, np); BB = reshape(B, s1, np, np)
    for c in 1:np; mul!(reshape(view(B2, :, c), s1, s2), view(BB, :, :, c), transpose(M2)); end
    mul!(reshape(t, s1 * s2, s3), B2, transpose(M3), 1.0, 1.0)
end

"Rows of `nodes` (Dict row => [(column, value)], as flexOPT._cutCellRowsWithMoments); `mat` = (ρ, λ, μ) uniform; `lookup(cell)` = moments."
function cutCellRowsRecipe(scheme, lookup, nodes, mat, prepared; verbose=true)
    T = prepared.timePointsUsedForOneStep; NP, NF, NFF = prepared.NpointsSpace, prepared.NField, prepared.NForceField
    LI = LinearIndices(prepared.spaceShape); ν = CartesianIndex(Tuple(scheme.ν[1:3]))
    pts = [CartesianIndex(Tuple(Int.(pt[1:3]))) - ν for pt in scheme.pointsIndices]; tim = [Int(pt[end]) for pt in scheme.pointsIndices]
    tQ = @elapsed blocks = [(RecipeBlock(b, mat), r) for (b, r) in vcat([(b, false) for b in scheme.lhs], [(scheme.rhs, true)]) if !isempty(b.alphaNodes)]
    nodes = collect(nodes); fullS = lookup(CartesianIndex(typemin(Int) ÷ 4, 1, 1))      # outside the grid: full cell
    fullT = [vec([(t = zeros(size.(b.R, 1)); _slots!(t, b.R, K, fullS); t) for K in CartesianIndices(b.nK)]) for (b, _) in blocks]
    parts = Vector{Any}(undef, length(nodes)); nb = BLAS.get_num_threads(); BLAS.set_num_threads(1)
    tR = @elapsed Threads.@threads :dynamic for ig in eachindex(nodes)
        G = nodes[ig]; D() = [Tuple{Int,Float64}[] for _ in 1:NF]; rA, rL, rR = D(), D(), D()
        for (ib, (b, isR)) in enumerate(blocks)
            t = zeros(size.(b.R, 1))
            for (k, K) in enumerate(CartesianIndices(b.nK))
                A = lookup(G + b.offs[k])
                A === fullS ? (t .+= fullT[ib][k]) : (any(!iszero, A) && _slots!(t, b.R, K, A))
            end
            v = t[b.used]
            for ((f, e), Q) in b.Q
                y = Q * v
                for p in eachindex(pts)
                    y[p] == 0 && continue
                    J = G + pts[p]; checkbounds(Bool, LI, J) || continue
                    lp = LI[J]
                    isR ? push!(rR[e], (lp + (f - 1) * NP + (tim[p] - 1) * NP * NFF, y[p])) :
                    tim[p] == T ? push!(rA[e], (lp + (f - 1) * NP, y[p])) : push!(rL[e], (lp + (f - 1) * NP + (tim[p] - 1) * NP * NF, y[p]))
                end
            end
        end
        parts[ig] = (rA, rL, rR)
    end
    BLAS.set_num_threads(nb)
    out = (A=Dict{Int,Vector{Tuple{Int,Float64}}}(), L=Dict{Int,Vector{Tuple{Int,Float64}}}(), R=Dict{Int,Vector{Tuple{Int,Float64}}}())
    for (ig, G) in enumerate(nodes), e in 1:NF
        r = (LI[G] - 1) * NF + e; out.A[r] = parts[ig][1][e]; out.L[r] = parts[ig][2][e]; out.R[r] = parts[ig][3][e]
    end
    verbose && @printf("  recipe rows: fixed matrices %.1f s (%.1f MB), %d nodes %.1f s\n", tQ,
        sum(sizeof(q) for (b, _) in blocks for q in values(b.Q)) / 1e6, length(nodes), tR); flush(stdout)
    out
end
