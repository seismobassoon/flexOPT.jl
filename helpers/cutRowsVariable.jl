# helpers/cutRowsVariable.jl -- cut rows in a variable material, much faster than the general construction (Claude-authored, January 2027)
#
# `flexOPT.cutCellRows` computes the rows of a node whose stencil sees several materials by a full matrix S between the Taylor
# monomials of the material and of the field, then Cc * S * C' for every term of the equation: minutes per node for OPT5 in 3-D.
# A row needs only w' * Cc * S * C', with w the material at the stencil points: the vector w' * Cc first, then one pass over the
# entries of S. Same numbers to rounding (dev/notebooksBoundaries/cutRowsVariableCheck.jl). `src/` is not modified: if N. Fuji
# wants it there, it replaces `_cutCellBlockCoefficients`.
#
# The nodes that see one material keep the recipe of src (`_cutCellRowsRecipe`).

"Value of each term of a block for (1, 0, 0), (0, 1, 0), ...: the recipes are linear in the materials (checked)."
function _materialWeights(block, nVars)
    value(node, v) = Float64(flexOPT.Symbolics.value(flexOPT.Symbolics.substitute(node, Dict{Any,Any}(block.vars[i] => v[i] for i in 1:nVars))))
    unit(i) = [Float64(i == j) for j in 1:nVars]; probe = [1.37, 2.11, 0.73, 1.91, 0.57][1:nVars]
    map(block.alphaNodes) do node
        constant = value(node, zeros(nVars)); slope = [value(node, unit(i)) - constant for i in 1:nVars]
        isapprox(constant + sum(slope .* probe), value(node, probe); rtol=1e-10, atol=1e-12) || error("a term is not linear in the materials: $node")
        (; constant, slope)
    end
end

"Entries of S for every term, compact: (row, column, spatial slot, factor), and the field and equation of the term."
function _compactEntries(block, N)
    tm = block.timeMarching; nCoord = N + (tm ? 1 : 0); L = size(block.C, 2)
    shapes = [size(piece)[1:4] for piece in block.spacePieces]; slots = [LinearIndices(s) for s in shapes]
    spatial = LinearIndices(Tuple(prod.(shapes))); T = block.table
    map(eachindex(block.alphaNodes)) do a
        rows, cols, where_, factors = Int32[], Int32[], Int32[], Float64[]
        for i in axes(T, 2)
            lc, l = T[1, i, a], T[2, i, a]; (lc > 0 && l > 0) || continue
            kt, lpt = tm ? (T[2+nCoord, i, a], T[2+2nCoord, i, a]) : (Int32(1), Int32(1)); (kt > 0 && lpt > 0) || continue
            all(d -> T[2+d, i, a] > 0 && T[2+nCoord+d, i, a] > 0, 1:N) || continue
            for mc in axes(block.tableμᶜ, 2), m in axes(block.tableμ, 2)
                f = tm ? block.timeIntegral[lpt, kt, block.tableμ[nCoord, m], block.tableμᶜ[nCoord, mc]] : 1.0
                f == 0 && continue
                push!(rows, lc + (mc - 1) * L); push!(cols, l + (m - 1) * L); push!(factors, f)
                push!(where_, spatial[ntuple(d -> slots[d][T[2+nCoord+d, i, a], T[2+d, i, a], block.tableμ[d, m], block.tableμᶜ[d, mc]], N)...])
            end
        end
        (; rows, cols, spatial=where_, factors)
    end
end

function _addEntries!(g, e, table::Array{Float64}, c)
    @inbounds for k in eachindex(e.rows)
        g[e.cols[k]] += e.factors[k] * table[e.spatial[k]] * c[e.rows[k]]
    end
    g
end

"Replaces `flexOPT.cutCellRows(scheme, geom, nodes, models, prepared)` (side :minus)."
function variableCutCellRows(scheme, geom, nodes, models, prepared; recipe=true)
    N = scheme.nSpace; p = scheme.maxDegree; list = collect(nodes)
    groups, others = recipe && N == 3 && length(list) >= flexOPT.RECIPE_MIN_NODES ? flexOPT._uniformMaterialGroups(scheme, list, models) : (Dict(), list)
    A, L, R = (Dict{Int,Vector{Tuple{Int,Float64}}}() for _ in 1:3)
    for group in values(groups)
        part = flexOPT.cutCellRows(scheme, geom, group, models, prepared)
        merge!(A, part.A); merge!(L, part.L); merge!(R, part.R)
    end
    isempty(others) && return (; A, L, R)
    full = flexOPT._sMoments(flexOPT.fullCellMoments(N, p)); none = zero(full)
    lookup(c) = !checkbounds(Bool, geom.state, c) || geom.state[c] == 1 ? full :
        geom.state[c] == 2 ? flexOPT._sMoments(geom.moments[c][ntuple(_ -> 1:p+1, N)...]) : none
    nVars = length(models); T = prepared.timePointsUsedForOneStep
    NP, NF, NFF = prepared.NpointsSpace, prepared.NField, prepared.NForceField; whole = LinearIndices(prepared.spaceShape)
    ν = CartesianIndex(Tuple(scheme.ν[1:N])); stencil = [CartesianIndex(Tuple(Int.(q[1:N]))) - ν for q in vec(scheme.pointsIndices)]
    level = scheme.timeMarching ? [Int(q[end]) for q in vec(scheme.pointsIndices)] : ones(Int, length(stencil))
    blocks = [(; b, rhs, entries=_compactEntries(b, N), weights=_materialWeights(b, min(length(b.vars), nVars)),
                 C=reshape(b.C, size(b.C, 1), :), Cc=reshape(b.Cc, size(b.Cc, 1), :))
              for (b, rhs) in vcat([(b, false) for b in scheme.lhs], [(scheme.rhs, true)])]
    parts = Vector{Any}(undef, length(others)); blas = BLAS.get_num_threads(); BLAS.set_num_threads(1)
    Threads.@threads :dynamic for i in eachindex(others)
        G = others[i]; rows = ntuple(_ -> [Tuple{Int,Float64}[] for _ in 1:NF], 3)
        at = [CartesianIndex(ntuple(d -> clamp(G[d] + o[d], 1, size(models[1], d)), N)) for o in stencil]
        for q in blocks
            b = q.b; cells = CartesianIndices(Tuple(length.(b.cellOffsets)))
            moments = Dict(K => lookup(G + CartesianIndex(ntuple(d -> b.cellOffsets[d][K[d]], N))) for K in cells)
            table = flexOPT._spatialTable(b, moments, cells); g = zeros(size(q.C, 2), b.NField, b.NExpr)
            for (a, e) in enumerate(q.entries)
                isempty(e.rows) && continue
                w = [q.weights[a].constant + sum(q.weights[a].slope[v] * models[v][J] for v in eachindex(q.weights[a].slope); init=0.0) for J in at]
                _addEntries!(view(g, :, b.alphaField[a], b.alphaExpr[a]), e, table, q.Cc' * w)
            end
            for x in 1:b.NExpr, f in 1:b.NField
                y = q.C * view(g, :, f, x)
                for k in eachindex(stencil)
                    iszero(y[k]) && continue
                    J = G + stencil[k]; checkbounds(Bool, whole, J) || continue
                    q.rhs ? push!(rows[3][x], (whole[J] + (f - 1) * NP + (level[k] - 1) * NP * NFF, y[k])) :
                        level[k] == T ? push!(rows[1][x], (whole[J] + (f - 1) * NP, y[k])) :
                        push!(rows[2][x], (whole[J] + (f - 1) * NP + (level[k] - 1) * NP * NF, y[k]))
                end
            end
        end
        parts[i] = rows
    end
    BLAS.set_num_threads(blas)
    for (G, rows) in zip(others, parts), x in 1:NF
        r = (whole[G] - 1) * NF + x
        A[r], L[r], R[r] = rows[1][x], rows[2][x], rows[3][x]
    end
    (; A, L, R)
end
