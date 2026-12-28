# dev/cutCells/cutRowsDedup.jl  (Claude, 17 Dec 2026; owner's idea: a cut node is defined by how the
# surface cuts the cells of its support, and there are few such configurations)
#
# cutCellRowsDedup(scheme, geom, nodes, models, prepared): same result as flexOPT.cutCellRows (side :minus,
# model2whole = identity), but the rows are computed once per configuration and translated:
#   configuration = (the cell moments `lookup` returns for every support cell of the node, the material
#   values at every stencil point); two nodes with the same configuration have the same rows up to the
#   shift of every point index (rows and columns are written relative to the node).
# Near the grid edges the key also holds which stencil points are in the grid (those outside are dropped).
using flexOPT
include(joinpath(@__DIR__, "cutRowsRecipe.jl"))

function cutCellRowsDedup(scheme, geom::flexOPT.CutCellGeometry{N}, nodes, models, prepared) where {N}
    p = scheme.maxDegree
    trim(m) = m[ntuple(_ -> 1:p+1, N)...]
    fullS = flexOPT._sMoments(flexOPT.fullCellMoments(N, p))
    zeroS = zeros(Float64, ntuple(_ -> p + 1, N))
    cache = Dict{CartesianIndex{N},Array{Float64,N}}()
    cacheLock = ReentrantLock()
    function lookup(c::CartesianIndex{N})              # as flexOPT.cutCellRows, side :minus
        lock(cacheLock) do
            get!(cache, c) do
                checkbounds(Bool, geom.state, c) || return fullS
                st = geom.state[c]
                st == 2 && return flexOPT._sMoments(trim(geom.moments[c]))
                st == 1 ? fullS : zeroS
            end
        end
    end
    shape = prepared.spaceShape
    LI = LinearIndices(shape)
    NP, NF, NFF = prepared.NpointsSpace, prepared.NField, prepared.NForceField
    νspace = CartesianIndex(Tuple(scheme.ν[1:N]))
    stencil = unique([CartesianIndex(Tuple(Int.(pt[1:N]))) - νspace for pt in scheme.pointsIndices])
    cellOffsets = unique(vec([CartesianIndex(ntuple(d -> b.cellOffsets[d][K[d]], N))
        for b in vcat(scheme.lhs, [scheme.rhs]) for K in CartesianIndices(Tuple(length(o) for o in b.cellOffsets))]))
    # stencil points outside the grid are dropped from the rows (cutCellRows): nodes are grouped with
    # their in-grid mask too, so that translated rows drop the same points; the material is read
    # with clamped indices as in cutCellRows
    mshape = size(models[1])
    clampI(J) = CartesianIndex(ntuple(d -> clamp(J[d], 1, mshape[d]), N))
    # FLEXOPT_ROWS_RECIPE=1 (21 Dec 2026): general recipe (cutRowsRecipe.jl) for every node whose stencil sees one material
    if N == 3 && get(ENV, "FLEXOPT_ROWS_RECIPE", "0") == "1"
        matAt(G) = Tuple(Float64(m[clampI(G)]) for m in models)
        uniform = all(G -> all(o -> matAt(G + o) == matAt(first(nodes)), stencil), nodes)
        uniform && return cutCellRowsRecipe(scheme, lookup, nodes, matAt(first(nodes)), prepared)
        println("  recipe rows: material not uniform over the cut nodes, general construction")
    end
    # group the nodes by configuration
    groups = Dict{Any,Vector{CartesianIndex{N}}}()
    for G in nodes
        key = (map(o -> lookup(G + o), cellOffsets), [Float64(m[clampI(G + o)]) for m in models for o in stencil],
            BitVector([checkbounds(Bool, LI, G + o) for o in stencil]))
        push!(get!(groups, key, CartesianIndex{N}[]), G)
    end
    reps = [first(v) for v in values(groups)]
    @printf("  %d cut nodes in %d configurations\n", length(nodes), length(reps)); flush(stdout)
    repRows = flexOPT._cutCellRowsWithMoments(scheme, lookup, reps, models, prepared)
    out = (A=Dict{Int,Vector{Tuple{Int,Float64}}}(), L=Dict{Int,Vector{Tuple{Int,Float64}}}(),
        R=Dict{Int,Vector{Tuple{Int,Float64}}}())
    for members in values(groups)
        R0 = first(members)
        for G in members, (key, nCol) in ((:A, NP), (:L, NP), (:R, NP))
            shift = LI[G] - LI[R0]
            src = getproperty(repRows, key); dst = getproperty(out, key)
            for e in 1:NF
                row = (LI[R0] - 1) * NF + e
                entries = src[row]
                # every column index is lp + (field, time) offset: one shift of lp
                dst[row + shift * NF] = shift == 0 ? entries : [(c + shift, v) for (c, v) in entries]
            end
        end
    end
    return out
end
