# dev/spherical1Delastic/lib/oldZoneBasis.jl: the flexOPTZoneBasis of a32eb8b (full recipes, ω inside), kept for checkStiffnessMass.jl only.
function oldFlexOPTZoneBasis(kind::Symbol, config, recipes, model, seg; configs,
                          nearRows=:fallback, clipP=2, fallbackName="OPT3",
                          materials=elasticMaterials)
    nearRows in (:fallback, :movingNu, :clippedFamily) ||
        error("nearRows must be :fallback, :movingNu or :clippedFamily")
    eq = _equationOf(kind); nf = _nfields(kind); n = length(seg.ξ)
    sets, firstIdx = zoneModelSets(kind, model, seg; materials=materials)
    base = getRecipe!(recipes, config, eq)
    rec = nearRows === :movingNu ?
        elasticRecipe(withRecipeExtras(config, Dict("nuGeometryMode" => :all)), eq) : base
    fbConfig = only(filter(c -> c.name == fallbackName, configs))
    fbRec = getRecipe!(recipes, fbConfig, eq)
    σ = config.orderBspace == -1 ? 2.0 : 1.0
    offs = recipeOffsets(base)
    Jtop = max(maximum(offs), 1); Jbot = max(-minimum(offs), 1)   # rows to replace at each end
    bad = union(collect(1:(-minimum(offs))), collect((n - maximum(offs) + 1):n))
    inner = nearRows === :fallback ? setdiff(bad, [1, n]) : Int[]
    # :clippedFamily -- row j (0 = end row) from the end: the scheme's own
    # near-boundary recipe (nearBoundaryConfig), bottom rows from the mirrored segment
    famRecs = nearRows === :clippedFamily ?
        [getRecipe!(recipes, nearBoundaryConfig(config; j=j), eq) for j in 0:max(Jtop, Jbot)-1] :
        [getRecipe!(recipes, shClippedBoundaryConfig(fbConfig; p=clipP), eq)]
    nTop = nearRows === :clippedFamily ? Jtop : 1
    nBot = nearRows === :clippedFamily ? Jbot : 1
    n >= 2 * max(nTop, nBot) + 1 || error("segment too short ($(n) nodes) for the near-boundary rows")
    rowsOf(nodes) = [(f - 1) * n + i for f in 1:nf for i in nodes]
    scale = fill(σ * seg.hξ, nf * n)
    scale[rowsOf(inner)] .= seg.hξ
    scale[rowsOf(vcat(collect(1:nBot), collect(n-nTop+1:n)))] .= seg.hξ
    out = Dict{Symbol,Matrix{Float64}}()
    for key in (:T, :H0, :Hk, :HΛ)
        m = getfield(sets, key)
        if isnothing(m)
            out[key] = zeros(nf * n, nf * n); continue
        end
        A = flexOPTOperator(rec, m, nf)
        if !isempty(inner)
            Fb = flexOPTOperator(fbRec, m, nf)
            r = rowsOf(inner); A[r, :] .= Fb[r, :]
        end
        for (jj, fr) in enumerate(famRecs)
            j = jj - 1
            top = flexOPTOperator(fr, m, nf)
            bot = flexOPTOperator(fr, _mirror(m, firstIdx), nf)
            for f in 1:nf
                j < nTop && (A[(f-1)*n+n-j, :] .= top[(f-1)*n+n-j, :])
                j < nBot && (A[(f-1)*n+1+j, :] .= _reverseBlocks(bot[(f-1)*n+n-j, :], nf, n))
            end
        end
        out[key] = A ./ scale
    end
    return out
end