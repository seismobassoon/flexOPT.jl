# helpers/cutCellElasticFreq3D.jl -- frequency-domain 3-D elastic OPT with the cut-cell / zigzag
# free surface of dev/cutCells (Claude-authored, 8 Dec 2026; src/ is NOT modified).
#
# Why a new equation: src/cutCells' CutCellScheme takes the LAST coordinate of an equation as
# time (nSpace = length(coordinates) - 1), and famousEquation "3DsismoFreqIsoHetero" has only
# (x, y, z). The same equation is defined here with a dummy time coordinate,
#     m u - ∇·(C:∇u) = F,   u(x, y, z, t), no ∂t,   pointsInTime = 1,
# as an extra METHOD of flexOPT.famousEquation (Val(:eq_3DsismoFreqIsoHeteroT)), added at run
# time from this file. Linear in (m, λ, μ): M = op(ρ', 0, 0), Mg = op(ρ'γ, 0, 0), K = op(0, λ', μ'),
#     A(ω̃) = K - ω̃² M + i ω̃ Mg,   ω̃ = ω - i ω_I   (Fourier e^{iωt}),
# with ρ' = ρ/ρ0 and (λ', μ') = (λ, μ)/(ρ0 Δx²) (scaled coordinates Δ = 1); F' = f/ρ0.
# The cut / zigzag rows, void extension and condensation are those of helpers/cutCellElastic3D.jl
# (dev/cutCells/run3D.jl), applied to each operator; far-void rows drop out of the condensed system.
# Needs helpers/cutCellElastic3D.jl, flexOPT, commonBatchs and `backend` loaded first.
# NOT validated yet: run the self-check (`freq --check`) first.

using SparseArrays, LinearAlgebra, Printf

if !hasmethod(flexOPT.famousEquation, Tuple{Val{:eq_3DsismoFreqIsoHeteroT}})
    @eval flexOPT function famousEquation(::Val{:eq_3DsismoFreqIsoHeteroT})
        # frequency-domain elastic equation with a dummy time coordinate (helpers/cutCellElasticFreq3D.jl)
        @variables m(x,y,z) (C(x,y,z))[1:3,1:3,1:3,1:3]
        @variables u(x,y,z,t)[1:3] F(x,y,z,t)[1:3]
        @variables λ(x,y,z) μ(x,y,z)
        δ = Matrix(I, 3, 3)
        @tullio C[i,j,k,l] := λ * δ[i,j]*δ[k,l] + μ*(δ[i,k]*δ[j,l] + δ[i,l]*δ[j,k])
        @tullio traction[i] := ∇₃[j](C[i,j,k,l] * ∇₃[l](u[k]))
        exprs = ntuple(i -> m * u[i] - traction[i], 3)
        fields = ntuple(i -> u[i], 3)
        vars = (m, λ, μ)
        extexprs = ntuple(i -> F[i], 3)
        coordinates = (x, y, z, t)
        ∂, ∂² = usefulPartials(coordinates)
        return exprs, fields, vars, extexprs, extexprs, extexprs, coordinates, ∂, ∂²
    end
end

"""
    cutCellFreq3DSetup(; scheme="OPT3")

Recipe and cut-cell scheme of the frequency equation, as cutCell3DSetup but pointsInTime = 1.
"""
function cutCellFreq3DSetup(; scheme::AbstractString="OPT3")
    flexOPT.set_default_form!(:weak)
    p = Dict{String,Any}(
        "famousEquationType" => "3DsismoFreqIsoHeteroT",
        "Δ" => (1.0, 1.0, 1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1,
        "pointsInSpace" => scheme == "OPT5" ? 5 : 3, "pointsInTime" => 1, "supplementaryOrder" => 2,
        "variationalForm" => flexOPT.DEFAULT_FORM[],
        "taylor_inverse_mode" => :weak_operator_optimized,
        "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=scheme == "OPT5" ? 2.0 : 1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
        "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=scheme == "OPT5" ? 2.0 : 1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
        "recipe_backend" => backend,
    )
    cacheParameters = Dict{String,Any}(k => v for (k, v) in p if k != "recipe_backend")
    cacheParameters["recipe_cache_version"] = 9
    get(ENV, "FLEXOPT_CPU_RECIPE", "0") == "1" && (cacheParameters["recipe_backend_resolved"] = "cpu")
    recipe = myProduceOrLoad(cacheParameters, "semiSymbolic", "elastic3DFreqT_$(scheme)") do config
        runtime = Dict{String,Any}(config)
        pop!(runtime, "hash_id", nothing)
        pop!(runtime, "recipe_cache_version", nothing)
        runtime["recipe_backend"] = backend
        flexOPT.makeOPTsemiSymbolic(runtime)
    end
    recette = recipe["recette"]
    backendType = hasproperty(recette, :recipe_backend_type) ? string(recette.recipe_backend_type) : "unknown"
    float64 = occursin("CPU", backendType)
    float64 || @warn "frequency recipe built with $backendType (Float32): FLEXOPT_CPU_RECIPE=1 rebuilds it in Float64"
    return (parameters=p, recipe=recipe, scheme=flexOPT.CutCellScheme(p), name=scheme,
        reach=scheme == "OPT5" ? 2 : 1,
        extension=Symbol(get(ENV, "FLEXOPT_CUT_EXTENSION", scheme == "OPT5" ? "cubic" : "linear")),
        selfCheckTolerance=float64 ? 1e-8 : 2e-5)
end

# The symbolic integrals of a recipe with pointsInTime = 1 have a single node along t: the report plot of
# src/compactSymbolicFunctions (always on) then has an empty grid and Makie throws. Skip that plot only;
# every other case falls back to the src method unchanged (no edit in src/).
function flexOPT.plotCompactSymbolicFunctions(csf::flexOPT.CompactSymbolicFunctions{2}, slots::Tuple{Int,Int}; kw...)
    if length(csf.nodes) < 2                 # empty plot with the one Axis that save_report_plot expects
        fig = flexOPT.Figure(); flexOPT.Axis(fig[1, 1]); return fig
    end
    invoke(flexOPT.plotCompactSymbolicFunctions, Tuple{flexOPT.CompactSymbolicFunctions,NTuple}, csf, slots; kw...)
end

"""
    cutCellFreq3DSelfCheck(scheme, prepared, models, node)

cutCellSelfCheck of src/cutCells without the L block (a frequency operator has no past time levels,
so L has no column): rows of `node` with every support cell uncut vs the volume rows, A and R.
"""
function cutCellFreq3DSelfCheck(scheme, prepared, models, node::CartesianIndex)
    fullS = flexOPT._sMoments(flexOPT.fullCellMoments(scheme.nSpace, scheme.maxDegree))
    rows = flexOPT._cutCellRowsWithMoments(scheme, _ -> fullS, [node], models, prepared)
    errs = map((:A, :R), (prepared.A_unknown, prepared.R_force)) do key, M
        worst = 0.0
        for (row, entries) in getproperty(rows, key)
            reference = Vector(M[row, :])
            mine = zeros(length(reference))
            for (col, v) in entries
                mine[col] += v
            end
            worst = max(worst, maximum(abs, mine .- reference) / max(maximum(abs, reference), eps()))
        end
        worst
    end
    (A=errs[1], R=errs[2])
end

"Volume operator of the frequency equation for scaled models (m, λ', μ'), cached in data/operators."
function cutCellFreq3DVolume(setup, models, label)
    timeMarching = setup.recipe["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
    family = (models=models, modelPoints=flexOPT.getModelPoints(models[1], 3, timeMarching),
        Δ=(1.0, 1.0, 1.0, 1.0), modelName=label)
    key = flexOPT.volumeOperatorKey(setup.parameters, models; shape=size(models[1]), Δ=family.Δ,
        modelName=label, representation="matrixfree", domain="frequencyT")
    vol, info = flexOPT.cachedVolumeOperator(key; label=label) do
        flexOPT.prepareLinearSystem(flexOPT.numericalOperatorConstruction(Dict{String,Any}(
            "optRec" => setup.recipe, "modelFam" => family, "absorbingBoundaries" => nothing,
            "maskedRegionInSpace" => nothing,
            "boundaryConditions" => flexOPT.BoundaryConditionSet(free_surface=nothing, cerjan=nothing, material_mask=nothing),
            "representation" => "matrixfree"))["numOperators"])
    end
    @printf("  operator %s: %s in %.0f s, nnz A %.1f M\n", label, info.loaded ? "loaded" : "built",
        info.seconds, nnz(vol.A_unknown) / 1e6)
    vol.timePointsUsedForOneStep == 1 || error("frequency operator with $(vol.timePointsUsedForOneStep) time levels")
    vol
end

"""
    cutCellFreq3DSystem(setup, modelsByLabel, ls; geometry, selfCheckNode, sourceColumns, labelPrefix, checkOnly=false)

`modelsByLabel` = Dict("M" => [ρ', 0, 0], "Mg" => [ρ'γ, 0, 0], "K" => [0, λ', μ']) on the WHOLE grid
(no further padding: the sponge lies inside it). Returns the condensed K, M, Mg, the source columns
of R and the condensation E (u = E u_r), or only the self-checks with `checkOnly`.
"""
function cutCellFreq3DSystem(setup, modelsByLabel, ls; geometry::Symbol=:cut,
        selfCheckNode::CartesianIndex{3}, sourceColumns::Vector{Int}, labelPrefix::String, checkOnly::Bool=false)
    tGeom = @elapsed geom = flexOPT.CutCellGeometry(ls; maxDegree=setup.scheme.maxDegree, zigzag=(geometry === :zigzag))
    solid = flexOPT.sideMask(geom.levelSet)
    cut = flexOPT.cutNodes(geom)
    aggregation = flexOPT.legacyCutCells().sliverAggregation(geom; extension=setup.extension, reach=setup.reach, maxSteps=setup.reach + 3)
    extended = Set(a.node for a in aggregation)
    nMerged = count(a -> a.aggregate, aggregation)
    @printf("  geometry (%s) %.0f s: %d cut nodes (%d solid), %d void merged, %d extended\n", geometry, tGeom,
        length(cut), count(I -> solid[I], cut), nMerged, length(aggregation) - nMerged)
    Nwhole = size(ls.φ)
    LIw = LinearIndices(Nwhole)
    solidPts = [LIw[I] for I in CartesianIndices(Nwhole) if solid[I]]
    Ns = length(solidPts)
    ops = Dict{String,Any}(); checks = Dict{String,Any}(); rsrc = nothing; E = nothing
    for label in ("K", "M", "Mg")
        models = modelsByLabel[label]
        vol = cutCellFreq3DVolume(setup, models, "$(labelPrefix)_$(label)")
        sc = cutCellFreq3DSelfCheck(setup.scheme, vol, models, selfCheckNode)
        checks[label] = sc
        @printf("  self-check %-2s (cut rows of an uncut node vs volume rows): A %.1e, R %.1e\n", label, sc.A, sc.R)
        max(sc.A, sc.R) < setup.selfCheckTolerance || error("frequency cut-cell rows ($label) differ from the volume rows: $sc")
        checkOnly && continue
        NP, NF = vol.NpointsSpace, vol.NField
        tRows = @elapsed rows = flexOPT.cutCellRows(setup.scheme, geom, cut, models, vol)
        system = flexOPT.legacyCutCells().applyAggregation(flexOPT.installRows(vol, rows), aggregation)
        @printf("  %s: cut-cell rows %.0f s\n", label, tRows)
        if E === nothing
            reduced = zeros(Int, NP); reduced[solidPts] .= 1:Ns
            Ei, Ej, Ev = Int[], Int[], Float64[]
            for f in 1:NF, (k, p) in enumerate(solidPts)
                push!(Ei, p + (f - 1) * NP); push!(Ej, k + (f - 1) * Ns); push!(Ev, 1.0)
            end
            for a in aggregation, f in 1:NF, (J, w) in a.extension
                kJ = reduced[LIw[J]]
                kJ > 0 || error("extension of $(a.node) reads a void node $J")
                push!(Ei, LIw[a.node] + (f - 1) * NP); push!(Ej, kJ + (f - 1) * Ns); push!(Ev, w)
            end
            E = sparse(Ei, Ej, Ev, NP * NF, Ns * NF)
        end
        rowsS = [(p - 1) * NF + e for p in solidPts for e in 1:NF]
        ops[label] = system.A_unknown[rowsS, :] * E
        rsrc === nothing && (rsrc = system.R_force[rowsS, sourceColumns])
        system = nothing; vol = nothing; rows = nothing; GC.gc()
    end
    checkOnly && return (checks=checks, solid=solid)
    return (K=ops["K"], M=ops["M"], Mg=ops["Mg"], Rsrc=rsrc, E=E, solid=solid, extended=extended,
        solidPts=solidPts, Ns=Ns, NP=prod(Nwhole), NF=3, checks=checks,
        stats=(nCut=length(cut), nMerged=nMerged, nExtended=length(aggregation) - nMerged))
end
