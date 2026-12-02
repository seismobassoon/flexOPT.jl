# dev/japanTrench_nov2026/stages/f_ops.jl
# Runs only on a cache miss of f_solve.jl. The four frequency-independent
# operators of A(ω̃) = -ω̃² M + iω̃ Mg + K0 + c(ω) K1 on the frequency grid:
#   recipe   OPT3 of famousEquation "3DsismoFreqIsoHetero" (m u - ∇·C∇u = F),
#            scaled coordinates (Δ = 1), cached in data/semiSymbolic;
#   fields   m' = ρ/ρ0 (M) or ργ/ρ0 (Mg) with λ' = μ' = 0;  m' = 0 with
#            λ' = λ/(ρ0 Δx²), μ' = μ/(ρ0 Δx²) (K0) or their 1/Q parts (K1).
#            The operator is linear in (m, λ, μ), so these four assemblies give A
#            exactly for every frequency. Each is cached in data/operators
#            (cachedVolumeOperator, key = recipe + fields + src/ content).
#   surface  apply_free_surface_3d (helpers): Dietrich mirror on the rock nodes
#            next to air (land and sea floor, staircase) and pinned air rows, on
#            each operator (the moves are linear).

# ---- 1. recipe (space only: pointsInTime = 1, as the validated Poisson OPT3)
freqRecipeParameters = Dict{String,Any}(
    "famousEquationType" => "3DsismoFreqIsoHetero",
    "Δ" => (1.0, 1.0, 1.0),
    "orderBtime" => 1, "orderBspace" => 1,
    "pointsInSpace" => 3, "pointsInTime" => 1,
    "supplementaryOrder" => optSupplementaryOrder,
    "taylorInverseMode" => :hierarchical_constrained,
    "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0,
        offsetTime=1, YorderBspace=-1, YorderBtime=1),
    "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0,
        offsetTime=1, YorderBspace=-1, YorderBtime=1),
)
freqRecipeBackend = KernelAbstractions.CPU()
freqRecipeCache = copy(freqRecipeParameters)
freqRecipeCache["recipe_cache_version"] = 3
freqRecipeCache["recipe_backend_name"] = string(nameof(typeof(freqRecipeBackend)))
freqRecipeFile = devCacheFile(freqRecipeCache, "semiSymbolic", "elastic3DFreq_OPT3")
println("OPT3 3-D frequency recipe: ", freqRecipeFile, isfile(freqRecipeFile) ? "  (hit)" : "  (miss -> makeOPTsemiSymbolic)")
timedFreqRecipe = @timed myProduceOrLoad(freqRecipeCache, "semiSymbolic", "elastic3DFreq_OPT3") do cfg
    runtime = Dict{String,Any}(cfg)
    for key in ("hash_id", "recipe_cache_version", "recipe_backend_name")
        pop!(runtime, key, nothing)
    end
    runtime["recipe_backend"] = freqRecipeBackend
    makeOPTsemiSymbolic(runtime)
end
freqRecipe = timedFreqRecipe.value

# ---- 2. scaled fields on the frequency grid
ρRockSI = padToFreqGrid(ρModel) .* 1e3
ρLoadSI = padToFreqGrid(ρLoaded) .* 1e3            # with the ocean load on the top rock cells
vpSIE = padToFreqGrid(VpModel) .* 1e3
vsSIE = padToFreqGrid(VsModel) .* 1e3
rho0F = median(ρRockSI[solidE])
modulusScale = 1 / (rho0F * dx^2)
airE = .!solidE
μRef = ρRockSI .* vsSIE .^ 2
λRef = ρRockSI .* (vpSIE .^ 2 .- 2 .* vsSIE .^ 2)
κRef = λRef .+ (2 / 3) .* μRef
QμE = padToFreqGrid(QμModel)
QκE = padToFreqGrid(QκModel)
μQ = μRef ./ QμE                                    # imaginary (and dispersion) part of μ
λQ = κRef ./ QκE .- (2 / 3) .* μQ                   # ... of λ = κ - 2μ/3
for A in (μRef, λRef, μQ, λQ)
    A[airE] .= 0.0
    A[.!isfinite.(A)] .= 0.0
end
mRho = ρLoadSI ./ rho0F
mRho[airE] .= 0.0
mRhoγ = mRho .* γE
zeroField = zeros(NxE, NyE, NzE)
freqOperatorSets = [
    ("M", [mRho, zeroField, zeroField]),
    ("Mg", [mRhoγ, zeroField, zeroField]),
    ("K0", [zeroField, λRef .* modulusScale, μRef .* modulusScale]),
    ("K1", [zeroField, λQ .* modulusScale, μQ .* modulusScale]),
]

# ---- 3. assemble (cached), close the surface
function freqOperator(models, label)
    key = volumeOperatorKey(freqRecipeParameters, models; shape=size(models[1]), Δ=(1.0, 1.0, 1.0),
        domain="frequency")
    vol, info = cachedVolumeOperator(key; label="japanTrenchFreq_$(japanTrenchCase)_$(label)") do
        modelFam = (models=models, modelPoints=size(models[1]), Δ=(1.0, 1.0, 1.0),
            modelName="japanTrenchFreq_$(japanTrenchCase)_$(label)")
        prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}(
            "optRec" => freqRecipe, "modelFam" => modelFam,
            "absorbingBoundaries" => nothing,
            "maskedRegionInSpace" => nothing,
            # the default (sparse) representation fails in prepareNumericalLinearSystem
            # (SparseNumericalOperator has no `size` field); matrixfree as every other dev/ stage
            "representation" => "matrixfree",
        ))["numOperators"])
    end
    @printf("  operator %-2s: %s in %.0f s  %s\n", label, info.loaded ? "loaded" : "built", info.seconds, info.file)
    @assert Tuple(vol.spaceShape) == (NxE, NyE, NzE) "unexpected operator grid $(vol.spaceShape)"
    @assert vol.NField == 3 && vol.NForceField == 3 && vol.timePointsUsedForOneStep == 1
    # no padding here: the whole grid IS the model grid, so the index conversion
    # apply_free_surface_3d reads is the identity (a cache-loaded volume has no left_operator)
    volId = merge(vol, (left_operator=(geometry=(conv=(whole2model=identity,),),),))
    closed = apply_free_surface_3d(volId, solidE; prepared_with_matrices=flexOPT._prepared_with_matrices)
    return closed.A_unknown, closed.R_force
end

timedFreqOps = @timed begin
    ops = Dict{String,Any}()
    for (label, models) in freqOperatorSets
        (label == "K1" && !freqUseQ) && continue
        A, R = freqOperator(models, label)
        ops[label] = A
        haskey(ops, "R") || (ops["R"] = R)
        GC.gc()
    end
    ops
end
freqOps = timedFreqOps.value
@printf("frequency operators ready in %.0f s (nnz(K0) = %.1f M)\n", timedFreqOps.time, nnz(freqOps["K0"]) / 1e6)
