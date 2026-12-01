# dev/rawil_dec2026/stages/step2_opt.jl
#
# OPT3 3-D elastic propagation of the Rawil double couple, cached with
# myProduceOrLoad. On a cache hit nothing is assembled. On a miss:
#   step2_build.jl -- OPT3 recipe (same cache as Greenland / Japan Trench,
#                     data/semiSymbolic), operators, Cerjan outside the box
#                     (sides + bottom), 3-D free surface;
#   step2_march.jl -- moment-tensor body force + predictor-corrector marching,
#                     displacement stored at the station columns every step.

surfaceStride = max(1, round(Int, surfaceSampling / dtOPT))
optCacheParams = Dict{String,Any}(
    "stage" => "opt",
    "codeVersion" => CODE_VERSION["opt"],
    "modelHash" => modelHash,
    "case" => rawilCase,
    "dt" => dtOPT, "duration" => duration,
    "cerjan" => (cells=cerjanCells, damping=cerjanDamping),
    "source" => (E=srcE, N=srcN, z=srcZ, M0=M0, M=Tuple(mt), sigmaCells=SOURCE_SIGMA_CELLS,
                 radiusSigmas=SOURCE_RADIUS_SIGMAS, stfHash=string(hash(stfV); base=16)),
    "stations" => string(hash((stationNames, stationE, stationN)); base=16),
    "recipe" => (supplementaryOrder=optSupplementaryOrder, gpu=recipeOnGPU),
    "marching" => (scheme=string(optTimeMarchingScheme), predictor=string(optPredictorMode),
        iterations=optCorrectorIterations, tolerance=optCorrectorTolerance,
        relaxation=optCorrectorRelaxation),
    "output" => (surfaceStride=surfaceStride,),
)
optPrefix = "opt_$(rawilCase)"
devRedo!("opt", optCacheParams, RAWIL_CACHE_DIR, optPrefix)
optCacheFile = devCacheFile(optCacheParams, RAWIL_CACHE_DIR, optPrefix)
println("OPT cache: ", optCacheFile, isfile(optCacheFile) ? "  (hit)" : "  (miss -> computing)")
if !isfile(optCacheFile) && !@isdefined(RAWIL_OPT_ENV)
    error("cache miss and flexOPT is not loaded: run step2 first")
end

optResult = myProduceOrLoad(optCacheParams, RAWIL_CACHE_DIR, optPrefix) do cfg
    include(joinpath(RAWIL_STAGES, "step2_build.jl"))
    include(joinpath(RAWIL_STAGES, "step2_march.jl"))   # last expression = Dict
end

stationTimes = optResult["stationTimes"]     # every OPT step, from t = 0
stationU = optResult["stationU"]             # (time, component x|y|z, station), m
surfaceTimes = optResult["surfaceTimes"]
surfaceU = optResult["surfaceU"]             # (component, i, j, time), m, rock-top node
pc = optResult["pcDiagnostics"]
@printf("P-C: iterations per step %s, accepted relative residual in [%.1e, %.1e]\n",
    string(extrema(pc.iterations)), extrema(pc.residuals)...)
@printf("source: %d nodes, discrete moment check (should be M0 M): max |error| / M0 = %.1e\n",
    optResult["sourceNodes"], optResult["momentError"])
@show optResult["timings"]
optResult["stoppedEarly"] && @warn "the run stopped early (blow-up guard); output is partial"
