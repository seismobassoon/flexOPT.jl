# dev/rawil_dec2026/stages/step2_opt.jl
#
# OPT3 3-D elastic propagation of the Rawil double couple with the validated free surface of
# dev/cutCells (cut cells or zigzag), cached with myProduceOrLoad. On a cache hit nothing is
# assembled. On a miss: step2_build.jl (recipe, volume operator, level set, cut-cell system)
# then step2_march.jl (moment-tensor source, BiCGStab march, stations every step).

optCacheParams = Dict{String,Any}(
    "stage" => "opt",
    "codeVersion" => CODE_VERSION["opt"],
    "modelHash" => modelHash,
    "topographyHash" => string(hash(topoKm); base=16),
    "case" => rawilCase,
    "geometry" => string(GEOMETRY), "scheme" => OPT_SCHEME,
    "extension" => get(ENV, "FLEXOPT_CUT_EXTENSION", "default"),
    "voidCap" => VOID_CAP_CELLS,
    "dt" => dtOPT, "duration" => duration,
    "cerjan" => (cells=cerjanCells, damping=cerjanDamping),
    "sourceKind" => SOURCE_KIND, "sponge" => SPONGE_KIND,
    "source" => (E=srcE, N=srcN, z=srcZ, M0=M0, M=Tuple(mt), sigmaCells=SOURCE_SIGMA_CELLS,
                 radiusSigmas=SOURCE_RADIUS_SIGMAS, stfHash=string(hash(stfV); base=16)),
    "stations" => string(hash((stationNames, stationE, stationN)); base=16),
    "solver" => (tolerance=solverTolerance, maxIterations=solverMaxIterations),
    "cpuRecipe" => get(ENV, "FLEXOPT_CPU_RECIPE", "0"),
    "surfaceSampling" => surfaceSampling,
)
optPrefix = "opt_$(rawilLabel)"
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
surfaceU = optResult["surfaceU"]             # (component, i, j, time), m, top material node
solverDiag = optResult["solver"]
@printf("%s %s: BiCGStab iterations per step %s, final relative residual ≤ %.1e\n",
    OPT_SCHEME, optResult["geometry"], string(extrema(solverDiag.iterations)), maximum(solverDiag.residuals))
@printf("source: %d nodes, discrete moment error %.1e, net force %.1e M0/m\n",
    optResult["sourceNodes"], optResult["momentError"], optResult["netForce"])
@show optResult["freeSurface"]
@show optResult["timings"]
@printf("peak memory (max RSS of the run): %.1f GB\n", optResult["peakRSS_GB"])
optResult["stoppedEarly"] && @warn "the run stopped early (blow-up guard); output is partial"
