# dev/asama_dec2026/run.jl -- Asama volcano: a step-by-step 3-D flexOPT example (teaching, Dec 2026)
#
# Steps (each one reads what the previous ones cached; see README.md for the lesson plan):
#   model     local box around Asama; three models on it: iasp91, + CRUST1.0, + NIED
#   stations  Hi-net stations: surface normals from the DEM, rotation box frame -> ZNE
#   cutcells  OPT3 and OPT5 cut-cell geometry on the true topography (+ zigzag), figures
#   wave      OPT3 cut-cell elastic propagation, P and S plane waves from below (cached)
#   specfem   SPECFEM3D_Cartesian on the same medium, topography, sources, stations
#   compare   flexOPT vs SPECFEM3D, raw wiggles at the Hi-net stations (ZNE) and on lines
#   freq      frequency domain (constant Q) in a small buried cube with two anomalies,
#             one LU per frequency, misfit and one full-waveform-inversion gradient
#   injection predict the injected (teleseismic) wavefield from 4 Hi-net stations in a smooth model
#
# From a terminal, in the repository root (FLEXOPT_CPU_RECIPE=1: Float64 recipes, as dev/cutCells):
#   julia --project=. -t auto dev/asama_dec2026/run.jl model tiny
#   julia --project=. -t auto dev/asama_dec2026/run.jl stations tiny
#   FLEXOPT_CPU_RECIPE=1 julia --project=. -t auto dev/asama_dec2026/run.jl cutcells tiny
#   FLEXOPT_CPU_RECIPE=1 julia --project=. -t auto dev/asama_dec2026/run.jl wave tiny
#   julia --project=. -t auto dev/asama_dec2026/run.jl specfem tiny
#   julia --project=. -t auto dev/asama_dec2026/run.jl compare tiny
#   FLEXOPT_CPU_RECIPE=1 julia --project=. -t auto dev/asama_dec2026/run.jl freq tiny
#   FLEXOPT_CPU_RECIPE=1 julia --project=. -t auto dev/asama_dec2026/run.jl injection tiny
# From a REPL (fastest):
#   include("dev/asama_dec2026/run.jl")      # default: model tiny
#   asama("stations", "tiny")
# Cases: tiny (±25 km, dx = 1 km, Ricker 6 s), fine (±12 km, dx = 500 m, Ricker 3 s).
# Outputs: dev/asama_dec2026/outputs/<step>_<case>/ ; caches: data/dev/asama_dec2026/

include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))
ASAMA_STAGES = joinpath(@__DIR__, "stages")
asama(args...) = devRun(joinpath(@__DIR__, "run.jl"), args...)

asamaArgs = let a = collect(String, @isdefined(DEV_ARGS) ? DEV_ARGS : ARGS)
    k = findfirst(x -> startswith(x, "#"), a)       # zsh passes "# comment" as arguments
    isnothing(k) ? a : a[1:k-1]
end
DEV = parseDevArgs(asamaArgs;
    steps=["model", "stations", "cutcells", "wave", "specfem", "compare", "freq", "injection"], defaultStep="model",
    cases=["tiny", "fine"], defaultCases=["tiny"])
length(DEV.cases) == 1 || error("give one case at a time (tiny | fine)")
DEV_OUTPUT_DIR[] = joinpath(@__DIR__, "outputs")
println("Asama dev run: ", DEV)

include(joinpath(ASAMA_STAGES, "env.jl"))
include(joinpath(@__DIR__, "codeVersions.jl"))
asamaCase = only(DEV.cases)
include(joinpath(ASAMA_STAGES, "config.jl"))
include(joinpath(ASAMA_STAGES, "box.jl"))           # cheap: the grid
include(joinpath(ASAMA_STAGES, "surface.jl"))       # cached: h(x, y) of the true topography
include(joinpath(ASAMA_STAGES, "crust1.jl"))        # CRUST1.0 reader (downloads once)
@time "model" include(joinpath(ASAMA_STAGES, "model.jl"))   # cached: models A, B, C

asamaWaveLoaded = false
for step in DEV.steps
    DEV_STEP[] = step * "_" * asamaCase
    println("\n================ Asama ", step, " -- ", asamaCase, " ================")
    if step == "model"
        include(joinpath(ASAMA_STAGES, "model_figures.jl"))
    elseif step == "stations"
        include(joinpath(ASAMA_STAGES, "stations.jl"))
    elseif step == "cutcells"
        include(joinpath(ASAMA_STAGES, "stations.jl"))      # station positions for the figures (cheap)
        include(joinpath(ASAMA_STAGES, "cutcells.jl"))
    elseif step == "wave"
        include(joinpath(ASAMA_STAGES, "stations.jl"))
        @time "wave" include(joinpath(ASAMA_STAGES, "wave.jl"))
        global asamaWaveLoaded = true
        include(joinpath(ASAMA_STAGES, "wave_figures.jl"))
    elseif step == "specfem"
        include(joinpath(ASAMA_STAGES, "stations.jl"))
        include(joinpath(ASAMA_STAGES, "specfem.jl"))
    elseif step == "compare"
        include(joinpath(ASAMA_STAGES, "stations.jl"))
        asamaWaveLoaded || include(joinpath(ASAMA_STAGES, "wave.jl"))      # cache hit
        global asamaWaveLoaded = true
        include(joinpath(ASAMA_STAGES, "specfem.jl"))                      # existing run reused
        include(joinpath(ASAMA_STAGES, "compare.jl"))
    elseif step == "freq"
        @time "freq" include(joinpath(ASAMA_STAGES, "freq.jl"))
    elseif step == "injection"
        include(joinpath(ASAMA_STAGES, "stations.jl"))
        @time "injection" include(joinpath(ASAMA_STAGES, "injection.jl"))
    end
end
