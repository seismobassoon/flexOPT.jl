# dev/rawil_dec2026/run.jl -- Rawil (Valais) benchmark of ValaisRawilWaves with OPT3 3-D
#
# Scenario: ValaisRawilWaves/benchmark (Mw 5.8 double couple near Rawil, 34
# surface stations, GeoValaisWallis3D model, LV95 frame, 40 s), exported on a
# uniform grid by benchmark/export_benchmark.jl and converted to raw binary by
# bridge/toFlexOPT.jl (see README.md). Claude-authored; src/ is not modified.
#
# From a terminal, in the flexOPT repository root:
#   julia --project=. -t auto dev/rawil_dec2026/run.jl step1 tiny     # model, stations, source; figures; memory
#   julia --project=. -t auto dev/rawil_dec2026/run.jl step2 tiny     # OPT3 recipe, operators, propagation (cached)
#   julia --project=. -t auto dev/rawil_dec2026/run.jl step3 tiny     # velocities, traces for compare.jl, wiggles vs A/B
#   julia --project=. dev/rawil_dec2026/run.jl specfem tiny    # SPECFEM3D on the same medium (MPI, see stages/specfem3d.jl)
#   julia --project=. dev/rawil_dec2026/run.jl compare tiny    # cut / zigzag / SPECFEM3D / A / B: table + wiggles
# From a REPL (fastest):
#   include("dev/rawil_dec2026/run.jl")      # default: step1 tiny
#   rawil("step2", "tiny")
# Grid cases: tiny = export at dx = dz = 2 km, coarse = 1 km (see config.jl).
# Free surface: RAWIL_GEOMETRY=cut (default) | zigzag -- the chain of dev/cutCells/run3D.jl.
# Recommended: FLEXOPT_CPU_RECIPE=1 (Float64 recipe, as the dev/cutCells validation).
# Cached stage (--redo=opt): data/dev/rawil_dec2026/opt_<case>_<hash>.jld2

include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))
RAWIL_STAGES = joinpath(@__DIR__, "stages")
rawil(args...) = devRun(joinpath(@__DIR__, "run.jl"), args...)

# zsh passes "# comment" text as arguments: drop everything from the first '#'.
rawilArgs = let a = collect(String, @isdefined(DEV_ARGS) ? DEV_ARGS : ARGS)
    k = findfirst(x -> startswith(x, "#"), a)
    isnothing(k) ? a : a[1:k-1]
end
DEV = parseDevArgs(rawilArgs;
    steps=["step1", "step2", "step3", "freq", "specfem", "compare"], defaultStep="step1",
    cases=["tiny", "coarse"], defaultCases=["tiny"])
length(DEV.cases) == 1 || error("give one grid case at a time (tiny | coarse)")
DEV_OUTPUT_DIR[] = joinpath(@__DIR__, "outputs")
println("Rawil dev run: ", DEV)

include(joinpath(RAWIL_STAGES, "env.jl"))
include(joinpath(@__DIR__, "codeVersions.jl"))
rawilCase = only(DEV.cases)
include(joinpath(RAWIL_STAGES, "config.jl"))
rawilLabel = "$(rawilTag)_$(OPT_SCHEME)_$(GEOMETRY)"   # outputs and cache: grid case (+ sub-box), scheme, geometry
@time "step1 model" include(joinpath(RAWIL_STAGES, "step1_model.jl"))

rawilOptLoaded = false
for step in DEV.steps
    DEV_STEP[] = step * "_" * (step == "step1" ? rawilTag : rawilLabel)
    println("\n================ Rawil ", step, " -- ", rawilLabel, " ================")
    if step == "step1"
        include(joinpath(RAWIL_STAGES, "step1_figures.jl"))
    elseif step == "step2"
        @time "step2" include(joinpath(RAWIL_STAGES, "step2_opt.jl"))
        global rawilOptLoaded = true
    elseif step == "step3"
        rawilOptLoaded || include(joinpath(RAWIL_STAGES, "step2_opt.jl"))   # cache hit
        global rawilOptLoaded = true
        include(joinpath(RAWIL_STAGES, "step3_traces.jl"))
    elseif step == "freq"          # frequency domain, cut / zigzag rows of the dummy-time frequency equation
        DEV_STEP[] = "freq_" * rawilLabel
        include(joinpath(RAWIL_STAGES, "freq.jl"))
    elseif step == "specfem"       # SPECFEM3D_Cartesian on the same medium (MPI, ~1 h at 2 km elements)
        DEV_STEP[] = "specfem_" * rawilTag
        include(joinpath(RAWIL_STAGES, "specfem3d.jl"))
    elseif step == "compare"       # flexOPT cut / zigzag vs SPECFEM3D vs SeismicWavePC A, B
        DEV_STEP[] = "compare_" * rawilTag
        include(joinpath(RAWIL_STAGES, "compare_all.jl"))
    end
end
