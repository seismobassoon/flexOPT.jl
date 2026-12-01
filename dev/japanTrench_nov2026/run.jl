# dev/japanTrench_nov2026/run.jl -- Japan Trench box for a Vs / Qs inversion
#
# Box of Yamaya, Kubo, Shiomi & Takemura (2024, JGR 129, e2024JB029944) style
# region, but small: centre 37°N 142°E, ±200 km east and north, down to 80 km
# below sea level; NIED 3-D velocity model + GMT earth_relief topography /
# bathymetry + sea water + air (getParamsAndTopo, as the Kirishima box).
#
# From a terminal, in the repository root:
#   julia --project=. -t auto dev/japanTrench_nov2026/run.jl step1            # quick (5 km)
#   julia --project=. -t auto dev/japanTrench_nov2026/run.jl step1 standard   # 2.5 km
#   julia --project=. -t auto dev/japanTrench_nov2026/run.jl step1 full --redo=model
#   julia --project=. -t auto dev/japanTrench_nov2026/run.jl step2 coarse     # plane wave, OPT3 3-D (8 km, fast)
#   julia --project=. -t auto dev/japanTrench_nov2026/run.jl step3 coarse     # fences + record sections
#   julia --project=. -t auto dev/japanTrench_nov2026/run.jl step4 coarse     # movie (~20 s)
#   julia --project=. -t auto dev/japanTrench_nov2026/run.jl f2 tiny         # frequency domain (10 km), Q on
#   julia --project=. -t auto dev/japanTrench_nov2026/run.jl f3 tiny         # same figures as step3, from the spectra
#   julia --project=. -t auto dev/japanTrench_nov2026/run.jl f4 tiny         # movie
#   julia --project=. -t auto dev/japanTrench_nov2026/run.jl fcomp tiny      # benchmark: frequency (Q off) vs time domain
#   julia --project=. -t auto dev/japanTrench_nov2026/run.jl all quick
# From a REPL (fastest):
#   include("dev/japanTrench_nov2026/run.jl")      # default: step1 quick
#   japanTrench("step1", "standard")               # afterwards
# Outputs: dev/japanTrench_nov2026/outputs/step1_<case>/
# Cached stages (--redo=...): model, opt, fsol -> data/dev/japanTrench_nov2026/{model,opt_<case>,fsol_<case>}_<hash>.jld2
# (frequency operators: data/operators/japanTrenchFreq_*; FLEXOPT_OPERATOR_CACHE=redo rebuilds them)

include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))
JAPANTRENCH_STAGES = joinpath(@__DIR__, "stages")
japanTrench(args...) = devRun(joinpath(@__DIR__, "run.jl"), args...)

# zsh passes "# comment" text as arguments: drop everything from the first '#'.
japanTrenchArgs = let a = collect(String, @isdefined(DEV_ARGS) ? DEV_ARGS : ARGS)
    k = findfirst(x -> startswith(x, "#"), a)
    isnothing(k) ? a : a[1:k-1]
end
DEV = parseDevArgs(japanTrenchArgs;
    steps=["step1", "step2", "step3", "step4", "f2", "f3", "f4", "fcomp"], defaultStep="step1",
    cases=["tiny", "coarse", "quick", "standard", "full"], defaultCases=["quick"])
length(DEV.cases) == 1 || error("give one grid case at a time (tiny | coarse | quick | standard | full)")
DEV_OUTPUT_DIR[] = joinpath(@__DIR__, "outputs")
println("Japan Trench dev run: ", DEV)

include(joinpath(JAPANTRENCH_STAGES, "env.jl"))
include(joinpath(@__DIR__, "codeVersions.jl"))
japanTrenchCase = only(DEV.cases)
include(joinpath(JAPANTRENCH_STAGES, "config.jl"))

for stage in ("step1_box.jl", "step1_model.jl")
    println("---- ", stage)
    @time stage include(joinpath(JAPANTRENCH_STAGES, stage))
end
japanTrenchNeedOPT && include(joinpath(JAPANTRENCH_STAGES, "ocean_load.jl"))
any(startswith("f"), DEV.steps) && include(joinpath(JAPANTRENCH_STAGES, "f_grid.jl"))
japanTrenchOptLoaded = false        # per run: never reuse another case's optResult from the REPL
for step in DEV.steps
    DEV_STEP[] = step * "_" * japanTrenchCase
    println("\n================ Japan Trench ", step, " -- ", japanTrenchCase, " ================")
    if step == "step1"
        include(joinpath(JAPANTRENCH_STAGES, "step1_figures.jl"))
    elseif step == "step2"
        @time "step2" include(joinpath(JAPANTRENCH_STAGES, "step2_opt.jl"))
        global japanTrenchOptLoaded = true
    elseif step == "step3"
        japanTrenchOptLoaded || include(joinpath(JAPANTRENCH_STAGES, "step2_opt.jl"))   # cache hit
        global japanTrenchOptLoaded = true
        global runDomainLabel = "time domain (Cerjan)"
        include(joinpath(JAPANTRENCH_STAGES, "step3_common.jl"))
        include(joinpath(JAPANTRENCH_STAGES, "step3_figures.jl"))
    elseif step == "step4"
        japanTrenchOptLoaded || include(joinpath(JAPANTRENCH_STAGES, "step2_opt.jl"))   # cache hit
        global japanTrenchOptLoaded = true
        global runDomainLabel = "time domain (Cerjan)"
        include(joinpath(JAPANTRENCH_STAGES, "step3_common.jl"))
        include(joinpath(JAPANTRENCH_STAGES, "step4_movie.jl"))
    elseif step in ("f2", "f3", "f4")
        global freqUseQOverride = FREQ.useQ
        @time "frequency domain" include(joinpath(JAPANTRENCH_STAGES, "f_solve.jl"))   # cache hit after f2
        include(joinpath(JAPANTRENCH_STAGES, "f_series.jl"))
        global japanTrenchOptLoaded = false          # surfaceU & co. now hold the frequency-domain run
        global runDomainLabel = "frequency domain (sponge, ω_I), Q " * (freqUseQ ? "on" : "off")
        if step != "f2"
            include(joinpath(JAPANTRENCH_STAGES, "step3_common.jl"))
            include(joinpath(JAPANTRENCH_STAGES, step == "f3" ? "step3_figures.jl" : "step4_movie.jl"))
        end
    elseif step == "fcomp"
        include(joinpath(JAPANTRENCH_STAGES, "step2_opt.jl"))   # time domain (computed if not cached yet)
        global tdSurfaceU = copy(surfaceU)
        global tdTimes = copy(surfaceTimes)
        global freqUseQOverride = false
        include(joinpath(JAPANTRENCH_STAGES, "f_solve.jl"))
        include(joinpath(JAPANTRENCH_STAGES, "f_series.jl"))
        global japanTrenchOptLoaded = false
        global runDomainLabel = "frequency domain, Q off"
        include(joinpath(JAPANTRENCH_STAGES, "step3_common.jl"))
        include(joinpath(JAPANTRENCH_STAGES, "f_compare.jl"))
    end
end
