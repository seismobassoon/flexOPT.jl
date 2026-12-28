# dev/pegs_dec2026/run.jl -- prompt elasto-gravity signals (PEGS) with a self-gravitating elastic entry
#   julia --project=. -t auto dev/pegs_dec2026/run.jl harms
# Figures: dev/pegs_dec2026/outputs/*.{png,pdf}; cache data/dev/pegs_dec2026/
include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))
PEGS_STAGES = joinpath(@__DIR__, "stages")
PEGS_STEP_FILES = Dict("harms" => "harms.jl", "halfspace" => "halfspace.jl", "sphereChecks" => "sphere_checks.jl", "tohoku" => "tohoku.jl", "juhel" => "juhel.jl")
DEV = parseDevArgs(@isdefined(DEV_ARGS) ? DEV_ARGS : ARGS; steps=["harms", "halfspace", "sphereChecks", "tohoku", "juhel"], defaultStep="harms")
DEV_OUTPUT_DIR[] = joinpath(@__DIR__, "outputs")
println("pegs_dec2026 dev run: ", DEV)
CODE_VERSION = Dict("harms" => "v4-2026-12-18", "halfspace" => "v2-2026-12-18", "sphere_checks" => "v2-2026-12-18", "tohoku" => "v4-2026-12-18", "juhel" => "v1-2026-12-19")
include(joinpath(@__DIR__, "..", "geodynamica_dec2026", "stages", "env.jl"))   # geoRecipe, geoAssemble, geoSave
GEO_CACHE_DIR = "dev/pegs_dec2026"
# the entry is in src/motorsOPT/famousEquations.jl since 2026-12-18 (v4); the prototype is only a fallback for an older src
hasmethod(flexOPT.famousEquation, Tuple{Val{:eq_2DsismoFreqSelfGravity}}) ||
    Base.include(flexOPT, joinpath(@__DIR__, "selfGravityEntry.jl"))
@isdefined(FluidSolidUP) || include(joinpath(@__DIR__, "..", "..", "src", "fluidSolid", "fluidSolidUP.jl")); using .FluidSolidUP   # UPSolver (METIS LU)
for step in DEV.steps
    DEV_STEP[] = step
    println("\n================ ", step, " ================")
    t = @elapsed include(joinpath(PEGS_STAGES, PEGS_STEP_FILES[step]))
    @printf("%s: %.1f s\n", step, t)
end
