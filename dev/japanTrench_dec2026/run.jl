# dev/japanTrench_dec2026/run.jl -- Japan Trench, water as a real fluid (started 2026-12-17)
#   julia --project=. -t auto dev/japanTrench_dec2026/run.jl column
# Figures: dev/japanTrench_dec2026/outputs/*.{png,pdf}; cache data/dev/japanTrench_dec2026/
include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))
JTD_STAGES = joinpath(@__DIR__, "stages")
JTD_STEP_FILES = Dict("column" => "column.jl", "up" => "up_tests.jl", "cut" => "cut_tests.jl", "tilt" => "tilt_tests.jl", "trench" => "trench.jl")
DEV = parseDevArgs(@isdefined(DEV_ARGS) ? DEV_ARGS : ARGS; steps=["column", "up", "cut", "tilt", "trench"], defaultStep="column")
DEV_OUTPUT_DIR[] = joinpath(@__DIR__, "outputs")
println("japanTrench_dec2026 dev run: ", DEV)
CODE_VERSION = Dict("trench" => "v3-2026-12-20-ghost", "tilt_tests" => "v5-2026-12-20-ghost", "cut_tests" => "v3-2026-12-20-ghost", "up_tests" => "v3-2026-12-18", "column" => "v5-2026-12-18")   # cut v3 / tilt v5 / trench v3 (20 Dec 2026): FluidSolidCut boundary = :ghost (ghost u, p + Γ integrals, no aggregation); cut v2 / tilt v4 / trench v2: FluidSolidCut from src/fluidSolid (same code, re-run to check); v5: rows from helpers/flatSurfaceRows.jl (same maths as v4); v4: + waterI (region-wise operators, explicit sea-floor rows); v3: load sign fixed; v2: 500 km bottom sponge (v1: 40 km reflected at low f)
include(joinpath(@__DIR__, "..", "geodynamica_dec2026", "stages", "env.jl"))   # geoRecipe, geoAssemble, geoSave
GEO_CACHE_DIR = "dev/japanTrench_dec2026"
include(joinpath(@__DIR__, "..", "..", "helpers", "flatSurfaceRows.jl")); using .FlatSurfaceRows
for step in DEV.steps
    DEV_STEP[] = step
    println("\n================ ", step, " ================")
    t = @elapsed include(joinpath(JTD_STAGES, JTD_STEP_FILES[step]))
    @printf("%s: %.1f s\n", step, t)
end
