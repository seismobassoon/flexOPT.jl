# dev/japanTrench_dec2026/run.jl -- Japan Trench, water as a real fluid (started 2026-12-17)
#   julia --project=. -t auto dev/japanTrench_dec2026/run.jl column
# Figures: dev/japanTrench_dec2026/outputs/*.{png,pdf}; cache data/dev/japanTrench_dec2026/
include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))
JTD_STAGES = joinpath(@__DIR__, "stages")
JTD_STEP_FILES = Dict("column" => "column.jl", "up" => "up_tests.jl")
DEV = parseDevArgs(@isdefined(DEV_ARGS) ? DEV_ARGS : ARGS; steps=["column", "up"], defaultStep="column")
DEV_OUTPUT_DIR[] = joinpath(@__DIR__, "outputs")
println("japanTrench_dec2026 dev run: ", DEV)
CODE_VERSION = Dict("up_tests" => "v2-2026-12-18", "column" => "v5-2026-12-18")   # v5: rows from helpers/flatSurfaceRows.jl (same maths as v4); v4: + waterI (region-wise operators, explicit sea-floor rows); v3: load sign fixed; v2: 500 km bottom sponge (v1: 40 km reflected at low f)
include(joinpath(@__DIR__, "..", "geodynamica_dec2026", "stages", "env.jl"))   # geoRecipe, geoAssemble, geoSave
GEO_CACHE_DIR = "dev/japanTrench_dec2026"
include(joinpath(@__DIR__, "..", "..", "helpers", "flatSurfaceRows.jl")); using .FlatSurfaceRows
for step in DEV.steps
    DEV_STEP[] = step
    println("\n================ ", step, " ================")
    t = @elapsed include(joinpath(JTD_STAGES, JTD_STEP_FILES[step]))
    @printf("%s: %.1f s\n", step, t)
end
