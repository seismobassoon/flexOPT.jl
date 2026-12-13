#!/usr/bin/env julia
#
# helpers/cmame/costFlexOPT.jl   (Claude-authored, Dec 2026; does not modify src/ or dev/)
#
# Times one flexOPT cut-cell run of the dev/cutCells topography benchmark (tilt0 = flat free
# surface, hill = Gaussian hill) WITHOUT the result cache of dev/cutCells/tiltedPlane.jl, so the
# wall times are measured now, on this machine. It loads tiltedPlane.jl with an empty case list
# (definitions only) and calls its runTiltedPlane(case) directly.
#
# Usage (repository root; one process per run, so that the timings do not share a warm JIT):
#   FLEXOPT_CUT_SCHEME=OPT3 FLEXOPT_TILT_DX=500 julia --project=. --threads=8 helpers/cmame/costFlexOPT.jl tilt0
#   ENV CMAME_UNCACHED_RECIPE=1 additionally times makeOPTsemiSymbolic for the volume recipe.
# Output: helpers/cmame/outputs/cost/flex_<scheme>_<case>_dx<dx>_t<threads>.jld2

import Pkg
const T_START = time()
global flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
Pkg.activate(flexopt_root)
using JLD2, LinearAlgebra, Dates, Printf, StaticArrays, SparseArrays
case = isempty(ARGS) ? "tilt0" : ARGS[1]

include(joinpath(flexopt_root, "dev", "common", "devBootstrap.jl"))
DEV = parseDevArgs(["tiltedPlane", "eta0"]; steps=["tiltedPlane"], defaultStep="tiltedPlane",
    cases=["eta0"], defaultCases=["eta0"])
DEV_OUTPUT_DIR[] = joinpath(@__DIR__, "outputs", "cost", "devOutputs")
const T_LOADED = time()

# recipe (from data/semiSymbolic cache if present) + CutCellScheme + definitions
t_definitions = @elapsed include(joinpath(flexopt_root, "dev", "cutCells", "tiltedPlane.jl"))

t_recipe_uncached = NaN
if get(ENV, "CMAME_UNCACHED_RECIPE", "0") == "1"
    runtime = Dict{String,Any}(optParameters2D)
    t_recipe_uncached = @elapsed flexOPT.makeOPTsemiSymbolic(runtime)
end

Base.GC.gc()
t_run = @elapsed result = runTiltedPlane(case)
x, z = caseGrid(case, dxTilt)
out = (; case, scheme=CUT_SCHEME, geometry=CUT_GEOMETRY, march=TILT_MARCH, dx=dxTilt, dt=dtTilt,
    steps=ceil(Int, TP.duration / dtTilt), nx=length(x), nz=length(z),
    dof=2 * length(x) * length(z),
    julia_threads=Threads.nthreads(), blas_threads=BLAS.get_num_threads(),
    backend=string(typeof(backend)), cpu=Sys.cpu_info()[1].model, ncpu=Sys.CPU_THREADS,
    load_s=T_LOADED - T_START, definitions_s=t_definitions, recipe_uncached_s=t_recipe_uncached,
    run_s=t_run, rows_s=result["rowsTime"], march_s=result["marchTime"],
    setup_s=t_run - result["rowsTime"] - result["marchTime"],
    maxrss_GB=Sys.maxrss() / 2^30, date=string(now()))
println(out)
dir = joinpath(@__DIR__, "outputs", "cost")
mkpath(dir)
jldsave(joinpath(dir, "flex_$(CUT_SCHEME)_$(case)_dx$(round(Int, dxTilt))_t$(Threads.nthreads()).jld2");
    timing=out, times=result["times"], traces=result["traces"])
