# dev/asama_dec2026/stages/env.jl
# Load src/ modules once per Julia session (after editing src/: restart Julia).
# model / stations / cutcells need commonBatchs + planet1D + GeoPoints (+ flexOPT's
# cut-cell geometry for `cutcells`); wave / freq also the OPT operators and
# helpers/cutCellElastic3D.jl. Every line is its own top-level statement.
asamaLoadEnv = !@isdefined(ASAMA_ENV)
asamaLoadEnv && !@isdefined(commonBatchs) && include(joinpath(flexopt_root, "src", "commonBatchs.jl"))
asamaLoadEnv && !@isdefined(planet1D) && include(joinpath(flexopt_root, "src", "planet1D.jl"))
asamaLoadEnv && planet1D.configure_input!()
# iasp91 as the 1-D reference (default planet1D model is PREM): getParamsAndTopo reads planet1D.my1DDSMmodel
asamaLoadEnv && (@eval planet1D my1DDSMmodel = getSet1Dmodel!(:iasp))
asamaLoadEnv && !@isdefined(GeoPoints) && include(joinpath(flexopt_root, "src", "GeoPoints.jl"))
asamaLoadEnv && !@isdefined(seismicStations) && include(joinpath(flexopt_root, "src", "seismicStations.jl"))
using .commonBatchs, .planet1D, .GeoPoints, .seismicStations
using CairoMakie, Statistics, LinearAlgebra, Printf, Interpolations, StaticArrays, DelimitedFiles
CairoMakie.activate!(type="png")
ASAMA_ENV = true
@show VERSION Threads.nthreads() planet1D.DEFAULT_1D_MODEL[]

asamaNeedOPT = any(in(("cutcells", "wave", "freq", "injection")), DEV.steps)
if asamaNeedOPT && !@isdefined(ASAMA_OPT_ENV)
    # no Metal: `backend` = CPU, so the OPT recipes are built in Float64 (as the dev/cutCells validation)
    !@isdefined(backend) && include(joinpath(flexopt_root, "src", "batchFiles", "batchGPU.jl"))
    !@isdefined(flexOPT) && include(joinpath(flexopt_root, "src", "flexOPT.jl"))
    @eval using .flexOPT
    @eval using .flexOPT: CerjanBoundarySpec, BoundaryConditionSet, getModelPoints,
        numericalOperatorConstruction, prepareLinearSystem, makeOPTsemiSymbolic,
        volumeOperatorKey, cachedVolumeOperator
    include(joinpath(flexopt_root, "helpers", "cutCellElastic3D.jl"))   # validated 3-D free surface (dev/cutCells)
    @eval using SparseArrays
    ASAMA_OPT_ENV = true
    @show backend
end
