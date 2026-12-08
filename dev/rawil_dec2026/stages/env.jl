# dev/rawil_dec2026/stages/env.jl
# Load src/ modules once per Julia session (after editing src/: restart Julia).
# step1 needs commonBatchs only; step2 (and step3 on a cache miss) also flexOPT,
# the GPU/KernelAbstractions plumbing and helpers/cutCellElastic3D.jl (the 3-D free surface
# of dev/cutCells/run3D.jl, validated against SPECFEM3D).
rawilLoadEnv = !@isdefined(RAWIL_ENV)
rawilNeedOPT = any(in(("step2", "freq")), DEV.steps)   # step3 reads the cache (flexOPT only on a miss)
rawilLoadEnv && !@isdefined(commonBatchs) && include(joinpath(flexopt_root, "src", "commonBatchs.jl"))
using .commonBatchs
using CairoMakie, Statistics, LinearAlgebra, Printf, DelimitedFiles
CairoMakie.activate!(type="png")
RAWIL_ENV = true
@show VERSION Threads.nthreads()

if rawilNeedOPT && !@isdefined(RAWIL_OPT_ENV)
    @eval using Metal
    !@isdefined(backend) && include(joinpath(flexopt_root, "src", "batchFiles", "batchGPU.jl"))
    !@isdefined(flexOPT) && include(joinpath(flexopt_root, "src", "flexOPT.jl"))
    @eval using .flexOPT
    @eval using .flexOPT: CerjanBoundarySpec, BoundaryConditionSet, getModelPoints,
        numericalOperatorConstruction, prepareLinearSystem
    include(joinpath(flexopt_root, "helpers", "cutCellElastic3D.jl"))   # validated 3-D free surface (dev/cutCells)
    include(joinpath(flexopt_root, "helpers", "cutCellElasticFreq3D.jl")) # frequency domain, same free surface (not validated yet)
    @eval using SparseArrays, StaticArrays
    RAWIL_OPT_ENV = true
    @show backend
end
