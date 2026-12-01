# dev/rawil_dec2026/stages/env.jl
# Load src/ modules once per Julia session (after editing src/: restart Julia).
# step1 needs commonBatchs only; step2 (and step3 on a cache miss) also flexOPT,
# the GPU/KernelAbstractions plumbing and helpers/greenlandIceWater.jl (3-D free
# surface closure, memory estimate), exactly as dev/japanTrench_nov2026.
rawilLoadEnv = !@isdefined(RAWIL_ENV)
rawilNeedOPT = any(in(("step2", "step3")), DEV.steps)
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
    !@isdefined(GreenlandIceWater) && include(joinpath(flexopt_root, "helpers", "greenlandIceWater.jl"))
    @eval using .GreenlandIceWater
    @eval using SparseArrays, StaticArrays
    RAWIL_OPT_ENV = true
    @show backend
end
