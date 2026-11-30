# dev/VsQsCMBglobal/run.jl -- Vs / Qs kernels for S, ScS, SHdiff (1-D spherical),
# on dev/spherical1DelasticKernel/lib + lib/vsqsKernels1D.jl (Fuji et al. 2010 Q partials).
#
# Steps:
#   v1   anelastic PREM disks for one source-receiver pair (default: 400 km deep
#        strike-slip, SHdiff on T at Δ = 110°); traveltime and amplitude kernels
#        for δln Vs and δq (q = 1/Qμ); brute-force check of the weights by
#        perturbing Qμ in D'' (3480-3630 km)                      (stages/v1_kernels.jl)
#
#   julia --project=. dev/VsQsCMBglobal/run.jl v1
#   julia --project=. -t auto dev/VsQsCMBglobal/run.jl v1 --redo=disks
# REPL: include("dev/VsQsCMBglobal/run.jl"); vsqs("v1")
# --redo= stage names: systems, anelastic, disks, all

include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))
VQ_STAGES = joinpath(@__DIR__, "stages")
vsqs(args...) = devRun(joinpath(@__DIR__, "run.jl"), args...)

VQ_STEP_FILES = Dict("v1" => "v1_kernels.jl")
DEV = parseDevArgs(@isdefined(DEV_ARGS) ? DEV_ARGS : ARGS; steps=["v1"], defaultStep="v1")
DEV_OUTPUT_DIR[] = joinpath(@__DIR__, "outputs")
println("VsQsCMBglobal dev run: ", DEV)

include(joinpath(flexopt_root, "dev", "spherical1DelasticKernel", "stages", "env.jl"))
include(joinpath(flexopt_root, "dev", "spherical1DelasticKernel", "codeVersions.jl"))
(!@isdefined(VQ_ENV) || DEV.reload) && include(joinpath(@__DIR__, "lib", "vsqsKernels1D.jl"))
VQ_ENV = true
CODE_VERSION_VQ = Dict(
    "vq_anelastic" => "v1-2026-11-30",   # anelasticSystems (1/Q, 1/Q² basis) for PREM
    "vq_disks"     => "v1-2026-11-30",   # anelastic SGT disks for the v1 geometry
)
VQ_CACHE_DIR = joinpath("dev", "VsQsCMBglobal")

for step in DEV.steps
    DEV_STEP[] = step
    println("\n================ ", step, " ================")
    @time step include(joinpath(VQ_STAGES, VQ_STEP_FILES[step]))
end
