# dev/inverseLab_jan2027/mars1D/env.jl — solver environment for marsDSM.jl (Claude, Dec 2026)
# Same loading order as dev/spherical1Delastic/stages/env.jl + dev/spherical1DelasticKernel/stages/env.jl, without Metal
# (the 1-D code runs on the CPU) and without CairoMakie; the helpers of dev/moonRSGT/lib (moonSystems, moonLmaxOf,
# moonTimeSeries) are reused as they are. One top-level statement per line on purpose (bindings created by include).
marsLoadEnv = !@isdefined(MARS_DSM_ENV)
# each src/ module only if not already loaded (the Pluto lab's LabSetup.jl loads batchGPU, commonBatchs and flexOPT first)
marsLoadEnv && !@isdefined(backend) && include(joinpath(flexopt_root, "src", "batchFiles", "batchGPU.jl"))
marsLoadEnv && !@isdefined(commonBatchs) && include(joinpath(flexopt_root, "src", "commonBatchs.jl"))
marsLoadEnv && !@isdefined(planet1D) && include(joinpath(flexopt_root, "src", "planet1D.jl"))
marsLoadEnv && planet1D.configure_input!()
marsLoadEnv && !@isdefined(flexOPT) && include(joinpath(flexopt_root, "src", "flexOPT.jl"))
using .commonBatchs, .planet1D, .flexOPT
using Symbolics, LinearAlgebra, Random, SparseArrays, Printf
MARS_SPH_LIB = joinpath(flexopt_root, "dev", "spherical1Delastic", "lib")
MARS_KER_LIB = joinpath(flexopt_root, "dev", "spherical1DelasticKernel", "lib")
for f in ("sphericalTI_SH.jl", "sphericalTI_SH_step2.jl", "sphericalTI_SH_step3.jl", "sphericalTI_SH_step3b.jl", "sphericalTI_PSV.jl",
          "stiffnessMass1D.jl", "elastic1D.jl", "sources1D.jl", "bandedSolve1D.jl", "nearBoundary1D.jl")
    marsLoadEnv && include(joinpath(MARS_SPH_LIB, f))
end
marsLoadEnv && include(joinpath(flexopt_root, "dev", "spherical1Delastic", "stages", "configs.jl"))   # shConfigs
for f in ("sgtHarmonics1D.jl", "sgtDisk1D.jl", "sgtGeometry1D.jl", "sgtInterp1D.jl")
    marsLoadEnv && include(joinpath(MARS_KER_LIB, f))
end
marsLoadEnv && include(joinpath(flexopt_root, "dev", "moonRSGT", "lib", "moonCatalogue.jl"))
marsLoadEnv && include(joinpath(flexopt_root, "dev", "moonRSGT", "lib", "moonSynthetics.jl"))
marsRecipes = @isdefined(marsRecipes) ? marsRecipes : Dict{Any,Any}()
MARS_DSM_ENV = true
