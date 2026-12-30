# dev/cmbSGT/env.jl -- solver environment of the high-frequency SGT code: CPU only, no
# Metal and no plotting package (compute nodes of stella). Same loading order as
# dev/spherical1Delastic/stages/env.jl, then the lib of dev/spherical1DelasticKernel.
# One top-level statement per line on purpose (bindings created by include must be visible
# to the next statement).
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
@show VERSION Threads.nthreads()
include(joinpath(flexopt_root, "src", "batchFiles", "batchGPU.jl"))
include(joinpath(flexopt_root, "src", "commonBatchs.jl"))
include(joinpath(flexopt_root, "src", "planet1D.jl"))
planet1D.configure_input!()
include(joinpath(flexopt_root, "src", "flexOPT.jl"))
using .commonBatchs, .planet1D, .flexOPT
using Symbolics, LinearAlgebra, Random, SparseArrays, Printf, JLD2, Interpolations
SPH_LIB = joinpath(flexopt_root, "dev", "spherical1Delastic", "lib")
KER_LIB = joinpath(flexopt_root, "dev", "spherical1DelasticKernel", "lib")
include(joinpath(SPH_LIB, "sphericalTI_SH.jl"))
include(joinpath(SPH_LIB, "sphericalTI_SH_step2.jl"))
include(joinpath(SPH_LIB, "sphericalTI_SH_step3.jl"))
include(joinpath(SPH_LIB, "sphericalTI_SH_step3b.jl"))
include(joinpath(SPH_LIB, "sphericalTI_PSV.jl"))
include(joinpath(SPH_LIB, "stiffnessMass1D.jl"))
include(joinpath(SPH_LIB, "elastic1D.jl"))
include(joinpath(SPH_LIB, "sources1D.jl"))
include(joinpath(SPH_LIB, "bandedSolve1D.jl"))
include(joinpath(SPH_LIB, "nearBoundary1D.jl"))
include(joinpath(flexopt_root, "dev", "spherical1Delastic", "stages", "configs.jl"))
include(joinpath(KER_LIB, "sgtHarmonics1D.jl"))
include(joinpath(KER_LIB, "sgtDisk1D.jl"))
include(joinpath(KER_LIB, "sgtGeometry1D.jl"))
include(joinpath(@__DIR__, "lib", "sgtAssembly1D.jl"))
include(joinpath(@__DIR__, "lib", "sgtRadial1D.jl"))
include(joinpath(@__DIR__, "lib", "sgtBasis1D.jl"))
BLAS.set_num_threads(1)

"PREM / ak135 P-SV + SH systems of `scheme` at uniform h (km), with the 1/Q and 1/Q² parts."
function sgtSystems(name, scheme, h; recipes=SGT_RECIPES, nearRows=:fallback, windowed=true)
    model = planet1D.getSet1Dmodel!(Symbol(name))
    gP = elasticRadialGrid(model; h=h, region=:all)
    gS = elasticRadialGrid(model; h=h, region=:outerSolid)
    kw = (scheme=scheme, configs=shConfigs, recipes=recipes, nearRows=nearRows, label="$(scheme) h=$(h)")
    build = windowed ? windowedGlobalSystem : elasticGlobalSystem
    all3(kind, g) = (build(kind, model, g; kw...),
                     (q1=build(kind, model, g; materials=anelasticMaterials(1), kw...),
                      q2=build(kind, model, g; materials=anelasticMaterials(2), kw...)))
    psv, anP = all3(:PSV, gP); sh, anS = all3(:SH, gS)
    an = (psv=anP, sh=anS)
    return (model=model, psv=psv, sh=sh, an=an, p=sourceOrderOf(scheme), h=h, scheme=scheme)
end
SGT_RECIPES = Dict{Any,Any}()
