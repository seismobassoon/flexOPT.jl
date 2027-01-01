# application/SensitivityKernels/env.jl -- loads src/ (CPU) and the 1-D spherical solver of dev/, nothing else. One top-level statement per line on purpose.
import Pkg
flexopt_root = get(ENV, "FLEXOPT_ROOT", normpath(joinpath(@__DIR__, "..", "..")))
Base.active_project() === nothing && Pkg.activate(flexopt_root)
include(joinpath(flexopt_root, "src", "batchFiles", "batchGPU.jl"))
include(joinpath(flexopt_root, "src", "commonBatchs.jl"))
include(joinpath(flexopt_root, "src", "planet1D.jl"))
planet1D.configure_input!()
include(joinpath(flexopt_root, "src", "flexOPT.jl"))
using .commonBatchs, .planet1D, .flexOPT
using Symbolics, LinearAlgebra, Random, SparseArrays, Printf, JLD2, Interpolations, DelimitedFiles
SPH_LIB = joinpath(flexopt_root, "dev", "spherical1Delastic", "lib")
KER_LIB = joinpath(flexopt_root, "dev", "spherical1DelasticKernel", "lib")
for f in ("sphericalTI_SH", "sphericalTI_SH_step2", "sphericalTI_SH_step3", "sphericalTI_SH_step3b", "sphericalTI_PSV", "stiffnessMass1D", "elastic1D", "sources1D", "bandedSolve1D", "nearBoundary1D", "elastic1D_checks"); include(joinpath(SPH_LIB, f * ".jl")); end
include(joinpath(flexopt_root, "dev", "spherical1Delastic", "stages", "configs.jl"))
for f in ("sgtHarmonics1D", "sgtDisk1D", "sgtGeometry1D", "sgtKernels1D"); include(joinpath(KER_LIB, f * ".jl")); end
for f in ("sgtAssembly1D", "sgtRadial1D", "sgtBasis1D"); include(joinpath(@__DIR__, "lib", "sgt", f * ".jl")); end
for f in ("model", "delayKernels", "waveformKernels", "setup"); include(joinpath(@__DIR__, "lib", f * ".jl")); end
BLAS.set_num_threads(1)
SGT_RECIPES = Dict{Any,Any}()
"P-SV + SH systems (OPT5) of a model with node spacing h (km), with their 1/Q and 1/Q² parts."
function systemsOf(model; scheme="OPT5", h=10.0, nearRows=:clippedFamily)
    gP = elasticRadialGrid(model; h=h, region=:all, minIntervals=6); gS = elasticRadialGrid(model; h=h, region=:outerSolid, minIntervals=6)
    kw = (scheme=scheme, configs=shConfigs, recipes=SGT_RECIPES, nearRows=nearRows, label=scheme)
    three(k, g) = (windowedGlobalSystem(k, model, g; kw...), (q1=windowedGlobalSystem(k, model, g; materials=anelasticMaterials(1), kw...), q2=windowedGlobalSystem(k, model, g; materials=anelasticMaterials(2), kw...)))
    p, ap = three(:PSV, gP); s, as = three(:SH, gS)
    return (model=model, psv=p, sh=s, an=(psv=ap, sh=as), p=sourceOrderOf(scheme), h=h, scheme=scheme)
end
