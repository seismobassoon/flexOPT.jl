# dev/spherical1Delastic/checkMomentOrder.jl (Claude, 22 Dec 2026, asked by N. Fuji): seismograms of the benchmark moment tensor
# before and after the change of the default order of pointSource (diagonal first). Run in two checkouts (old and new code):
#   julia --project=. -t 4 dev/spherical1Delastic/checkMomentOrder.jl <out.jld2>
# The old code reads (Mrr, Mrθ, Mrφ, Mθθ, Mθφ, Mφφ), the new one (Mrr, Mθθ, Mφφ, Mrθ, Mrφ, Mθφ): same physical tensor.
include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))
DEV = (reload=false, redo=String[], full=false)
include(joinpath(flexopt_root, "dev", "spherical1Delastic", "stages", "env.jl"))
include(joinpath(flexopt_root, "dev", "spherical1Delastic", "stages", "configs.jl"))
using JLD2
newAPI = isdefined(Main, :momentTensor)
src = newAPI ? pointSource(M=(1.0, -0.3, -0.7, 0.6, -0.8, 0.4)) : pointSource(M=(1.0, 0.6, -0.8, -0.3, 0.4, -0.7))
println("new API: ", newAPI, ", internal M = ", src.M)
prem = planet1D.getSet1Dmodel!(:PREM); R = prem.averagedPlanetRadiusInKilometer
kw = (scheme="DSMconv", configs=shConfigs, recipes=Dict{Any,Any}(), label="DSMconv h=20", nearRows=:fallback)   # the source order does not depend on the scheme
psv = elasticGlobalSystem(:PSV, prem, elasticRadialGrid(prem; h=20.0, region=:all); kw...)
sh = elasticGlobalSystem(:SH, prem, elasticRadialGrid(prem; h=20.0, region=:outerSolid); kw...)
out = pointSourceSynthetics(psv, sh, R; rs_km=R - 500.0, sources=Dict("MT" => src), fmax=0.01, lcap=200, verbose=false)
jldsave(ARGS[1]; out)
println("saved ", ARGS[1])
