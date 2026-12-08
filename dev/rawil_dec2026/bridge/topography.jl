# dev/rawil_dec2026/bridge/topography.jl -- surface elevation of the scenario for the flexOPT level set
#
# The exported model.nc gives the topography only through its phases on the grid nodes (a
# staircase of the grid spacing). The cut-cell free surface needs the surface itself:
# fetch_topography of the scenario (swissALTIRegio, as the reference runs), written as
#   <rawdir>/topo_x.f64, topo_y.f64 (km, cell centres), topo.f64 (km, (x, y) Julia order), topo_shape.txt
# Run in the ValaisRawilWaves environment, from its root:
#   RAWIL_CONFIG=gh200_1hz_full_v2 julia +1.13 --project=. ../flexOPT/dev/rawil_dec2026/bridge/topography.jl output/flexopt_raw_2km [dx_km = 0.25]
length(ARGS) >= 1 || error("usage: topography.jl <rawdir> [dx_km = 0.25]")
rawdir = ARGS[1]
dxTopo = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 0.25
haskey(ENV, "RAWIL_CONFIG") || (ENV["RAWIL_CONFIG"] = "gh200_1hz_full_v2")
vrw = dirname(Base.active_project())
include(joinpath(vrw, "scripts", "common", "setup.jl"))
xt, yt, topo = fetch_topography(REGION; dx=dxTopo)
xt, yt = collect(Float64, xt), collect(Float64, yt)
topo = Float64.(coalesce.(topo, NaN))
size(topo) == (length(xt), length(yt)) || error("topography size $(size(topo)) vs axes $(length(xt)) × $(length(yt))")
any(isnan, topo) && error("NaN in the topography")
mkpath(rawdir)
write(joinpath(rawdir, "topo_x.f64"), xt)
write(joinpath(rawdir, "topo_y.f64"), yt)
write(joinpath(rawdir, "topo.f64"), topo)
open(io -> println(io, length(xt), " ", length(yt)), joinpath(rawdir, "topo_shape.txt"), "w")
@printf("topography dx = %.3f km: %d × %d, E %.3f-%.3f, N %.3f-%.3f km, elevation %.3f-%.3f km -> %s\n",
    dxTopo, length(xt), length(yt), extrema(xt)..., extrema(yt)..., extrema(topo)..., rawdir)
