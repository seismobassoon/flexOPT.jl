# dev/spherical25D_dec2026/ref1D_fine.jl -- flexOPT 1-D control for figure B (22 Dec 2026): PREM + Q, OPT5 on a finer
# radial grid (SPH25_1DH km, default 2.5; the cached p6 systems have h = 10 km, too coarse at 0.15 Hz), the 30° thrust
# of figure A at SPH25_SRCDEPTH (default 200 km), receivers every SPH25_DTH (5°) on φ = SPH25_PHI (30°), up to
# SPH25_REF_FMAX (0.15 Hz). Systems cached in data/dev/spherical25D_dec2026/sys1D_OPT5_h<h>.jld2.
DEV = (reload = false, steps = String[])
include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))
SPH_LIB = joinpath(@__DIR__, "..", "spherical1Delastic", "lib")
include(joinpath(@__DIR__, "..", "spherical1Delastic", "stages", "env.jl"))
include(joinpath(@__DIR__, "..", "spherical1Delastic", "stages", "configs.jl"))
using JLD2
h = parse(Float64, get(ENV, "SPH25_1DH", "2.5")); dep = parse(Float64, get(ENV, "SPH25_SRCDEPTH", "200"))
fmaxRef = parse(Float64, get(ENV, "SPH25_REF_FMAX", "0.15")); dth = parse(Float64, get(ENV, "SPH25_DTH", "5"))
φdeg = parse(Float64, get(ENV, "SPH25_PHI", "30")); δ = 30.0
dir = joinpath(flexopt_root, "data", "dev", "spherical25D_dec2026"); mkpath(dir)
sysFile = joinpath(dir, "sys1D_OPT5_h$(h).jld2")
prem = planet1D.getSet1Dmodel!(:PREM); Rprem = prem.averagedPlanetRadiusInKilometer
# 23 Dec 2026: LU vs banded solver on 3 frequencies spread to fmax (tlen/164)
s = JLD2.load(sysFile, "s")
srcs = Dict("thrust30" => pointSource(M = (sind(2δ), -cosd(2δ), 0.0, -sind(2δ), 0.0, 0.0)))
run(sol) = pointSourceSynthetics(s.psv, s.sh, Rprem; rs_km = Rprem - dep, sources = srcs, radial = (method = :lagrange, p = 4),
    anelastic = s.q, receiversθdeg = dth:dth:180, φr = deg2rad(φdeg), tlen = 3276.8/164, fmax = fmaxRef, omegaiTlen = 1e-4, solver = sol)["thrust30"]
a = run(:lu); b = run(:banded)
for c in (:ur, :uθ, :uφ)
    x = getfield(a, c); y = getfield(b, c)
    println("BANDCHECK $c: max|lu-banded|/max|lu| = ", maximum(abs.(x .- y)) / maximum(abs.(x)), "  per freq ", [maximum(abs.(x[k,:] .- y[k,:])) / maximum(abs.(x[k,:])) for k in 1:size(x,1)])
end
