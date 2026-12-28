# dev/spherical25D_dec2026/ref1D_mt.jl -- 1-D elastic references (DSMconv h 5 km, cached p6 systems) for the 2.5-D
# moment-tensor check: the 45° thrust of Paul's 2-D runs put at the pole, Mrr = 1, Mθθ = −1 (unit 1e18 N m; θ̂ = x
# on the meridian φ = 0), and its m = 0 part alone (Mrr = 1, Mθθ = Mφφ = −1/2); receivers on φ = 0, 10°…180°.
DEV = (reload = false, steps = String[])
include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))
SPH_LIB = joinpath(@__DIR__, "..", "spherical1Delastic", "lib")
include(joinpath(@__DIR__, "..", "spherical1Delastic", "stages", "env.jl"))
using JLD2
# 20 Dec 2026 options (defaults = the old file): SPH25_1DKEY (DSMconv_ref | OPT5 = flexOPT 1-D spherical), SPH25_Q (0 | 1:
# PREM Q, anelastic), SPH25_REF_FMAX (0.05), SPH25_DTH (10: receiver step in degrees), SPH25_PHI (0: receiver azimuth,
# degrees), SPH25_MT (thrust45 = the old pair | thrust30 = dip 30°, rake 90°, strike along y: Mrr = sin2δ, Mθθ = −sin2δ,
# Mrθ = −cos2δ, i.e. Cartesian Mzz, Mxx, Mxz of momentRHS25D; m = 0, 1, 2).
key = get(ENV, "SPH25_1DKEY", "DSMconv_ref"); useQ = get(ENV, "SPH25_Q", "0") == "1"
fmaxRef = parse(Float64, get(ENV, "SPH25_REF_FMAX", "0.05")); dth = parse(Float64, get(ENV, "SPH25_DTH", "10"))
φdeg = parse(Float64, get(ENV, "SPH25_PHI", "0")); mt = get(ENV, "SPH25_MT", "thrust45")
s = JLD2.load("/Users/nobuaki/Documents/Github/flexOPT/data/dev/spherical1Delastic/p6_systems_ea99e63b.jld2", key)
prem = planet1D.getSet1Dmodel!(:PREM); Rprem = prem.averagedPlanetRadiusInKilometer
δ = 30.0
srcs = mt == "thrust45" ? Dict("thrust" => pointSource(M = (1.0, 0.0, 0.0, -1.0, 0.0, 0.0)), "thrust_m0" => pointSource(M = (1.0, 0.0, 0.0, -0.5, 0.0, -0.5))) :
       mt == "parts" ?    # one Cartesian part at a time (21 Dec 2026, source diagnosis): Mzz; Mxx = Myy; Mxz; Mxx = −Myy
       Dict("Mzz" => pointSource(M = (1.0, 0.0, 0.0, 0.0, 0.0, 0.0)), "Mh" => pointSource(M = (0.0, 0.0, 0.0, 1.0, 0.0, 1.0)),
            "Mxz" => pointSource(M = (0.0, 1.0, 0.0, 0.0, 0.0, 0.0)), "Md" => pointSource(M = (0.0, 0.0, 0.0, 1.0, 0.0, -1.0))) :
       Dict("thrust30" => pointSource(M = (sind(2δ), -cosd(2δ), 0.0, -sind(2δ), 0.0, 0.0)))
r = pointSourceSynthetics(s.psv, s.sh, Rprem; rs_km = Rprem - parse(Float64, get(ENV, "SPH25_SRCDEPTH", "590")), sources = srcs,
    radial = (method = :lagrange, p = key == "OPT5" ? 4 : 2), anelastic = useQ ? s.q : nothing, receiversθdeg = dth:dth:180,
    φr = deg2rad(φdeg), tlen = 3276.8, fmax = fmaxRef, omegaiTlen = 1e-4)
dir = joinpath(flexopt_root, "data", "dev", "spherical25D_dec2026"); mkpath(dir)
pack(x) = (ω = x.ω, ωI = x.ωI, tlen = x.tlen, θdeg = collect(x.θdeg), ur = x.ur, uθ = x.uθ, uφ = x.uφ, φdeg = φdeg)
old = mt == "thrust45" && key == "DSMconv_ref" && !useQ && fmaxRef == 0.05 && dth == 10 && φdeg == 0
suf = old ? "" : "_$(mt)_$(key)$(useQ ? "_Q" : "")_f$(fmaxRef)_dth$(dth)_phi$(φdeg)"
jldsave(joinpath(dir, "ref1D_mt_d$(get(ENV, "SPH25_SRCDEPTH", "590"))$(suf).jld2"); Dict(Symbol(k) => pack(v) for (k, v) in r)...)
println("saved")
