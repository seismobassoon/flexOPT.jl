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
s = if isfile(sysFile)
    JLD2.load(sysFile, "s")
else
    recipes = Dict{Any,Any}(); kw = (scheme = "OPT5", configs = shConfigs, recipes = recipes, label = "OPT5_h$(h)")
    gP = elasticRadialGrid(prem; h = h, region = :all); gS = elasticRadialGrid(prem; h = h, region = :outerSolid)
    @time psv = elasticGlobalSystem(:PSV, prem, gP; kw...); @time sh = elasticGlobalSystem(:SH, prem, gS; kw...)
    @time q = (psv = anelasticSystems(:PSV, prem, gP; kw...), sh = anelasticSystems(:SH, prem, gS; kw...))
    x = (scheme = "OPT5", psv = psv, sh = sh, q = q); jldsave(sysFile; s = x); println("systems -> ", sysFile); x
end
# SPH25_MT=orders (29 Dec 2026, figure B per order): the thrust split by azimuthal order:
# m = 0: Mrr and (Mθθ + Mφφ)/2 on the diagonal; m = 1: Mrθ; m = 2: (Mθθ − Mφφ)/2 (Mθφ = 0 here); the three sum to thrust30.
mtKind = get(ENV, "SPH25_MT", "thrust30"); sδ, cδ = sind(2δ), cosd(2δ)
# Written in the upper order (Mrr, Mrθ, Mrφ, Mθθ, Mθφ, Mφφ) with order = :upper: pointSource reads diagonal first by
# default since 22 Dec 2026 (5717c7c). thrust30_upper / thrust30_diag: the intended thrust and the tuple of the
# 23 Dec reference read diagonal first, for the check.
up(M) = pointSource(M = M, order = :upper)
srcs = mtKind == "orders" ?
    Dict("m0" => up((sδ, 0.0, 0.0, -sδ / 2, 0.0, -sδ / 2)), "m1" => up((0.0, -cδ, 0.0, 0.0, 0.0, 0.0)),
         "m2" => up((0.0, 0.0, 0.0, -sδ / 2, 0.0, sδ / 2)), "thrust30_upper" => up((sδ, -cδ, 0.0, -sδ, 0.0, 0.0)),
         "thrust30_diag" => pointSource(M = (sδ, -cδ, 0.0, -sδ, 0.0, 0.0))) :
    Dict("thrust30" => pointSource(M = (sδ, -cδ, 0.0, -sδ, 0.0, 0.0)))
@time r = pointSourceSynthetics(s.psv, s.sh, Rprem; rs_km = Rprem - dep, sources = srcs, radial = (method = :lagrange, p = 4),
    anelastic = s.q, receiversθdeg = dth:dth:180, φr = deg2rad(φdeg), tlen = 3276.8, fmax = fmaxRef, omegaiTlen = parse(Float64, get(ENV, "SPH25_OMEGAI", "1e-4")),
    solver = Symbol(get(ENV, "SPH_SOLVER", "lu")))
pack(x) = (ω = x.ω, ωI = x.ωI, tlen = x.tlen, θdeg = collect(x.θdeg), ur = x.ur, uθ = x.uθ, uφ = x.uφ, φdeg = φdeg)
fn = joinpath(dir, "ref1D_mt_d$(Int(dep))_$(mtKind == "orders" ? "orders" : "thrust30")_OPT5h$(h)_Q_f$(fmaxRef)_dth$(dth)_phi$(φdeg)$(haskey(ENV, "SPH25_OMEGAI") ? "_wi" * ENV["SPH25_OMEGAI"] : "").jld2")
jldsave(fn; Dict(Symbol(k) => pack(v) for (k, v) in r)...); println("saved -> ", fn)
