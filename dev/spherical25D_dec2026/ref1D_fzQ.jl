# dev/spherical25D_dec2026/ref1D_fzQ.jl -- 1-D references for the viscoelastic 2.5-D test: the vertical force f_z at
# 590 km on the pole, PREM, DSMconv h = 5 km (the cached p6 systems of dev/spherical1Delastic, which carry the
# anelastic 1/Q parts), elastic and anelastic (DSM complex moduli, 1 Hz reference), receivers 10°…180°.
# Output: data/dev/spherical25D_dec2026/ref1D_fz_Q.jld2 with "elastic" and "anelastic" (ω, ωI, tlen, θdeg, ur).
DEV = (reload = false, steps = String[])
include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))
SPH_LIB = joinpath(@__DIR__, "..", "spherical1Delastic", "lib")
include(joinpath(@__DIR__, "..", "spherical1Delastic", "stages", "env.jl"))
using JLD2
sysFile = "/Users/nobuaki/Documents/Github/flexOPT/data/dev/spherical1Delastic/p6_systems_ea99e63b.jld2"
key = get(ENV, "SPH25_1DKEY", "DSMconv_ref")
fmaxRef = parse(Float64, get(ENV, "SPH25_REF_FMAX", "0.05"))   # 0.15 for the 12.5 s run (20 Dec 2026)
fsuf = fmaxRef == 0.05 ? "" : "_f$(fmaxRef)"        # DSMconv_ref (h 5 km) | OPT5 (flexOPT 1-D, h 10 km)
s = JLD2.load(sysFile, key)
prem = planet1D.getSet1Dmodel!(:PREM); Rprem = prem.averagedPlanetRadiusInKilometer
src = Dict("fz" => pointSource(f = (1.0, 0.0, 0.0)))
out = Dict{String,Any}()
for (tag, an) in (("elastic", nothing), ("anelastic", s.q))
    r = pointSourceSynthetics(s.psv, s.sh, Rprem; rs_km = Rprem - 590.0, sources = src, radial = (method = :lagrange, p = key == "OPT5" ? 4 : 2),
        anelastic = an, receiversθdeg = 10:10:180, φr = 0.0, tlen = 3276.8, fmax = fmaxRef, omegaiTlen = 1e-4)["fz"]
    out[tag] = (ω = r.ω, ωI = r.ωI, tlen = r.tlen, θdeg = collect(r.θdeg), ur = r.ur)
end
dir = joinpath(flexopt_root, "data", "dev", "spherical25D_dec2026"); mkpath(dir)
jldsave(joinpath(dir, key == "DSMconv_ref" ? "ref1D_fz_Q$(fsuf).jld2" : "ref1D_fz_Q_$(key)$(fsuf).jld2"); elastic = out["elastic"], anelastic = out["anelastic"])
println("saved; ‖anelastic − elastic‖/‖elastic‖ (u_r) = ", norm(out["anelastic"].ur .- out["elastic"].ur) / norm(out["elastic"].ur))
