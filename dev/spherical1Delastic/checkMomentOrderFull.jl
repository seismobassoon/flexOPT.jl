# dev/spherical1Delastic/checkMomentOrderFull.jl (Claude, 22 Dec 2026, asked by N. Fuji): the p8 global example (PREM, source
# 500 km, OPT5 h = 10 km, Γ source, full l: lmax = ωR/2.5 + 250 as in p8), the same tensor given in the old order
# (order=:rowwise, old tuple) and in the new default order, in one pass; maximum difference on ur, uθ, uφ.
#   julia --project=. -t 4 dev/spherical1Delastic/checkMomentOrderFull.jl
include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))
DEV = (reload=false, redo=String[], full=false)
include(joinpath(flexopt_root, "dev", "spherical1Delastic", "stages", "env.jl"))
include(joinpath(flexopt_root, "dev", "spherical1Delastic", "stages", "configs.jl"))
fmax = parse(Float64, get(ENV, "MO_FMAX", "0.01"))
srcs = Dict("old" => pointSource(M=(1.0, 0.6, -0.8, -0.3, 0.4, -0.7), order=:rowwise),
            "new" => pointSource(M=(1.0, -0.3, -0.7, 0.6, -0.8, 0.4)))
prem = planet1D.getSet1Dmodel!(:PREM); R = prem.averagedPlanetRadiusInKilometer
cfg = only(filter(c -> c.name == "OPT5", shConfigs)); gamma = sourceGammaStencils(cfg; verbose=false)
kw = (scheme="OPT5", configs=shConfigs, recipes=Dict{Any,Any}(), label="OPT5 h=10", nearRows=:clippedFamily)
psv = elasticGlobalSystem(:PSV, prem, elasticRadialGrid(prem; h=10.0, region=:all); kw...)
sh = elasticGlobalSystem(:SH, prem, elasticRadialGrid(prem; h=10.0, region=:outerSolid); kw...)
lmaxOf = ω -> ceil(Int, ω * R / 2.5) + 250
out = pointSourceSynthetics(psv, sh, R; rs_km=R - 500.0, sources=srcs, radial=(method=:gamma, p=sourceOrderOf("OPT5"), gamma=gamma),
                            receiversθdeg=10:10:170, φr=π / 2, tlen=3276.8, fmax=fmax, omegaiTlen=1e-4, lmaxOf=lmaxOf, verbose=false)
println("fmax = $fmax Hz, ", length(out["new"].ω), " frequencies, lmax at fmax = ", lmaxOf(2π * fmax), ", 17 stations")
for c in (:ur, :uθ, :uφ)
    a = getproperty(out["old"], c); b = getproperty(out["new"], c)
    println(rpad(string(c), 3), " max|u| = ", maximum(abs, b), "   max|old - new| = ", maximum(abs, a .- b), "   bitwise identical: ", isequal(a, b))
end
