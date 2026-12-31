# dev/cmbSGT/inv/validateBorn.jl   (Claude, 31 Dec 2026)
# δu_Z of a 1-D δlnVp shell in the lower mantle: volume integral with the dilatation tables of scatterKernels.jl
# (3-D quadrature, generic source, receiver and tensor) against the central difference of two 1-D solutions.
include(joinpath(@__DIR__, "..", "env.jl")); include(joinpath(@__DIR__, "..", "lib", "seismograms.jl")); include(joinpath(@__DIR__, "scatterKernels.jl"))
include(joinpath(flexopt_root, "dev/spherical1Delastic/lib/elastic1D_checks.jl"))
R = 6371.0; h = length(ARGS) > 0 ? parse(Float64, ARGS[1]) : 10.0; tlen = 1000.0; ωI = log(100) / tlen
mdl(e) = layeredPSVModel(; R=R, radii=[0.0, 3480.0, 3880.0, 5000.0, 6371.0], ρ=[[11.0, 0, -2.0, 0], 5.4, 5.0, [4.0, 0.0, 0.0, 0.0]],
    Vp=[[10.0, 0, -1.5, 0], 13.5 * (1 + e), 12.5, [9.0, 1.0, 0.0, 0.0]], Vs=[0.0, 7.2, 6.8, [5.0, 0.5, 0.0, 0.0]])
rec = Dict{Any,Any}()
function systems(e)
    m = mdl(e); kw = (scheme="OPT5", configs=shConfigs, recipes=rec, nearRows=:clippedFamily, label="v")
    psv = windowedGlobalSystem(:PSV, m, elasticRadialGrid(m; h=h, region=:all); kw...); sh = windowedGlobalSystem(:SH, m, elasticRadialGrid(m; h=h, region=:outerSolid); kw...)
    return (model=m, psv=psv, sh=sh, an=(psv=nothing, sh=nothing), p=sourceOrderOf("OPT5"))
end
gamma = sourceGammaStencils(only(filter(c -> c.name == "OPT5", shConfigs)); verbose=false)
S = (la=-8.0, lo=-71.0, z=581.0); G = (la=40.0, lo=60.0); M = (1.0, 0.6, -0.8, -0.3, 0.4, -0.7)
Δ, az = distAz(S.la, S.lo, G.la, G.lo); println("distance $(rad2deg(Δ)), azimuth $(rad2deg(az))")
ωs = 2π .* [6, 12, 20] ./ tlen; lm(ω) = ceil(Int, ω * R / 4) + 40; rs = R - S.z
run(sys, fam, r0, radii) = computeSGTRadial(sys; family=fam, rs_km=r0, radii=radii, ωs=ωs, ωI=ωI, lmaxOf=lm, T=ComplexF64, anelastic=false, gamma=gamma, verbose=false)
uz(sys) = (a = run(sys, :force, R, [rs]); [verticalFromForce(a.rad[i][1, :, :], rs, R, Δ, az, M; l1=10^6, l2=10^6) for i in eachindex(ωs)])
e = 1e-3; sys0 = systems(0.0); up = uz(systems(e)); um = uz(systems(-e)); u0 = uz(sys0); fd = (up - um) ./ 2e
tt = run(sys0, :moment, rs, [R]); us = surfaceSpectra(tt, :moment, rs, R, R, [rad2deg(Δ)], M, π - az)[:, 1, 1]
println("vertical by RSGT against TSGT: ", maximum(abs, us - u0) / maximum(abs, us))
x, w = gaussLegendre(8); rq = 3680.0 .+ 200.0 .* x; wq = 200.0 .* w
aS = run(sys0, :moment, rs, rq); aR = run(sys0, :force, R, rq); θg = collect(0.0:0.25:180.0); X = legendreX(maximum(lm.(ωs)), θg)
# check of the table itself
i0 = 2; DS = dilatationTable(aS.rad[i0], rq, R, rs, :moment, X); st, _ = radialToDisk(aS.rad[i0], rq, R, rs, :moment, θg[41:40:681]); pr = sgtPairs(:moment).strain
trs(s) = sum(st[ip, :, :] for (ip, (q, c)) in enumerate(pr) if q == s && c <= 3)
println("dilatation table against the strain tables: ", [norm(DS[:, 41:40:681, c] - a) / norm(a) for (c, a) in ((1, trs(1)), (2, trs(4) + trs(6)), (3, trs(2)), (4, trs(4) - trs(6)))])
ξ(r) = r / R; mod2 = [2 * 5.4 * (13.5)^2 for _ in rq]; mt = elasticMaterials(sys0.model, 2, 3680 / R); println("2(λ+2μ): ", mod2[1], " solver ", 2 * mt.A)
nla = 180; xg, wg = gaussLegendre(nla); lons = 0:1.0:359.0
born = zeros(ComplexF64, length(ωs))
for i in eachindex(ωs)
    DS = dilatationTable(aS.rad[i], rq, R, rs, :moment, X); DR = dilatationTable(aR.rad[i], rq, R, R, :force, X)[:, :, 1]
    lin(D, ir, θ) = (q = clamp(θ / 0.25, 1, 718.999); j = floor(Int, q); s = q - j;                   # cubic in θ
        (-s*(s-1)*(s-2)/6) * D[ir, j] + ((s+1)*(s-1)*(s-2)/2) * D[ir, j+1] + (-(s+1)*s*(s-2)/2) * D[ir, j+2] + ((s+1)*s*(s-1)/6) * D[ir, j+3])
    acc = zeros(ComplexF64, length(rq))
    for (xx, ww) in zip(xg, wg), lo in lons
        la = asind(xx); a, b = distAz(S.la, S.lo, la, lo); c, _ = distAz(G.la, G.lo, la, lo); m4 = moment4(turned(M, b))
        for ir in eachindex(rq)
            acc[ir] += ww * sum(m4[k] * lin(view(DS, :, :, k), ir, rad2deg(a)) for k in 1:4) * lin(DR, ir, rad2deg(c))
        end
    end
    born[i] = -sum(wq .* rq .^ 2 .* 2 .* mt.A .* acc) * deg2rad(1.0)
    println("f=$(round(ωs[i] / 2π; digits=4)) Hz  |δu/u| per unit dlnVp $(abs(fd[i] / u0[i]))  Born $(born[i])  difference $(fd[i])  relative $(abs(born[i] - fd[i]) / abs(fd[i]))")
end
