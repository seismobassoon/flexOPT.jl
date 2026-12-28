# W3: Σ_j A_ij δ_j against brute force.  dlnVp or dlnVs = ±0.1 % in (a) PREM 3630-5600 km,
# (b) the mantle without the PREM zone that holds the source, (c) the whole mantle: synthetics of the perturbed models, filtered like the data, then
# δT by cross-correlation, δT by the linear formula ∫ J_T δu dt (diff % is A against
# this one) and δlnA in the same window.  P and S on Z, R and T.
weS = pointFromLatLon(weR, 500.0, -20.0, -178.0); weM = (1.0, 0.6, -0.8, -0.3, 0.4, -0.7)
"Point at distance Δ and azimuth az (deg) from P."
function wePoint(P, Δ, az)
    la, lo = π / 2 - P.θ, P.φ; d, a = deg2rad(Δ), deg2rad(az)
    l2 = asin(sin(la) * cos(d) + cos(la) * sin(d) * cos(a))
    return PointGeo(weR, π / 2 - l2, lo + atan(sin(a) * sin(d) * cos(la), cos(d) - sin(la) * sin(l2)))
end
weA = wePoint(weS, 60.0, 340.0)
weData = [(name="P  Z", Rcv=weA, comp=:Z, t1=535.0, t2=590.0), (name="P  R", Rcv=weA, comp=:R, t1=535.0, t2=590.0),
          (name="S  T", Rcv=weA, comp=:T, t1=990.0, t2=1060.0), (name="S  R", Rcv=weA, comp=:R, t1=990.0, t2=1060.0),
          (name="S  Z", Rcv=weA, comp=:Z, t1=990.0, t2=1060.0)]
weSys = weSystems(CFG, weModel)
for (f, r) in ((:force, weR), (:moment, weS.r)); computeSGTs(CFG, weVox, weModel, weSys, f, r); end
weRec = loadSGTs(CFG, weVox, :force, weR); weSrc = loadSGTs(CFG, weVox, :moment, weS.r)
weOut = eventRows(CFG, weVox, weModel, weSrc, weRec, weS, weM, weData)

# --- fast evaluation against the reference code of dev/spherical1DelasticKernel (random points)
let e = zeros(ComplexF32, length(weSrc.ω), 6), k = length(weSrc.ω) ÷ 2, worst = 0.0
    for (d, fam, P, a) in ((weSrc, :moment, weS, weM), (weRec, :force, weA, receiverDirection(:R, weS, weA)))
        disk = (family=fam, rs_km=d.rs, r_km=weVox.radii, θdeg=collect(0:CFG.θstep:180), pairs=d.pairs, strain=ComplexF64.(d.strain))
        for q in 1:20
            ir = 1 + (7q) % length(weVox.radii); θ = 0.1 + 0.14q; φ = 0.3q
            strainAt!(e, d, PoleSource(fam, a, P), ir, θ, φ)
            ref = collect(strainVector(sgtAt(disk, k, P, a, PointGeo(weVox.radii[ir], θ, φ))))
            worst = max(worst, norm(e[k, :] - ref) / norm(ref))
        end
    end
    @printf("strain, fast evaluation vs sgtAt: worst relative difference %.1e\n", worst)
end

# --- brute force
function wePerturbed(which, x, zones)
    m = deepcopy(weModel)
    for z in zones, c in (which === :Vp ? (m.C_Vpv, m.C_Vph) : (m.C_Vsv, m.C_Vsh)); c[z, :] .*= 1 + x; end
    return m
end
"Spectra (local r, θ, φ) at the receiver of the model `tag`, cached."
function weSynth(model, tag)
    params = Dict{String,Any}("stage" => "we_synth", "source" => (weS.r, weS.θ, weS.φ, weM...), "receiver" => (weA.θ, weA.φ), "codeVersion" => "v1-2026-12-22", "tag" => tag, "scheme" => CFG.scheme, "h" => CFG.h,
        "tlen" => CFG.tlen, "fmax" => chooseFmax(CFG), "omegaiTlen" => CFG.omegaiTlen, "attenuation" => CFG.attenuation)
    myProduceOrLoad(params, joinpath("dev", "forWenche"), "we_synth") do _
        s = weSystems(CFG, model; tag=tag); Rs, Mp = sourceToPole(:moment, weM, weS); θp, φp, T = frameOf(Rs, weA)
        y = pointSourceSynthetics(s.psv, s.sh, weR; rs_km=weS.r, sources=Dict("MT" => pointSource(M=Mp, order=:upper)),
            radial=(method=:lagrange, p=sourceOrderOf(CFG.scheme)), receiversθdeg=[θp], φr=φp, tlen=CFG.tlen,
            fmax=chooseFmax(CFG), omegaiTlen=CFG.omegaiTlen, anelastic=s.an, verbose=false, solver=:banded)["MT"]
        Dict("u" => [T * [y.ur[i, 1], y.uθ[i, 1], y.uφ[i, 1]] for i in eachindex(y.ω)])
    end["u"]
end
weTab = synthesisTables(CFG, weSrc.ω); weε = 0.001
weZones(f) = [z for z in 1:weModel.nzone if f(weModel.bottomRadius[z] + 1e-6, weModel.topRadius[z] - 1e-6)]
weHasS(a, b) = a < weS.r < b
weRegions = [("lower", "3630-5600 km", (a, b) -> a > 3630 && b < 5600),
             ("nosource", "mantle - source", (a, b) -> a > 3480 && b < 6346.6 && !weHasS(a, b)),
             ("mantle", "whole mantle", (a, b) -> a > 3480 && b < 6346.6)]
@printf("%-15s %-5s %-5s  %10s %10s %10s %7s   %10s %10s %7s\n", "region", "param", "datum", "dT xcorr", "dT linear", "dT A", "diff %", "dlnA brute", "dlnA A", "diff %")
for (key, reg, f) in weRegions, which in (:Vp, :Vs)
    weOpt("case", "all") in ("all", "$(key)_$(which)") || continue        # --case=lower_Vs: one of the six
    zs = weZones(f); inZ(r) = any(weModel.bottomRadius[z] < r < weModel.topRadius[z] for z in zs)
    up, um = (weSynth(wePerturbed(which, x, zs), "$(CFG.model)_$(which)_$(x)_$(key)") for x in (weε, -weε))
    sel = [j for j in 1:weVox.n if inZ((weVox.bounds[1, j] + weVox.bounds[2, j]) / 2)] .+ (which === :Vs ? weVox.n : 0)
    for (i, d) in enumerate(weData)
        n = collect(receiverDirection(d.comp, weS, d.Rcv)); ref = weOut.refs[i]
        tr(u) = synthesise(weTab, [dot(n, v) for v in u], ref.t)[1]
        a, b = tr(up), tr(um)
        dT = (ccDelay(ref.t, ref.u, a, ref.W) - ccDelay(ref.t, ref.u, b, ref.W)) / 2
        lT = sum(real.(ref.cT .* [dot(n, v) for v in (up .- um) ./ 2]))     # the linear measurement that A predicts
        dA = sum(ref.u .* ref.W .* (a .- b)) / 2 / sum(ref.u .^ 2 .* ref.W)
        pT = weε * sum(Float64, weOut.AT[sel, i]); pA = weε * sum(Float64, weOut.AA[sel, i])
        @printf("%-15s %-5s %-5s  %10.4f %10.4f %10.4f %7.2f   %10.5f %10.5f %7.2f\n", reg, which, d.name, dT, lT, pT, 100abs(pT - lT) / abs(lT), dA, pA, 100abs(pA - dA) / abs(dA)); flush(stdout)
    end
end
