# dev/VsQsCMBglobal/stages/v1_kernels.jl
# V1: Vs and Qs kernels of cross-correlation traveltime and amplitude, one source-receiver
# pair on anelastic PREM, frequency-domain Q partials of Fuji et al. (2010).
#   * check: brute-force synthetics with Qμ(D'') × (1 ± ε) vs the linear predictions
#     Re Σ cT δu and Re Σ cA δu (tests weights + attenuation in the disks);
#   * figures: T_lnVs, T_q, A_lnVs, A_q on the great-circle section.
# Geometry is a placeholder until the real event/station headers are in (inspect_event.sh).
# ASSUMPTIONS: SHdiff window guessed from Δ and depth -- check v1_trace.png and set v1Window.

v1Scheme = "OPT3"; v1h = 10.0
v1tlen = 2048.0; v1fmax = 0.02; v1Oi = 1e-3          # T ≥ 50 s for the first test (data QC at 30 s)
v1Stride = 3; v1θstep = 0.5
v1Depth = 400.0; v1Δ = 110.0
v1Window = (1430.0, 1560.0)       # SHdiff guess for 400 km depth, 110°: CHECK v1_trace.png
v1Form = :dsm                     # :dsm = consistent with the forward; :fuji = Fuji et al. 2010 eq. 2
prem = planet1D.getSet1Dmodel!(:PREM)
Rp = prem.averagedPlanetRadiusInKilometer
v1S = PointGeo(Rp - v1Depth, π / 2, 0.0)
v1R = PointGeo(Rp, π / 2, deg2rad(v1Δ))
v1M = (0.0, 0.0, 0.0, 0.0, 1.0, 0.0)     # Mθφ, vertical strike-slip: SH radiated along the equator
v1n = receiverDirection(:T, v1S, v1R)

sys = kerSystems("PREM", v1Scheme, v1h)
psv, sh = sys["psv"], sys["sh"]
"1/Q, 1/Q² basis systems for `model` (PREM name or a model object with key `tag`), cached."
function vqAnelastic(modelName, model; tag=modelName)
    params = Dict{String,Any}("stage" => "vq_anelastic", "codeVersion" => CODE_VERSION_VQ["vq_anelastic"],
        "model" => tag, "scheme" => v1Scheme, "h" => v1h, "configs" => shConfigs,
        "equationRevisions" => EQUATION_REVISIONS)
    devRedo!("anelastic", params, VQ_CACHE_DIR, "vq_anelastic")
    myProduceOrLoad(params, VQ_CACHE_DIR, "vq_anelastic") do cfg
        gP = elasticRadialGrid(model; h=v1h, region=:all)
        gS = elasticRadialGrid(model; h=v1h, region=:outerSolid)
        kw = (scheme=v1Scheme, configs=shConfigs, recipes=kerRecipes, label=v1Scheme)
        Dict("an" => (psv=anelasticSystems(:PSV, model, gP; kw...), sh=anelasticSystems(:SH, model, gS; kw...)))
    end["an"]
end
an = vqAnelastic("PREM", prem)

v1Disks = Dict{Symbol,Any}()
for (family, rs) in ((:moment, v1S.r), (:force, v1R.r))
    params = Dict{String,Any}("stage" => "vq_disks", "codeVersion" => CODE_VERSION_VQ["vq_disks"],
        "family" => String(family), "rs" => rs, "scheme" => v1Scheme, "h" => v1h, "tlen" => v1tlen,
        "fmax" => v1fmax, "omegaiTlen" => v1Oi, "stride" => v1Stride, "θstep" => v1θstep, "rmin" => 3480.0,
        "anelastic" => true)
    devRedo!("disks", params, VQ_CACHE_DIR, "vq_disks")
    v1Disks[family] = myProduceOrLoad(params, VQ_CACHE_DIR, "vq_disks") do cfg
        Dict("disk" => computeSGTDisk(psv, sh, prem; family=family, rs_km=rs,
                 radii=diskRadii(psv; stride=v1Stride, rmin=3480.0), θdeg=0:v1θstep:180,
                 tlen=v1tlen, fmax=v1fmax, omegaiTlen=v1Oi, p=sourceOrderOf(v1Scheme), anelastic=an))
    end["disk"]
end
dS, dR = v1Disks[:moment], v1Disks[:force]
uω = [dot(collect(v1n), sgtAt(dS, k, v1S, v1M, v1R; which=:disp)) for k in eachindex(dS.ω)]
w = ccWeights(uω, dS.ω, dS.ωI, dS.tlen; window=v1Window)
let fig = Figure(size=(1100, 300)), ax = Axis(fig[1, 1]; xlabel="time (s)", title="reference T trace (anelastic PREM) and window")
    lines!(ax, w.t, w.u; color=:black); lines!(ax, w.t, w.W .* maximum(abs, w.u); color=:red)
    devSave(fig, "v1_trace")
end

println("\n---- check of the weights: Qμ(D'') × (1 ± ε), brute force vs linear")
Rs, Mp = sourceToPole(:moment, v1M, v1S); θp, φp, Tm = frameOf(Rs, v1R)
function v1ScaledQ(model, ε)
    m2 = deepcopy(model)
    z = findfirst(i -> model.bottomRadius[i] == 3480.0, 1:model.nzone)
    m2.C_Qμ[z, :] .*= (1 + ε)
    return m2
end
function v1SynthT(model, tag)
    a = vqAnelastic("PREM", model; tag=tag)
    sp = pointSourceSynthetics(psv, sh, Rp; rs_km=v1S.r, sources=Dict("MT" => pointSource(M=Mp)),
        radial=(method=:lagrange, p=sourceOrderOf(v1Scheme)), receiversθdeg=[θp], φr=φp, tlen=v1tlen,
        fmax=v1fmax, omegaiTlen=v1Oi, anelastic=a, verbose=false)["MT"]
    [dot(collect(v1n), Tm * [sp.ur[i, 1], sp.uθ[i, 1], sp.uφ[i, 1]]) for i in eachindex(sp.ω)]
end
let ε = 0.05
    # Qμ scaled in D'' only: the material operators are linear in 1/Q, so psv/sh stay the elastic ones
    up = v1SynthT(v1ScaledQ(prem, ε), "PREM_QmuDpp_p5"); um = v1SynthT(v1ScaledQ(prem, -ε), "PREM_QmuDpp_m5")
    tr(u) = ccWeights(u, dS.ω, dS.ωI, dS.tlen; window=v1Window).u
    dTp = ccDelay(w.t, w.u, tr(up), w.W); dTm = ccDelay(w.t, w.u, tr(um), w.W)
    dAp = dlnAmp(w.t, w.u, tr(up), w.W); dAm = dlnAmp(w.t, w.u, tr(um), w.W)
    δu = (up .- um) ./ 2
    @printf("δT   : brute (dT+ - dT-)/2 = %.4f s;   linear Re Σ cT δu = %.4f s\n", (dTp - dTm) / 2, real(sum(w.cT .* δu)))
    @printf("δlnA : brute (dA+ - dA-)/2 = %.5f;     linear Re Σ cA δu = %.5f\n", (dAp - dAm) / 2, real(sum(w.cA .* δu)))
end

println("\n---- kernels on the great-circle section")
kern(Q) = vsqsKernelAt(dS, dR, v1S, v1M, v1R, v1n, Q, w; model=prem, form=v1Form)
lons = collect(-10.0:1.0:(v1Δ + 10)); rs = collect(3490.0:25.0:6365.0)
@time sec = [kern(PointGeo(r, π / 2, deg2rad(lo))) for r in rs, lo in lons]
for (k, lab) in ((:T_lnVs, "dT_dlnVs"), (:T_q, "dT_dq"), (:A_lnVs, "dlnA_dlnVs"), (:A_q, "dlnA_dq"))
    K = [getfield(x, k) for x in sec]; lim = quantile_abs(K, 0.99)
    fig = Figure(size=(1100, 450)); ax = Axis(fig[1, 1]; xlabel="longitude along the equator (°)", ylabel="radius (km)",
        title="$(lab), SHdiff on T, Δ = $(v1Δ)°, depth $(v1Depth) km, $(v1Scheme), form $(v1Form)")
    hm = heatmap!(ax, lons, rs, permutedims(K); colormap=:balance, colorrange=(-lim, lim))
    Colorbar(fig[1, 2], hm); devSave(fig, "v1_section_$(lab)")
end
