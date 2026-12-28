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
v1M = momentTensor((0.0, 0.0, 0.0, 0.0, 0.0, 1.0))     # Mθφ, vertical strike-slip: SH radiated along the equator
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
    sp = pointSourceSynthetics(psv, sh, Rp; rs_km=v1S.r, sources=Dict("MT" => pointSource(M=Mp, order=:upper)),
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

println("\n---- kernels on the great-circle section (disk) and at the CMB (map)")
kern(Q) = vsqsKernelAt(dS, dR, v1S, v1M, v1R, v1n, Q, w; model=prem, form=v1Form)
v1Labels = ((:T_lnVs, "dT_dlnVs", "δT / δln Vs"), (:T_q, "dT_dq", "δT / δq"),
            (:A_lnVs, "dlnA_dlnVs", "δln A / δln Vs"), (:A_q, "dlnA_dq", "δln A / δq"))
lons = collect(-10.0:0.5:(v1Δ + 10)); rs = collect(3485.0:20.0:6365.0)
@time sec = [kern(PointGeo(r, π / 2, deg2rad(lo))) for r in rs, lo in lons]
# disk: the great-circle plane seen from the pole, mid-path at the top
v1ang(lo) = π / 2 - deg2rad(lo - v1Δ / 2)
X = [r * cos(v1ang(lo)) for r in rs, lo in lons]; Y = [r * sin(v1ang(lo)) for r in rs, lo in lons]
circ(r) = (a = range(0, 2π; length=361); (r .* cos.(a), r .* sin.(a)))
for (k, lab, ttl) in v1Labels
    K = [getfield(x, k) for x in sec]; lim = quantile_abs(K, 0.99)
    fig = Figure(size=(900, 800)); ax = Axis(fig[1, 1]; aspect=DataAspect(),
        title="$(ttl), SHdiff on T, Δ = $(v1Δ)°, depth $(v1Depth) km, $(v1Scheme), $(v1Form)")
    hidedecorations!(ax); hidespines!(ax)
    hm = surface!(ax, X, Y, zeros(size(X)); color=K, colormap=:balance, colorrange=(-lim, lim), shading=NoShading)
    for (r, st) in ((Rp, :solid), (3480.0, :solid), (1221.5, :dash), (Rp - 660.0, :dot))
        lines!(ax, circ(r)...; color=:gray40, linewidth=1, linestyle=st)
    end
    scatter!(ax, [v1S.r * cos(v1ang(0.0))], [v1S.r * sin(v1ang(0.0))]; marker=:star5, markersize=18, color=:black)
    scatter!(ax, [Rp * cos(v1ang(v1Δ))], [Rp * sin(v1ang(v1Δ))]; marker=:utriangle, markersize=16, color=:black)
    Colorbar(fig[1, 2], hm; label="per km³"); devSave(fig, "v1_disk_$(lab)")
end
v1rCMB = 3485.0                    # 5 km above the CMB (upper side)
lats = collect(-60.0:1.5:60.0); lonm = collect(-40.0:1.5:(v1Δ + 40))
@time cmb = [kern(PointGeo(v1rCMB, deg2rad(90 - la), deg2rad(lo))) for la in lats, lo in lonm]
for (k, lab, ttl) in v1Labels
    K = [getfield(x, k) for x in cmb]; lim = quantile_abs(K, 0.995)
    fig = Figure(size=(1100, 520)); ax = Axis(fig[1, 1]; aspect=DataAspect(), xlabel="longitude (°)", ylabel="latitude (°)",
        title="$(ttl) at r = $(v1rCMB) km (CMB + 5 km), SHdiff Δ = $(v1Δ)°")
    hm = heatmap!(ax, lonm, lats, permutedims(K); colormap=:balance, colorrange=(-lim, lim))
    lines!(ax, [0.0, v1Δ], [0.0, 0.0]; color=:black, linewidth=0.8, linestyle=:dash)
    scatter!(ax, [0.0], [0.0]; marker=:star5, markersize=16, color=:black)
    scatter!(ax, [v1Δ], [0.0]; marker=:utriangle, markersize=14, color=:black)
    Colorbar(fig[1, 2], hm; label="per km³"); devSave(fig, "v1_cmb_$(lab)")
end
