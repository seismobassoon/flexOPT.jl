### A Pluto.jl notebook ###
# v1.1.2

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ a2feec6e-4ff9-415e-b66e-d2cbedc5dd09
begin
	using PlutoUI, Plots, ZipFile, DelimitedFiles, Downloads, LinearAlgebra, Printf
	gr(); default(fontfamily="sans-serif", titlefontsize=10, guidefontsize=9, legendfontsize=8)
	include(joinpath(@__DIR__, "MarsCore.jl"))
	TableOfContents(title="8 · Mars")
end

# ╔═╡ 723ba64b-64d3-41d2-b6f2-e40ad0735b7a
md"""
# 8 · Mars, pour de vrai : bon courage !
**flexOPT Lab — M2 Problème inverse · N. Fuji** · *A hidden Mars, raw data*

Notebook autonome : Pluto installe PlutoUI, Plots et ZipFile à la première ouverture ; le problème direct est dans `MarsCore.jl`, à côté du notebook (le même que celui du labo en ligne, en Julia) ; les données (`mars_pluto_data.zip`) sont téléchargées une fois et posées à côté du notebook.

Les données d'un **Mars caché** (un modèle qu'on ne révèle pas), au format brut :
* `waveforms/*.csv` : 8 enregistrements de la station InSight (Z et H, 0,02–4 Hz, Δt = 0,1 s) — **aucun pointé** : c'est à vous ;
* `events.csv` : position, distance et profondeur de chaque événement ; **l'heure origine n'est pas donnée** ;
* `neutrinos.csv` : 10⁷ neutrinos atmosphériques vus par un détecteur parfait **fictif** au même endroit (νμ et νe, par direction et énergie) ;
* `geodesy.csv` : masse et moment d'inertie.

Le plan : (1) regarder les données ; (2) écrire le problème direct (fourni : temps des rais, neutrinos, masse et inertie) ; (3) comprendre les **dérivées de Fréchet** en 1-D ; (4) inverser avec une **régularisation** et des barres d'erreur ; (5) jouer avec les **formes d'onde complètes** (SH et P-SV) en faisant glisser le modèle, CMB comprise.
"""

# ╔═╡ 1af64d30-a7cf-4d6f-ad0f-32d6841c4e06
md"## 1 · Les données"

# ╔═╡ cd472b22-0519-4649-903e-61ea28093a0f
begin
	MARS_DATA_URL = "https://www.dropbox.com/scl/fi/p168xgj6ul3vepfkv4fzm/mars_pluto_data.zip?rlkey=f5rgu3y6zux8zh6zm2c3sxsma&dl=1"      # sinon, posez mars_pluto_data.zip à côté du notebook
	marsDir = joinpath(@__DIR__, "mars_pluto_data")
	if !isdir(marsDir)
		marsZip = joinpath(@__DIR__, "mars_pluto_data.zip")
		if !isfile(marsZip)
			isempty(MARS_DATA_URL) && error("posez mars_pluto_data.zip à côté du notebook, ou mettez son lien dans MARS_DATA_URL")
			Downloads.download(MARS_DATA_URL, marsZip)
		end
		rz = ZipFile.Reader(marsZip)
		for f in rz.files
			endswith(f.name, "/") && continue
			out = joinpath(@__DIR__, f.name); mkpath(dirname(out)); write(out, read(f))
		end
		close(rz)
	end
	marsRead(f) = readdlm(joinpath(marsDir, f), ','; comments=true, comment_char='#')
	marsEvents = marsRead("events.csv"); marsNu = marsRead("neutrinos.csv"); marsGeo = marsRead("geodesy.csv")
	Markdown.parse("Événements : " * join(["**$(marsEvents[k, 1])** ($(marsEvents[k, 2]), Δ = $(marsEvents[k, 5])°, $(marsEvents[k, 6]) km)" for k in axes(marsEvents, 1)], ", ") *
		"\n\nMasse $(marsGeo[1, 2]) ± $(marsGeo[1, 3]) kg ; C/MR² = $(marsGeo[2, 2]) ± $(marsGeo[2, 3]) ; $(Int(sum(marsNu[:, 6]))) neutrinos.")
end

# ╔═╡ 4d6373ba-66ae-49de-a9d0-d8fc3fbc86cd
md"""
événement $(@bind marsEv Select(["cf", "s1222a", "s1094b", "s1000a", "q1", "i2", "q3", "i4"]; default="s1222a"))
 début (s) $(@bind marsT0 Slider(0:20:2400; default=0, show_value=true))
 durée (s) $(@bind marsW Slider(50:50:3000; default=1200, show_value=true))
"""

# ╔═╡ 15c6b54e-b530-4f99-80f9-8f92ec04257b
let
	w = marsRead(joinpath("waveforms", "$(marsEv).csv"))
	t = Float64.(w[:, 1]); sel = findall(x -> marsT0 <= x <= marsT0 + marsW, t)
	if isempty(sel)
		md"*(fenêtre vide : diminuez le début)*"
	else
		k = findfirst(==(marsEv), string.(marsEvents[:, 1]))
		ttl = "$(marsEv) — $(marsEvents[k, 2]), Δ = $(marsEvents[k, 5])°, profondeur $(marsEvents[k, 6]) km"
		pz = plot(t[sel], Float64.(w[sel, 2]); c=:black, lw=0.6, ylabel="Z", title=ttl, legend=false)
		ph = plot(t[sel], Float64.(w[sel, 3]); c=:navy, lw=0.6, ylabel="H", xlabel="temps depuis le début de l'enregistrement (s)", legend=false)
		plot(pz, ph; layout=(2, 1), size=(900, 420))
	end
end

# ╔═╡ d8b8ac4c-8a14-4553-ba59-3cb0b9f8a3ae
let
	cz = sort(unique(Float64.(marsNu[:, 2]))); E = sort(unique(Float64.(marsNu[:, 4])))
	row(fl, c, e) = findfirst(k -> marsNu[k, 1] == fl && marsNu[k, 2] == c && marsNu[k, 4] == e, axes(marsNu, 1))
	ratio(fl) = [marsNu[row(fl, c, e), 6] / marsNu[row(fl, c, e), 7] for e in E, c in cz]
	hm(fl, ttl) = heatmap(cz .+ (cz[2] - cz[1]) / 2, 1:length(E), ratio(fl); c=:balance, clims=(0, 2), yticks=(1:length(E), string.(E)),
		xlabel="cos z (−1 : à travers le centre)", ylabel="E min (GeV)", title=ttl)
	plot(hm("numu", "νμ : comptes / sans oscillation"), hm("nue", "νe : comptes / sans oscillation"); layout=(1, 2), size=(900, 320))
end

# ╔═╡ d5f971f8-bce3-4e90-8851-ddc2ea65dc88
md"""
### Vos pointés
L'heure origine n'est pas connue : pour chaque événement il faut **au moins deux phases**, et l'on ajuste les différences (S − P, ScS − S…). Lisez les temps sur les traces ci-dessus (temps depuis le début de l'enregistrement) et complétez :
"""

# ╔═╡ 414aba86-e75a-4568-b7ff-97ca0774e8cc
begin
	# vos pointés : événement => (phase => temps depuis le début de l'enregistrement, en s); σ des pointés en s
	picks = Dict{String,Dict{String,Float64}}(
		# "s1222a" => Dict("P" => 0.0, "S" => 0.0),
	)
	σpick = 2.0
	md"$(sum(length, values(picks); init=0)) pointés sur $(length(picks)) événements."
end

# ╔═╡ f1721083-ea0b-41ed-a836-594fb5f917fa
md"""
## 2 · Le problème direct : votre modèle
Faites glisser le modèle (profondeurs, et facteurs appliqués au modèle de départ) ; les mêmes curseurs servent au bac à sable de la partie 5.

croûte (km) $(@bind sd1 Slider(20:2:90; default=50, show_value=true)) transition (km) $(@bind sd2 Slider(400:20:1500; default=1000, show_value=true))
 **profondeur de la CMB (km)** $(@bind sCMB Slider(1300:10:2000; default=1560, show_value=true)) couche fondue (km) $(@bind sHM Slider(0:10:300; default=0, show_value=true))

V<sub>P</sub> manteau sup. × $(@bind sUP Slider(0.9:0.005:1.15; default=1.0, show_value=true)) V<sub>S</sub> manteau sup. × $(@bind sUS Slider(0.9:0.005:1.15; default=1.0, show_value=true))
 V<sub>P</sub> manteau inf. × $(@bind sLP Slider(0.9:0.005:1.2; default=1.0, show_value=true)) V<sub>S</sub> manteau inf. × $(@bind sLS Slider(0.9:0.005:1.2; default=1.0, show_value=true))
 ρ manteau × $(@bind sMR Slider(0.85:0.005:1.2; default=1.0, show_value=true)) ρ noyau × $(@bind sCR Slider(0.8:0.005:1.3; default=1.0, show_value=true)) Z/A noyau $(@bind sZA Slider(0.44:0.002:0.5; default=0.5, show_value=true))
"""

# ╔═╡ 4f56723e-0e54-4b04-bd66-b1c9af483690
begin
	function sliderModel(d1, d2, cmb, hm, up, us, lp, ls, mr, cr, za)
		m = startModel(); m.d1 = d1; m.d2 = d2; m.rc = MARS_R - cmb; m.hm = hm
		m.L[:umantle][:vp] .*= up; m.L[:umantle][:vs] .*= us; m.L[:lmantle][:vp] .*= lp; m.L[:lmantle][:vs] .*= ls
		for l in (:umantle, :lmantle); m.L[l][:rho] .*= mr; end
		m.L[:core][:rho] .*= cr; m.L[:core][:zoa] = za
		m
	end
	myModel = sliderModel(sd1, sd2, sCMB, sHM, sUP, sUS, sLP, sLS, sMR, sCR, sZA)
	checkModel(myModel) || md"**Modèle incohérent** : croûte < transition < couche fondue + noyau."
end

# ╔═╡ 714cdf1e-7f34-4e1b-b537-b438d60b9486
begin
	# data in arrays: events, neutrino grid, geodesy
	evId = string.(marsEvents[:, 1]); evDist = Float64.(marsEvents[:, 5]); evDepth = Float64.(marsEvents[:, 6])
	czEdges = sort(unique(Float64.(marsNu[:, 2]))); czs = czEdges .+ (czEdges[2] - czEdges[1]) / 2
	eb = vcat(sort(unique(Float64.(marsNu[:, 4]))), maximum(Float64.(marsNu[:, 5])))
	nuObs(fl) = [marsNu[findfirst(k -> marsNu[k, 1] == fl && marsNu[k, 2] == c && marsNu[k, 4] == e, axes(marsNu, 1)), 6] for c in czEdges, e in eb[1:end-1]]
	Nmu, Nel = Float64.(nuObs("numu")), Float64.(nuObs("nue"))
	exposure = sum(Float64.(marsNu[:, 7]))
	geoObs = (M=Float64(marsGeo[1, 2]), σM=Float64(marsGeo[1, 3]), moi=Float64(marsGeo[2, 2]), σmoi=Float64(marsGeo[2, 3]))
	md"Grille neutrinos : $(length(czs)) directions × $(length(eb) - 1) énergies ; exposition $(round(Int, exposure))."
end

# ╔═╡ adfb1bf2-ade0-4ed0-bb52-1c0957e90966
begin
	function forwardTable(m)
	checkModel(m) || return md""
	rows = String[]
	for (k, id) in enumerate(evId)
		arr = arrivals(m, deg2rad(evDist[k]), evDepth[k])
		push!(rows, "| $(id) | $(evDist[k])° | " * join(["$(a[1]) $(round(a[2]; digits=1))" for a in arr], ", ") * " |")
	end
	g = massMoI(m)
	Markdown.parse("| événement | Δ | temps prédits depuis l'origine (s) |\n|:--|--:|:--|\n" * join(rows, "\n") *
		"\n\nMasse : $(@sprintf("%.4e", g.M)) kg (observée $(@sprintf("%.4e", geoObs.M)) ± $(@sprintf("%.0e", geoObs.σM))) ; C/MR² = $(round(g.moi; digits=4)) (observé $(geoObs.moi) ± $(geoObs.σmoi)).")
	end
	forwardTable(myModel)
end

# ╔═╡ cb71052b-628b-4a9c-b065-9748a373814f
md"""
## 3 · Les dérivées de Fréchet en 1-D
Pour un petit changement δm(r) du modèle, chaque donnée change de

$$\delta d_i = \int_0^R K_i(r)\,\frac{\delta m(r)}{m(r)}\,dr \;+\; \sum_{\text{interfaces } b} B_{i,b}\,\delta h_b .$$

$K_i(r)$ est le **noyau de Fréchet** (sensibilité de la donnée à la couche de rayon r), $B_{i,b}$ la sensibilité à la profondeur $h_b$ d'une interface. Avec des paramètres $m_k$ (couches mises à l'échelle, profondeurs), la jacobienne est $J_{ik} = \partial d_i/\partial m_k = \int K_i(r)\,\partial \ln m(r)/\partial m_k\,dr$ (ou $B_{i,b}$).

**Temps de trajet.** $T = \int_{\text{rai}} ds/v$. Par le principe de Fermat, le trajet est stationnaire : le changer ne modifie T qu'au second ordre. À rai fixé,

$$\delta T = -\int_{\text{rai}} \frac{\delta v}{v}\,\frac{ds}{v}\quad\Rightarrow\quad \frac{\partial T}{\partial \ln v_k} = -t_k \quad(\text{le temps passé dans la coquille } k).$$

Pour une interface de rayon $r_b$, avec la lenteur verticale $\eta = \sqrt{1/v^2 - p^2/r^2}$ : réflexion (PcP, ScS) $\delta T = -2\eta_{\text{dessus}}\,\delta r_b$ par rebond ; transmission $\delta T = (\eta_{\text{dessus}} - \eta_{\text{dessous}})\,\delta r_b$.

**Neutrinos.** $S = \prod_k e^{-iH(n_{e,k})L_k}$, $N \propto \int \Phi\,\sigma\,|S_{\alpha\beta}|^2$ ; changer $n_e$ dans un segment change S au milieu du produit : $\delta P = 2\,\mathrm{Re}[S^*_{\alpha\beta}\,\delta S_{\alpha\beta}]$ avec $\delta S = S_{\text{après}}\,(-iL_k\,\partial H/\partial n_e\,\delta n_e)\,S_{\text{avant}}$. Pas de formule fermée simple : on perturbe chaque tranche de la corde (différences finies).

**Masse et inertie.** Linéaires en ρ : $K_M = 4\pi r^2\rho/M$, $K_{C/MR^2} = \frac{8\pi}{3} r^4\rho/(MR^2) - (C/MR^2)\,4\pi r^2\rho/M$.

donnée $(@bind kKind Select([:tt => "temps d'arrivée", :nu => "comptes de neutrinos", :mass => "masse", :moi => "moment d'inertie"]))
 événement $(@bind kEv Select(["cf", "s1222a", "s1094b", "s1000a", "q1", "i2", "q3", "i4"]; default="s1222a")) phase $(@bind kPh Select(collect(PHASES); default="S"))
 neutrino : cos z (bin) $(@bind kC Slider(1:10; default=1, show_value=true)) énergie (bin) $(@bind kE Slider(1:8; default=5, show_value=true)) saveur $(@bind kFl Select([:mu => "νμ", :e => "νe"]))
"""

# ╔═╡ 2db9c87d-4c5b-4912-bfad-01a7aeef10d8
begin
	function kernelView(m)
	checkModel(m) || return md""
	b = bounds(m); ifs = [(m.d1, "Moho"), (m.d2, "transition"), (MARS_R - m.rc, "CMB")]; m.hm > 0 && push!(ifs, (MARS_R - b[:molten][1], "couche fondue"))
	if kKind == :tt
		k = findfirst(==(kEv), evId); a = findfirst(x -> x[1] == kPh, arrivals(m, deg2rad(evDist[k]), evDepth[k]))
		a === nothing && return md"*Pas de $(kPh) à $(evDist[k])° pour ce modèle.*"
		arr = arrivals(m, deg2rad(evDist[k]), evDepth[k])[a]; st = shellTimes(m, kPh, arr[3], evDepth[k])
		d = [MARS_R - (s.r1 + s.r2) / 2 for s in st.sh]; K = [-st.t[q] / (st.sh[q].r1 - st.sh[q].r2) for q in eachindex(st.sh)]
		p = plot(d, K; xlabel="profondeur (km)", ylabel="K(r) (s par km, par δln v)", label="$(kPh) à $(evDist[k])°", lw=2, title="∂T/∂ln v : le temps passé à chaque profondeur")
		# checks: Σt = T; integral over the upper mantle against finite differences; boundary terms by finite differences
		key = kPh[1] == 'P' ? :vp : :vs; h = 1e-4; m2 = copy(m); m2.L[:umantle][key] .*= 1 + h
		b2 = arrivals(m2, deg2rad(evDist[k]), evDepth[k]); i2 = findfirst(x -> x[1] == kPh, b2)
		kin = sum(-st.t[q] for q in eachindex(st.sh) if st.sh[q].k == :umantle; init=0.0)
		dz(f, dd) = (m3 = copy(m); f(m3, dd); checkModel(m3) || return NaN; b3 = arrivals(m3, deg2rad(evDist[k]), evDepth[k]); i3 = findfirst(x -> x[1] == kPh, b3); i3 === nothing ? NaN : (b3[i3][2] - arr[2]) / dd)
		txt = "T = $(round(arr[2]; digits=2)) s = Σtₖ = $(round(sum(st.t); digits=2)) s ; manteau supérieur : ∫K = $(round(kin; digits=2)) s, différences finies $(i2 === nothing ? "—" : round((b2[i2][2] - arr[2]) / log(1 + h); digits=2)) s ; ∂T/∂(croûte) = $(round(dz((q, d) -> (q.d1 += d), 0.5); digits=3)) s/km, ∂T/∂(transition) = $(round(dz((q, d) -> (q.d2 += d), 1.0); digits=3)) s/km, ∂T/∂(profondeur CMB) = $(round(dz((q, d) -> (q.rc -= d), 1.0); digits=3)) s/km."
	elseif kKind == :nu
		nk = nuKernel(m, czs[kC], eb[kE], eb[kE+1], 40; flavour=kFl); th = MARS_R / 40
		p = plot(MARS_R .- nk.r, nk.K ./ th; xlabel="profondeur (km)", ylabel="δN/N par km, par δln(ρZ/A)", lw=2, label="cos z = $(round(czs[kC]; digits=2)), $(eb[kE])–$(eb[kE+1]) GeV", title="noyau d'un comptage de neutrinos")
		txt = "La corde ne descend pas sous r = R√(1 − cos²z) = $(round(MARS_R * sqrt(1 - czs[kC]^2); digits=0)) km : en dessous, K = 0. ΣK = $(round(sum(nk.K); digits=4))."
	else
		gk = geoKernels(m, 80); th = MARS_R / 80; K = kKind == :mass ? gk.KM : gk.KI
		p = plot(MARS_R .- gk.r, K ./ th; xlabel="profondeur (km)", lw=2, label=kKind == :mass ? "δM/M" : "δ(C/MR²)", title="noyau exact (linéaire en ρ)", ylabel="par km, par δln ρ")
		txt = "Intégrale : $(round(sum(K); digits=5)) (masse : 1 ; inertie : ≈ 0 — l'inertie dit où est la masse, pas combien)."
	end
	hline!(p, [0]; color=:gray, label=""); for (dd, lab) in ifs; vline!(p, [dd]; ls=:dash, color=:gray, label=""); annotate!(p, dd, 0, text(" " * lab, 7, :left, :gray)); end
	plot!(p; size=(900, 300)); [p, Markdown.parse(txt)]
	end
	kernelView(myModel)
end

# ╔═╡ 88c6a5a9-3163-40ac-8929-29e459ee9b41
md"""
## 4 · Inverser, régulariser, et donner des barres d'erreur
On minimise

$$\Phi(\mathbf m) = \tfrac12\,\|\mathbf r(\mathbf m)\|^2 + \tfrac12\,\varepsilon^2\,\|\Sigma^{-1}(\mathbf m - \mathbf m_{\text{a priori}})\|^2,\qquad r_i = \frac{d_i^{\text{obs}} - d_i(\mathbf m)}{\sigma_i},$$

par Gauss-Newton avec un amortissement de Levenberg-Marquardt λ (qui ne sert qu'à faire des pas sûrs et disparaît à la convergence) :

$$(\mathbf J^\mathsf T\mathbf J + \varepsilon^2\Sigma^{-2} + \lambda\,\mathrm{diag})\,\delta\mathbf m = -\mathbf J^\mathsf T\mathbf r - \varepsilon^2\Sigma^{-2}(\mathbf m - \mathbf m_{\text{a priori}}).$$

C'est le maximum a posteriori de la tâche 0 avec un a priori gaussien $\mathcal N(\mathbf m_{\text{a priori}}, \Sigma^2/\varepsilon^2)$. Après la convergence, $C_{\text{post}} = (\mathbf J^\mathsf T\mathbf J + \varepsilon^2\Sigma^{-2})^{-1}$ donne les barres d'erreur et les compromis, et $\mathbf R = C_{\text{post}}\,\mathbf J^\mathsf T\mathbf J$ la résolution. Choisir ε : $\|\mathbf r\|^2 \approx$ nombre de données (principe de l'écart), ou le coude de la courbe en L.

paramètres libres $(@bind freeP MultiCheckBox(["d1" => "croûte", "d2" => "transition", "cmb" => "profondeur CMB", "hm" => "couche fondue", "up" => "V_P man. sup.", "us" => "V_S man. sup.", "lp" => "V_P man. inf.", "ls" => "V_S man. inf.", "mr" => "ρ manteau", "cr" => "ρ noyau", "za" => "Z/A noyau"]; default=["d1", "cmb", "us", "ls", "mr", "cr"]))

données $(@bind useD MultiCheckBox(["tt" => "temps (vos pointés)", "nu" => "neutrinos", "geo" => "masse et inertie"]; default=["tt", "nu", "geo"]))
 ε $(@bind epsR Select([0.0, 0.1, 0.3, 1.0, 3.0, 10.0]; default=1.0)) a priori $(@bind priorKind Select([:start => "modèle de départ", :slider => "votre modèle (curseurs)"]))
 itérations $(@bind nGN Slider(1:15; default=8, show_value=true)) $(@bind runInv CheckBox(default=false)) Lancer (le modèle de départ de l'ajustement est celui des curseurs)
"""

# ╔═╡ b2288663-8579-43db-9528-3dbc0dd3abbd
begin
	# parameters: absolute (depths in km, Z/A) or multiplicative factors on the starting model; prior σ (our choice)
	PSIG = Dict("d1" => 20.0, "d2" => 150.0, "cmb" => 150.0, "hm" => 100.0, "za" => 0.01)
	psig(k) = get(PSIG, k, 0.05)
	getp(m, k) = k == "d1" ? m.d1 : k == "d2" ? m.d2 : k == "cmb" ? MARS_R - m.rc : k == "hm" ? m.hm : k == "za" ? m.L[:core][:zoa] :
		k == "up" ? m.L[:umantle][:vp][1] / 8.0 : k == "us" ? m.L[:umantle][:vs][1] / 4.5 : k == "lp" ? m.L[:lmantle][:vp][1] / 8.0 : k == "ls" ? m.L[:lmantle][:vs][1] / 4.5 :
		k == "mr" ? m.L[:umantle][:rho][1] / 3.5 : m.L[:core][:rho][1] / 6.0
	function setp!(m, k, x)
		k == "d1" && (m.d1 = x); k == "d2" && (m.d2 = x); k == "cmb" && (m.rc = MARS_R - x); k == "hm" && (m.hm = max(0, x)); k == "za" && (m.L[:core][:zoa] = x)
		k == "up" && (m.L[:umantle][:vp] .= 8.0x); k == "us" && (m.L[:umantle][:vs] .= 4.5x); k == "lp" && (m.L[:lmantle][:vp] .= 8.0x); k == "ls" && (m.L[:lmantle][:vs] .= 4.5x)
		k == "mr" && (m.L[:umantle][:rho] .= 3.5x; m.L[:lmantle][:rho] .= 3.5x); k == "cr" && (m.L[:core][:rho] .= 6.0x); m
	end
	modelOf(base, keys, x) = (m = copy(base); for (k, v) in zip(keys, x); setp!(m, k, v); end; m)
	"Normalised residuals (obs − model)/σ, grouped: times (one origin time per event, removed), neutrinos (Pearson), geodesy."
	function residuals(m, use)
		checkModel(m) || return nothing
		rt = Float64[]; rn = Float64[]; rg = Float64[]
		if "tt" in use
			for (id, pk) in picks
				length(pk) < 2 && continue; k = findfirst(==(id), evId); arr = arrivals(m, deg2rad(evDist[k]), evDepth[k])
				pred = Dict(a[1] => a[2] for a in reverse(arr))       # first arrival of each phase
				ph = [p for p in keys(pk) if haskey(pred, p)]; length(ph) < 2 && (append!(rt, fill(25.0, length(pk))); continue)
				sh = sum(pk[p] - pred[p] for p in ph) / length(ph)       # origin time (in record time)
				append!(rt, [(pk[p] - pred[p] - sh) / σpick for p in ph])
			end
		end
		if "nu" in use
			n = nuExpected(m, czs, eb, exposure)
			append!(rn, vec((Nmu .- n.mu) ./ sqrt.(max.(n.mu, 1)))); append!(rn, vec((Nel .- n.el) ./ sqrt.(max.(n.el, 1))))
		end
		if "geo" in use
			g = massMoI(m); append!(rg, [(geoObs.M - g.M) / geoObs.σM, (geoObs.moi - g.moi) / geoObs.σmoi])
		end
		(r=vcat(rt, rn, rg), n=(length(rt), length(rn), length(rg)))
	end
	md"Paramétrisation, résidus et a priori définis : à vous de les modifier (ajouter un paramètre, changer les σ…)."
end

# ╔═╡ 3ecca6dc-d30e-463f-9bb8-7fd505c26d59
if !runInv
	md"*(cochez Lancer : une itération = (nombre de paramètres + 1) problèmes directs ; quelques secondes chacun avec les neutrinos)*"
else
	invRes = let base = copy(myModel), keys = collect(freeP), use = collect(useD)
		x = [getp(base, k) for k in keys]; pm = priorKind == :start ? startModel() : base
		xp = [getp(pm, k) for k in keys]; sg = psig.(keys); e2 = epsR^2
		reg(x) = 0.5e2 * sum(((x .- xp) ./ sg) .^ 2)
		cur = residuals(modelOf(base, keys, x), use); Φ = 0.5sum(abs2, cur.r) + reg(x); hist = [Φ]; λ = 1.0
		function jac(x, cur)
			hcat([(xh = copy(x); h = k in ("d1", "d2", "cmb", "hm") ? 2.0 : k == "za" ? 0.002 : 0.005; xh[i] += h; rr = residuals(modelOf(base, keys, xh), use); rr === nothing ? zero(cur.r) : (rr.r .- cur.r) ./ h) for (i, k) in enumerate(keys)]...)
		end
		for it in 1:nGN
			J = jac(x, cur); A = J' * J + e2 * Diagonal(1 ./ sg .^ 2); g = J' * cur.r .+ e2 .* (x .- xp) ./ sg .^ 2; ok = false
			for _ in 1:6
				dx = -(A + λ * Diagonal(diag(A) .+ 1e-9)) \ g; xn = x .+ dx; t = residuals(modelOf(base, keys, xn), use)
				if t !== nothing && 0.5sum(abs2, t.r) + reg(xn) < Φ
					x, cur, Φ = xn, t, 0.5sum(abs2, t.r) + reg(xn); λ = max(1e-4, λ / 3); ok = true; break
				end
				λ *= 5
			end
			push!(hist, Φ); ok || break
		end
		J = jac(x, cur); G = J' * J; Cp = inv(Symmetric(G + e2 * Diagonal(1 ./ sg .^ 2) + 1e-12I)); Rm = Cp * G
		(keys=keys, x=x, σ=sqrt.(max.(diag(Cp), 0)), R=Rm, C=Cp, hist=hist, n=cur.n, chi2=sum(abs2, cur.r), J=J, model=modelOf(base, keys, x))
	end
	Markdown.parse("| paramètre | valeur | ± σ | résolution Rₖₖ |\n|:--|--:|--:|--:|\n" *
		join(["| $(k) | $(round(invRes.x[i]; sigdigits=5)) | $(round(invRes.σ[i]; sigdigits=2)) | $(round(invRes.R[i, i]; digits=2)) |" for (i, k) in enumerate(invRes.keys)], "\n") *
		"\n\nχ² = ‖r‖² = $(round(invRes.chi2; digits=1)) pour $(sum(invRes.n)) données ($(invRes.n[1]) temps, $(invRes.n[2]) neutrinos, $(invRes.n[3]) géodésie) ; trace(R) = $(round(tr(invRes.R); digits=2)) paramètres résolus.")
end

# ╔═╡ 172b2ac9-8915-48f9-a998-bb2a8c1aa20a
if runInv
	let K = invRes.keys, Cc = invRes.C ./ (invRes.σ * invRes.σ' .+ 1e-30)
		p1 = plot(0:length(invRes.hist)-1, invRes.hist; yscale=:log10, marker=:circle, xlabel="itération", ylabel="Φ", title="coût", legend=false)
		p2 = heatmap(K, K, Cc; c=:balance, clims=(-1, 1), title="corrélations a posteriori", yflip=true, xrotation=45)
		groups = [("temps", 1:invRes.n[1]), ("neutrinos", invRes.n[1]+1:invRes.n[1]+invRes.n[2]), ("géodésie", invRes.n[1]+invRes.n[2]+1:sum(invRes.n))]
		Sg = [isempty(r) ? 0.0 : norm(invRes.J[r, k]) for (_, r) in groups, k in eachindex(K)]; Sg ./= max.(maximum(Sg; dims=1), 1e-30)
		p3 = heatmap(K, first.(groups), Sg; c=:Oranges, title="‖∂r/∂m‖ par groupe (normalisé par colonne)", xrotation=45, yflip=true)
		plot(p1, p2, p3; layout=(1, 3), size=(1100, 320))
	end
else
	md""
end

# ╔═╡ 6034428c-1b40-45fc-a013-a0e34c54dda5
md"""
courbe en L : $(@bind runL CheckBox(default=false)) calculer (6 inversions, ε = 0,1 … 10)
"""

# ╔═╡ f6f01084-cdff-410e-90d1-faa6f4976a79
if runL && runInv
	let keys = invRes.keys, use = collect(useD), base = copy(myModel), xp = [getp(priorKind == :start ? startModel() : base, k) for k in keys], sg = psig.(keys)
		pts = map([0.1, 0.3, 1.0, 3.0, 10.0, 30.0]) do e
			x = [getp(base, k) for k in keys]; λ = 1.0
			for it in 1:6
				cur = residuals(modelOf(base, keys, x), use)
				J = hcat([(xh = copy(x); h = k in ("d1", "d2", "cmb", "hm") ? 2.0 : 0.005; xh[i] += h; (residuals(modelOf(base, keys, xh), use).r .- cur.r) ./ h) for (i, k) in enumerate(keys)]...)
				x = x .- (J' * J + e^2 * Diagonal(1 ./ sg .^ 2) + λ * I) \ (J' * cur.r .+ e^2 .* (x .- xp) ./ sg .^ 2)
			end
			(e, norm(residuals(modelOf(base, keys, x), use).r), norm((x .- xp) ./ sg))
		end
		p = plot(getindex.(pts, 2), getindex.(pts, 3); marker=:circle, xscale=:log10, yscale=:log10, xlabel="‖r‖", ylabel="‖Σ⁻¹(m − m_a priori)‖", title="courbe en L", legend=false, size=(600, 320))
		for q in pts; annotate!(p, q[2], q[3], text("  ε = $(q[1])", 8, :left)); end
		p
	end
else
	md""
end

# ╔═╡ afddc74d-deb5-45bb-aef0-3b38b5068f94
md"""
## 5 · Bac à sable : les formes d'onde complètes (SH et P-SV)
Les curseurs de la partie 2 (CMB comprise) définissent le modèle ; la simulation résout l'élastodynamique en vitesse-contrainte dans une tranche polaire (r, θ) de la planète (`fdRun` dans `MarsCore.jl`) : P-SV et SH, toute la planète d'un coup. Une tranche 2-D contient tous les rais d'un modèle 1-D : les temps sont ceux de la sphère (tirets : théorie des rais, même modèle) ; les amplitudes sont celles d'une source linéique, et le centre (r < 0,3 R) est absorbant.

distance $(@bind pgD Slider(5:0.5:175; default=37, show_value=true)) profondeur (km) $(@bind pgZ Slider(5:5:600; default=30, show_value=true))
 qualité $(@bind pgQ Select([(20.0, 60.0) => "rapide (Δr 20 km, T 60 s)", (12.0, 40.0) => "normale (Δr 12 km, T 40 s)", (8.0, 25.0) => "fine (Δr 8 km, T 25 s)"]))
 source P-SV $(@bind pgSrc Select([:mrr => "Mrr (P et SV)", :exp => "explosion (P seule)", :dc => "Mrr − Mθθ (nœud de P vers 45°)"]))
 section P-SV $(@bind pgComp Select([:Z => "Z (vr)", :R => "R (vθ)"]))
 AGC $(@bind pgAGC CheckBox(default=true)) $(@bind pgRun CheckBox(default=true)) calcul automatique

*La source est sur l'axe de la tranche, dont la symétrie n'autorise que Mrr et Mθθ : Mrr rayonne de la P dans toutes les directions (∝ cos² i, i l'angle de départ depuis la verticale) et de la SV (∝ sin 2i) ; l'explosion ne rayonne que de la P (la S n'apparaît que par conversion) ; Mrr − Mθθ a un nœud de P vers 45°, là où partent les P des distances moyennes. L'instantané « P (rouge) et S (bleu) » sépare le champ en V_P·div v (compression) et V_S·rot v (cisaillement).*
"""

# ╔═╡ e5174a98-c3d8-4e9e-9033-ee732f4d4e5b
begin
	fdOut = (pgRun && checkModel(myModel)) ? fdRun(myModel; dr=pgQ[1], T0=pgQ[2], tmax=1500, depth=pgZ, src=pgSrc) : nothing
	fdOut === nothing ? md"*(cochez « calcul automatique »)*" : md"Simulation : $(fdOut.nr) × $(fdOut.nth) mailles, $(fdOut.nt) pas de $(round(fdOut.dt; digits=2)) s."
end

# ╔═╡ 3c29e215-6c8b-4184-918f-40fd4268c6e1
if fdOut !== nothing
	let o = fdOut, m = myModel, tmax = o.nrec * o.dtRec - o.t0
		agc(rec) = begin
			G = similar(rec, Float64); w = max(3, round(Int, 50 / o.dtRec))
			for j in axes(rec, 2)
				tr = Float64.(rec[:, j]); mx = maximum(abs, tr) + 1e-30
				if !pgAGC; G[:, j] .= tr ./ mx; continue; end
				c2 = [0.0; cumsum(tr .^ 2)]
				for n in eachindex(tr); a0, a1 = max(1, n - w), min(length(tr), n + w); G[n, j] = tr[n] / (sqrt((c2[a1+1] - c2[a0]) / (a1 - a0 + 1)) + 0.03mx) * 0.4; end
			end
			clamp.(G, -1, 1)
		end
		dist = range(0, 180; length=o.nth); tt = ((1:o.nrec) .- 1) .* o.dtRec .- o.t0
		curves = [(ph, filter(!isnothing, phaseTable(m, ph, MARS_R - pgZ))) for ph in PHASES]
		function panel(rec, ttl)
			p = heatmap(dist, tt, agc(rec); c=:balance, clims=(-1, 1), yflip=true, colorbar=false, xlabel="distance (°)", ylabel="temps depuis l'origine (s)", title=ttl, ylims=(0, tmax))
			for (ph, tb) in curves
				isempty(tb) && continue; d = [(x = rad2deg(t[2]) % 360; x > 180 ? 360 - x : x) for t in tb]; tps = [t[3] for t in tb]
				plot!(p, d, tps; ls=:dash, lw=1.2, label=ph)
			end
			vline!(p, [pgD]; color=:black, ls=:dot, label=""); p
		end
		plot(pgComp == :R ? panel(o.recR, "R (P-SV)") : panel(o.recZ, "Z (P-SV)"), panel(o.recT, "T (SH)"); layout=(1, 2), size=(1100, 420), legend=:bottomright, legendfontsize=6)
	end
else
	md""
end

# ╔═╡ a83da6fb-a29e-427b-857c-4722cc8e8c13
if fdOut !== nothing
	let o = fdOut, j = round(Int, deg2rad(pgD) / o.dth) + 1, tt = ((1:o.nrec) .- 1) .* o.dtRec .- o.t0, arr = arrivals(myModel, deg2rad(pgD), pgZ)
		ps = [begin
			tr = Float64.(rec[:, j]); mx = maximum(abs, tr) + 1e-30; g = tr ./ mx
			if pgAGC   # same gain as the sections: the weak P shows next to S and the surface waves (amplitudes no longer comparable)
				w = max(3, round(Int, 50 / o.dtRec)); c2 = [0.0; cumsum(tr .^ 2)]
				g = [tr[n] / (sqrt((c2[min(end, n + w + 1)] - c2[max(1, n - w)]) / (min(length(tr), n + w) - max(1, n - w) + 1)) + 0.03mx) * 0.4 for n in eachindex(tr)]
			end
			p = plot(tt, clamp.(g, -1.1, 1.1); color=:black, lw=0.8, ylabel=lab, legend=false, xlims=(0, tt[end]))
			for a in arr; a[2] < tt[end] && (vline!(p, [a[2]]; alpha=0.5); annotate!(p, a[2], 1.05, text(a[1], 7, :bottom))); end; p
		end for (rec, lab) in ((o.recZ, "Z"), (o.recR, "R"), (o.recT, "T"))]
		plot(ps...; layout=(3, 1), size=(1000, 420), xlabel="temps depuis l'origine (s) — Δ = $(pgD)°, profondeur $(pgZ) km")
	end
else
	md""
end

# ╔═╡ ee106229-7e02-4a35-a1c4-54299e965633
quantile_(v, q) = (s = sort(v); s[clamp(round(Int, q * length(s)), 1, length(s))])

# ╔═╡ 1f15837f-337b-40f2-a41e-ceb5c4134bc9
md"""instantané $(@bind snapK Slider(1:12; default=6, show_value=true)) champ $(@bind snapF Select([:ps => "P-SV : P (rouge) et S (bleu)", :psv => "P-SV |v|", :sh => "SH vy"]))"""

# ╔═╡ f3a38ca0-54b0-4cf9-b584-5818bd4978dc
if fdOut !== nothing && !isempty(fdOut.snaps)
	let s = fdOut.snaps[min(snapK, end)], a = Float64.(snapF == :sh ? s.sh : snapF == :ps ? hypot.(s.div, s.curl) : s.psv), o = fdOut
		ns, ms = size(a); r = [MARS_R - ((i - 1) * 3 - o.air) * o.dr for i in 1:ns]; θ = [(j - 1) * 3 * o.dth for j in 1:ms]
		X = [-r[i] * cos(θ[j]) for i in 1:ns, j in 1:ms]; Y = [-r[i] * sin(θ[j]) for i in 1:ns, j in 1:ms]
		cl = quantile_(abs.(vec(a)), 0.995)
		kw = (markersize=1.6, markerstrokewidth=0, aspect_ratio=1, colorbar=false, legend=false, title="t = $(round(s.t; digits=0)) s", axis=false, grid=false, size=(700, 380))
		p = if snapF == :ps   # P in red, S in blue, white where nothing moves
			pp = clamp.(abs.(vec(s.div)) ./ cl, 0, 1); ss = clamp.(abs.(vec(s.curl)) ./ cl, 0, 1)
			scatter(vec(X), vec(Y); markercolor=[Plots.RGB(1 - b, 1 - max(a, b), 1 - a) for (a, b) in zip(pp, ss)], kw...)
		else
			scatter(vec(X), vec(Y); zcolor=clamp.(vec(a), -cl, cl), c=snapF == :psv ? :grays : :balance, kw...)
		end
		φ = range(0, π; length=200); plot!(p, -myModel.rc .* cos.(φ), -myModel.rc .* sin.(φ); color=:orange); plot!(p, -0.3MARS_R .* cos.(φ), -0.3MARS_R .* sin.(φ); color=:gray, ls=:dash)
		scatter!(p, [-MARS_R * cosd(pgD)], [-MARS_R * sind(pgD)]; marker=:utriangle, ms=6, color=:dodgerblue)
		p
	end
else
	md""
end

# ╔═╡ aeddad42-ff43-47e2-9ab6-72643aa7b5e2
md"""
**À faire, dans l'ordre que vous voulez.**
1. Pointer P, S et les autres phases (PP, SS, ScS…) sur les traces ; les entrer dans `picks`. Pourquoi S − P, et pas P seul ?
2. Avec les curseurs, rapprocher les temps prédits de vos pointés ; regarder les neutrinos et la masse / l'inertie.
3. **Noyaux** : P, S puis ScS à 37° et 58,5° ; où sont-ils sensibles ? Notez ∂T/∂(profondeur CMB) pour ScS. Un neutrino (cos z = −0,95, 4–6,3 GeV), la masse, l'inertie.
4. **Inversion** : ε = 0, 1, 10 ; comparez σ et Rₖₖ. Quels paramètres viennent de l'a priori ? Tracez la courbe en L et choisissez ε.
5. **Bac à sable** : descendez la CMB de 100 km ; de combien bouge ScS à 37° ? Comparez avec ∂T/∂(profondeur CMB). Ajoutez une couche fondue : que deviennent ScS en SH et SKS en P-SV ?
6. Écrivez la jacobienne de vos données (formules de la partie 3) ; rendez votre modèle (profondeurs, V_P, V_S, ρ, Z/A) avec ses barres d'erreur et sa résolution : on le comparera au modèle caché.

*Le code est à vous* : ajoutez des paramètres (gradient du manteau…), un lissage, des paramètres en logarithme, une recherche globale (tâche 0b) pour les minima multiples.
"""

# ╔═╡ 5d3b0734-2f68-4c76-9fad-25ecd4ccb1e3
md"""
### Les neutrinos : quelle gamme d'énergie ?
Les données couvrent 1–40 GeV, la gamme où, pour la Terre, la sensibilité des oscillations se concentre (environ 1–11 GeV, résonance MSW vers 3 GeV dans le noyau externe et 7 GeV dans le manteau ; Goos, Fuji et al. 2026, *Earth Planet. Sci. Lett.* 696, 120354, [doi:10.1016/j.epsl.2026.120354](https://doi.org/10.1016/j.epsl.2026.120354)). Sur Mars la densité d'électrons est plus faible : la résonance monte (E_rés ∝ 1/(ρ·Z/A), ~9 GeV dans le manteau, ~5 GeV dans le noyau). Au-delà du TeV, c'est l'absorption qui parle, et elle voit ρ, pas ρ·Z/A : essayez-le dans le labo en ligne (tâche 8, gamme « absorption »).
"""

# ╔═╡ 0fd85fdb-0ef9-4794-8851-3fb01c91223b
md"""
### Sources
Virieux (1986), *Geophysics* 51, 889–901 (différences finies vitesse-contrainte) · Tarantola (2005), *Inverse Problem Theory*, SIAM · Aki & Richards (2002), *Quantitative Seismology* · Stähler et al. (2021), *Science*, [doi:10.1126/science.abi7730](https://doi.org/10.1126/science.abi7730) · Khan et al. (2023), Samuel et al. (2023), *Nature* · Goos, Fuji et al. (2026), *Earth Planet. Sci. Lett.* 696, 120354 · Golombek et al. (2020), *Nature Communications* (position d'InSight). Nos choix : le modèle de départ, les σ a priori, la paramétrisation, le flux de neutrinos et le détecteur parfait.
"""

# ╔═╡ 00000000-0000-0000-0000-000000000001
PLUTO_PROJECT_TOML_CONTENTS = """
[deps]
DelimitedFiles = "8bb1440f-4735-579b-a4ab-409b98df4dab"
Downloads = "f43a241f-c20a-4ad4-852c-f6b1247861c6"
LinearAlgebra = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
Plots = "91a5bcdd-55d7-5caf-9e0b-520d859cae80"
PlutoUI = "7f904dfe-b85e-4ff6-b463-dae2292396a8"
Printf = "de0858da-6303-5e67-8744-51eddeeeb8d7"
ZipFile = "a5390f91-8eb1-5f08-bee0-b1d1ffed6cea"

[compat]
Plots = "~1.41.11"
PlutoUI = "~0.7.84"
ZipFile = "~0.10.1"
"""

# ╔═╡ 00000000-0000-0000-0000-000000000002
PLUTO_MANIFEST_TOML_CONTENTS = """
# This file is machine-generated - editing it directly is not advised

julia_version = "1.13.4"
manifest_format = "2.1"
project_hash = "121b3683a8dabf93aff7fb93eefbb316b5491f6b"

[[deps.AbstractPlutoDingetjes]]
git-tree-sha1 = "e71ee7b4aa06b045259a7d6101e1cb45ad140bce"
registries = "General"
uuid = "6e696c72-6542-2067-7265-42206c756150"
version = "1.4.1"

[[deps.AliasTables]]
deps = ["PtrArrays", "Random"]
git-tree-sha1 = "9876e1e164b144ca45e9e3198d0b689cadfed9ff"
registries = "General"
uuid = "66dad0bd-aa9a-41b7-9441-69ab47430ed8"
version = "1.1.3"

[[deps.ArgTools]]
uuid = "0dad84c5-d112-42e6-8d28-ef12dabb789f"
version = "1.1.2"

[[deps.Artifacts]]
uuid = "56f22d72-fd6d-98f1-02f0-08ddc0907c33"
version = "1.11.0"

[[deps.Base64]]
uuid = "2a0f44e3-6c83-55bd-87e4-b1978d98bd5f"
version = "1.11.0"

[[deps.Bzip2_jll]]
deps = ["Artifacts", "LazyJLLWrappers", "Libdl"]
git-tree-sha1 = "55ec717e96f2198bdc7b46a82cee80437526ae84"
registries = "General"
uuid = "6e34b625-4abd-537c-b88f-471c36dfa7a0"
version = "1.0.11"

[[deps.Cairo_jll]]
deps = ["Artifacts", "Bzip2_jll", "CompilerSupportLibraries_jll", "Fontconfig_jll", "FreeType2_jll", "Glib_jll", "JLLWrappers", "Libdl", "Pixman_jll", "Xorg_libXext_jll", "Xorg_libXrender_jll", "Zlib_jll", "libpng_jll"]
git-tree-sha1 = "0cfb779e24fdced77a05df1dbe99200821a9f563"
registries = "General"
uuid = "83423d85-b0ee-5818-9007-b63ccbeb887a"
version = "1.18.8+1"

[[deps.ColorSchemes]]
deps = ["ColorTypes", "ColorVectorSpace", "Colors", "FixedPointNumbers", "PrecompileTools", "Random"]
git-tree-sha1 = "060adaf7a5c2e14bca025edf0eea0206ffdebd87"
registries = "General"
uuid = "35d6a980-a343-548e-a6ea-1d62b119f2f4"
version = "3.32.0"

[[deps.ColorTypes]]
deps = ["FixedPointNumbers", "Random"]
git-tree-sha1 = "328c4f9901e3459ccab4065b0037448ff154ef5b"
registries = "General"
uuid = "3da002f7-5984-5a60-b8a6-cbb66c0b333f"
version = "0.12.6"
weakdeps = ["StyledStrings"]

    [deps.ColorTypes.extensions]
    StyledStringsExt = "StyledStrings"

[[deps.ColorVectorSpace]]
deps = ["ColorTypes", "FixedPointNumbers", "LinearAlgebra", "Requires", "Statistics", "TensorCore"]
git-tree-sha1 = "1b26bfe1e23b0fbf350ef5e37a8608caeeafd9de"
registries = "General"
uuid = "c3611d14-8923-5661-9e6a-0046d554d3a4"
version = "0.11.3"

    [deps.ColorVectorSpace.extensions]
    SpecialFunctionsExt = "SpecialFunctions"

    [deps.ColorVectorSpace.weakdeps]
    SpecialFunctions = "276daf66-3868-5448-9aa4-cd146d93841b"

[[deps.Colors]]
deps = ["ColorTypes", "FixedPointNumbers", "LinearAlgebra", "Reexport"]
git-tree-sha1 = "0903cd92ebbdfb16cc69f8722bdc77012fe159c7"
registries = "General"
uuid = "5ae59095-9a9b-59fe-a467-6f913c188581"
version = "0.13.5"

[[deps.CompilerSupportLibraries_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "e66e0078-7015-5450-92f7-15fbd957f2ae"
version = "1.5.5+2"

[[deps.Contour]]
git-tree-sha1 = "439e35b0b36e2e5881738abc8857bd92ad6ff9a8"
registries = "General"
uuid = "d38c429a-6771-53c6-b99e-75d170b6e991"
version = "0.6.3"

[[deps.DataAPI]]
git-tree-sha1 = "abe83f3a2f1b857aac70ef8b269080af17764bbe"
registries = "General"
uuid = "9a962f9c-6df0-11e9-0e5d-c546b8b5ee8a"
version = "1.16.0"

[[deps.DataStructures]]
deps = ["OrderedCollections"]
git-tree-sha1 = "50fc132ca085b05b7e09fe54447adc179c96df41"
registries = "General"
uuid = "864edb3b-99cc-5e75-8d2d-829cb0a9cfe8"
version = "0.19.7"

[[deps.Dates]]
deps = ["Printf"]
uuid = "ade2ca70-3891-5945-98fb-dc099432e06a"
version = "1.11.0"

[[deps.Dbus_jll]]
deps = ["Artifacts", "Expat_jll", "JLLWrappers", "Libdl"]
git-tree-sha1 = "473e9afc9cf30814eb67ffa5f2db7df82c3ad9fd"
registries = "General"
uuid = "ee1fde0b-3d02-5ea6-8484-8dfef6360eab"
version = "1.16.2+0"

[[deps.DelimitedFiles]]
deps = ["Mmap"]
git-tree-sha1 = "9e2f36d3c96a820c678f2f1f1782582fcf685bae"
registries = "General"
uuid = "8bb1440f-4735-579b-a4ab-409b98df4dab"
version = "1.9.1"

[[deps.DocStringExtensions]]
git-tree-sha1 = "38ef52f18cbdfa783ec6c25acc23fb1e8525ec16"
registries = "General"
uuid = "ffbed154-4ef7-542d-bbb7-c09d3a79fcae"
version = "0.10.2"

[[deps.Downloads]]
deps = ["ArgTools", "FileWatching", "LibCURL", "NetworkOptions"]
uuid = "f43a241f-c20a-4ad4-852c-f6b1247861c6"
version = "1.7.0"

[[deps.EpollShim_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "8a4be429317c42cfae6a7fc03c31bad1970c310d"
registries = "General"
uuid = "2702e6a9-849d-5ed8-8c21-79e8b8f9ee43"
version = "0.0.20230411+1"

[[deps.Expat_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "30fbbf8fb9d4e5d3264b4eb10c04f8a9ebaf9381"
registries = "General"
uuid = "2e619515-83b5-522b-bb60-26c02a35a201"
version = "2.11.0+0"

[[deps.FFMPEG]]
deps = ["FFMPEG_jll"]
git-tree-sha1 = "7bd13840b4148949e290748071bbe6826b3eabcd"
registries = "General"
uuid = "c87230d0-a227-11e9-1b43-d7ebe4e7570a"
version = "0.4.6"

[[deps.FFMPEG_jll]]
deps = ["Artifacts", "Bzip2_jll", "FreeType2_jll", "FriBidi_jll", "JLLWrappers", "LAME_jll", "Libdl", "Ogg_jll", "OpenSSL_jll", "Opus_jll", "PCRE2_jll", "Zlib_jll", "libaom_jll", "libass_jll", "libfdk_aac_jll", "libva_jll", "libvorbis_jll", "x264_jll", "x265_jll"]
git-tree-sha1 = "0e882760626767d5406472c645751551a8bb34fd"
registries = "General"
uuid = "b22a6f82-2f65-5046-a5b2-351ab43fb4e5"
version = "9.1.0+0"

[[deps.FileWatching]]
uuid = "7b1f6079-737a-58dc-b8bc-7a2ca5c1b5ee"
version = "1.11.0"

[[deps.FixedPointNumbers]]
deps = ["Random", "Statistics"]
git-tree-sha1 = "59af96b98217c6ef4ae0dfe065ac7c20831d1a84"
registries = "General"
uuid = "53c48c17-4a7d-5ca2-90c5-79b7896eea93"
version = "0.8.6"

[[deps.Fontconfig_jll]]
deps = ["Artifacts", "Bzip2_jll", "Expat_jll", "FreeType2_jll", "JLLWrappers", "Libdl", "Libuuid_jll", "Zlib_jll"]
git-tree-sha1 = "7648b159ed4f256ecb5e43b7de7904d6930e7819"
registries = "General"
uuid = "a3f928ae-7b40-5064-980b-68af3947d34b"
version = "2.19.0+0"

[[deps.Format]]
git-tree-sha1 = "9c68794ef81b08086aeb32eeaf33531668d5f5fc"
registries = "General"
uuid = "1fa38f19-a742-5d3f-a2b9-30dd87b9d5f8"
version = "1.3.7"

[[deps.FreeType2_jll]]
deps = ["Artifacts", "Bzip2_jll", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "d95a7a3a7e0f2fffc6291bd33035830aab01310b"
registries = "General"
uuid = "d7e528f0-a631-5988-bf34-fe36492bcfd7"
version = "2.15.0+0"

[[deps.FriBidi_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e894be022a2eba58463939f1bf1f7f7006f27f52"
registries = "General"
uuid = "559328eb-81f9-559d-9380-de523a88c83c"
version = "1.0.19+0"

[[deps.GLFW_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Libglvnd_jll", "Xorg_libXcursor_jll", "Xorg_libXi_jll", "Xorg_libXinerama_jll", "Xorg_libXrandr_jll", "libdecor_jll", "xkbcommon_jll"]
git-tree-sha1 = "64bbbb7d1499297751b536dd39c58b20750ab1db"
registries = "General"
uuid = "0656b61e-2033-5cc2-a64a-77c0f6c09b89"
version = "3.5.1+0"

[[deps.GR]]
deps = ["Artifacts", "Base64", "DelimitedFiles", "Downloads", "GR_jll", "JSON", "Libdl", "LinearAlgebra", "Preferences", "Printf", "Qt6Wayland_jll", "Random", "Serialization", "Sockets", "TOML", "Tar", "Test", "p7zip_jll"]
git-tree-sha1 = "ed70f489ae6732994dd246cc616943d8a0e6b5dd"
registries = "General"
uuid = "28b8d3ca-fb5f-59d9-8090-bfdbd6d07a71"
version = "0.73.31"

    [deps.GR.extensions]
    IJuliaExt = "IJulia"

    [deps.GR.weakdeps]
    IJulia = "7073ff75-c697-5162-941a-fcdaad2a7d2a"

[[deps.GR_jll]]
deps = ["Artifacts", "Bzip2_jll", "Cairo_jll", "FFMPEG_jll", "Fontconfig_jll", "FreeType2_jll", "GLFW_jll", "JLLWrappers", "JpegTurbo_jll", "Libdl", "Libtiff_jll", "Pixman_jll", "Qt6Base_jll", "Zlib_jll", "libpng_jll"]
git-tree-sha1 = "14dfb91c55245b2645f706e0bf70bfbfc19d38f4"
registries = "General"
uuid = "d2c73de3-f751-5644-a686-071e5b155ba9"
version = "0.73.31+0"

[[deps.GettextRuntime_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "Libdl", "Libiconv_jll"]
git-tree-sha1 = "45288942190db7c5f760f59c04495064eedf9340"
registries = "General"
uuid = "b0724c58-0f36-5564-988d-3bb0596ebc4a"
version = "0.22.4+0"

[[deps.Ghostscript_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "73190d819f1186be47cf524e91799468d2c24fa1"
registries = "General"
uuid = "61579ee1-b43e-5ca0-a5da-69d92c66a64b"
version = "10.8.0+0"

[[deps.Glib_jll]]
deps = ["Artifacts", "GettextRuntime_jll", "JLLWrappers", "Libdl", "Libffi_jll", "Libiconv_jll", "Libmount_jll", "PCRE2_jll", "Zlib_jll"]
git-tree-sha1 = "7c974f765a6f6d013e22769fc39492625b4dc10d"
registries = "General"
uuid = "7746bdde-850d-59dc-9ae8-88ece973131d"
version = "2.90.3+0"

[[deps.Graphite2_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "69ffb934a5c5b7e086a0b4fee3427db2556fba6e"
registries = "General"
uuid = "3b182d85-2403-5c21-9c21-1e1f0cc25472"
version = "1.3.16+0"

[[deps.HarfBuzz_jll]]
deps = ["Artifacts", "Cairo_jll", "Fontconfig_jll", "FreeType2_jll", "Glib_jll", "Graphite2_jll", "JLLWrappers", "Libdl", "Libffi_jll"]
git-tree-sha1 = "3373195b17beba7ccc1c82f00db9859e82f74c6b"
registries = "General"
uuid = "2e76f6c2-a576-52d4-95c1-20adfe4de566"
version = "100.15002.0+0"

[[deps.Hyperscript]]
deps = ["Test"]
git-tree-sha1 = "179267cfa5e712760cd43dcae385d7ea90cc25a4"
registries = "General"
uuid = "47d2ed2b-36de-50cf-bf87-49c2cf4b8b91"
version = "0.0.5"

[[deps.HypertextLiteral]]
deps = ["Tricks"]
git-tree-sha1 = "d1a86724f81bcd184a38fd284ce183ec067d71a0"
registries = "General"
uuid = "ac1192a8-f4b3-4bfe-ba22-af5b92cd3ab2"
version = "1.0.0"

[[deps.IOCapture]]
deps = ["Logging", "Random"]
git-tree-sha1 = "0ee181ec08df7d7c911901ea38baf16f755114dc"
registries = "General"
uuid = "b5f81e59-6552-4d32-b1f0-c071b021bf89"
version = "1.0.0"

[[deps.InteractiveUtils]]
deps = ["Markdown"]
uuid = "b77e0a4c-d291-57a0-90e8-8db25a27a240"
version = "1.11.0"

[[deps.IrrationalConstants]]
git-tree-sha1 = "d22e8bdb3f03c300a103ff23c0dd5a654c6701de"
registries = "General"
uuid = "92d709cd-6900-40b7-9082-c6be49f344b6"
version = "0.2.7"

[[deps.JLFzf]]
deps = ["REPL", "Random", "fzf_jll"]
git-tree-sha1 = "82f7acdc599b65e0f8ccd270ffa1467c21cb647b"
registries = "General"
uuid = "1019f520-868f-41f5-a6de-eb00f4b6a39c"
version = "0.1.11"

[[deps.JLLWrappers]]
deps = ["Artifacts", "Preferences"]
git-tree-sha1 = "7204148362dafe5fe6a273f855b8ccbe4df8173e"
registries = "General"
uuid = "692b3bcd-3c85-4b1f-b108-f13ce0eb3210"
version = "1.8.0"

[[deps.JSON]]
deps = ["Dates", "Logging", "Parsers", "PrecompileTools", "StructUtils", "UUIDs", "Unicode"]
git-tree-sha1 = "20bd8fbd8f6c9ec2e6d7e6f5ce31230016d7582c"
registries = "General"
uuid = "682c06a0-de6a-54ab-a142-c8b1cf79cde6"
version = "1.15.0"

    [deps.JSON.extensions]
    JSONArrowExt = ["ArrowTypes"]
    JSONSerializationExt = ["Serialization"]

    [deps.JSON.weakdeps]
    ArrowTypes = "31f734f8-188a-4ce0-8406-c8a06bd891cd"
    Serialization = "9e88b42a-f829-5b0c-bbe9-9e923198166b"

[[deps.JpegTurbo_jll]]
deps = ["Artifacts", "LazyJLLWrappers", "Libdl"]
git-tree-sha1 = "0853ba3eb77ef3747a5d38f9e910ef8e6011bd88"
registries = "General"
uuid = "aacddb02-875f-59d6-b918-886e6ef4fbf8"
version = "3.2.2"

[[deps.JuliaSyntaxHighlighting]]
deps = ["StyledStrings"]
uuid = "ac6e5ff7-fb65-4e79-a425-ec3bc9c03011"
version = "1.12.0"

[[deps.LAME_jll]]
deps = ["Artifacts", "LazyJLLWrappers", "Libdl", "mpg123_jll"]
git-tree-sha1 = "a3ed447e7065d2860d1db8f8f2c16458e71b7c8a"
registries = "General"
uuid = "c1c5ebd0-6772-5130-a774-d5fcae4a789d"
version = "4.1.0"

[[deps.LERC_jll]]
deps = ["Artifacts", "LazyJLLWrappers", "Libdl"]
git-tree-sha1 = "ecb9fa57cbe5b2be60d908c00825e1c725ecfe35"
registries = "General"
uuid = "88015f11-f218-50d7-93a8-a6af411a945d"
version = "4.3.1"

[[deps.LLVMOpenMP_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e5b100780d4d30d63b4618d7930d48af409c1772"
registries = "General"
uuid = "1d63c593-3942-5779-bab2-d838dc0a180e"
version = "23.1.1+0"

[[deps.LaTeXStrings]]
git-tree-sha1 = "f88f3ccef05a6a72a0cf0ed417c8fd68530f4ab2"
registries = "General"
uuid = "b964fa9f-0449-5b57-a5c2-d3ea65f4040f"
version = "1.4.1"

[[deps.Latexify]]
deps = ["Format", "Ghostscript_jll", "InteractiveUtils", "LaTeXStrings", "MacroTools", "Markdown", "OrderedCollections", "Requires"]
git-tree-sha1 = "c4a2d15187970812e9fa58e7128a6a1f2d86b26c"
registries = "General"
uuid = "23fbe1c1-3f47-55db-b15f-69d7ec21a316"
version = "0.16.18"

    [deps.Latexify.extensions]
    DataFramesExt = "DataFrames"
    SparseArraysExt = "SparseArrays"
    SymEngineExt = "SymEngine"
    TectonicExt = "tectonic_jll"

    [deps.Latexify.weakdeps]
    DataFrames = "a93c6f00-e57d-5684-b7b6-d8193f3e46c0"
    SparseArrays = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"
    SymEngine = "123dc426-2d89-5057-bbad-38513e3affd8"
    tectonic_jll = "d7dd28d6-a5e6-559c-9131-7eb760cdacc5"

[[deps.LazyJLLWrappers]]
deps = ["Artifacts", "Libdl", "Pkg", "Preferences", "TOML"]
git-tree-sha1 = "1494ac2ac753a4a06751f9b311db4fc8083f82f5"
registries = "General"
uuid = "21706172-204c-4d4f-5420-656854206f44"
version = "1.2.8"

[[deps.LibCURL]]
deps = ["LibCURL_jll", "MozillaCACerts_jll"]
uuid = "b27032c2-a3e7-50c8-80cd-2d36dbcbfd21"
version = "1.0.0"

[[deps.LibCURL_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "LibSSH2_jll", "Libdl", "OpenSSL_jll", "Zlib_jll", "Zstd_jll", "nghttp2_jll"]
uuid = "deac9b47-8bc7-5906-a0fe-35ac56dc84c0"
version = "8.22.0+0"

[[deps.LibGit2]]
deps = ["LibGit2_jll", "NetworkOptions", "Printf", "SHA"]
uuid = "76f85450-5226-5b5a-8eaa-529ad045b433"
version = "1.11.0"

[[deps.LibGit2_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "LibSSH2_jll", "Libdl", "OpenSSL_jll", "PCRE2_jll", "Zlib_jll"]
uuid = "e37daf67-58a4-590a-8e99-b0245dd2ffc5"
version = "1.9.7+0"

[[deps.LibSSH2_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl", "OpenSSL_jll", "Zlib_jll"]
uuid = "29816b5a-b9ab-546f-933c-edad1886dfa8"
version = "1.11.104+0"

[[deps.Libdl]]
uuid = "8f399da3-3557-5675-b5ff-fb832c97cbdb"
version = "1.11.0"

[[deps.Libffi_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "c8da7e6a91781c41a863611c7e966098d783c57a"
registries = "General"
uuid = "e9f186c6-92d2-5b65-8a66-fee21dc1b490"
version = "3.4.7+0"

[[deps.Libglvnd_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll", "Xorg_libXext_jll"]
git-tree-sha1 = "7d92ef565f56395eaacab00a76578d234521abc4"
registries = "General"
uuid = "7e76a0d4-f3c7-5321-8279-8d96eeed0f29"
version = "1.7.2+0"

[[deps.Libiconv_jll]]
deps = ["Artifacts", "LazyJLLWrappers", "Libdl"]
git-tree-sha1 = "a31ee5d986bf94461853b5b06edffa2b3c1ac9a3"
registries = "General"
uuid = "94ce4f54-9a6c-5748-9c1c-f9c7231a4531"
version = "1.18.2"

[[deps.Libmount_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b8a91037379e1fd661e9b5ff3d7a770424b1f9f2"
registries = "General"
uuid = "4b2f31a3-9ecc-558c-b454-b3730dcb73e9"
version = "2.42.4+0"

[[deps.Libtiff_jll]]
deps = ["Artifacts", "JLLWrappers", "JpegTurbo_jll", "LERC_jll", "Libdl", "XZ_jll", "Zlib_jll", "Zstd_jll"]
git-tree-sha1 = "aebd334d06cee9f24cea70bd19a39749daf73881"
registries = "General"
uuid = "89763e89-9b03-5906-acba-b20f662cd828"
version = "4.7.3+0"

[[deps.Libuuid_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "9e887184f306b28dbfcff88cefbb0ec80f1aa9e0"
registries = "General"
uuid = "38a345b3-de98-5d2b-a5d3-14cd9215e700"
version = "2.42.4+0"

[[deps.LinearAlgebra]]
deps = ["Libdl", "OpenBLAS_jll", "libblastrampoline_jll"]
uuid = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
version = "1.13.0"

[[deps.LogExpFunctions]]
deps = ["DocStringExtensions", "IrrationalConstants", "LinearAlgebra"]
git-tree-sha1 = "52847246e86dd3dd88c39716748c57fd2bc43dce"
registries = "General"
uuid = "2ab3a3ac-af41-5b50-aa03-7779005ae688"
version = "1.0.6"

    [deps.LogExpFunctions.extensions]
    LogExpFunctionsChainRulesCoreExt = "ChainRulesCore"
    LogExpFunctionsChangesOfVariablesExt = "ChangesOfVariables"
    LogExpFunctionsInverseFunctionsExt = "InverseFunctions"

    [deps.LogExpFunctions.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    ChangesOfVariables = "9e997f8a-9a97-42d5-a9f1-ce6bfc15e2c0"
    InverseFunctions = "3587e190-3f89-42d0-90ee-14403ec27112"

[[deps.Logging]]
uuid = "56ddb016-857b-54e1-b83d-db4d58db5568"
version = "1.11.0"

[[deps.MIMEs]]
git-tree-sha1 = "c64d943587f7187e751162b3b84445bbbd79f691"
registries = "General"
uuid = "6c6e2e6c-3030-632d-7369-2d6c69616d65"
version = "1.1.0"

[[deps.MacroTools]]
git-tree-sha1 = "8411b920f59d8c0e5bab56748e0619275dc13bbb"
registries = "General"
uuid = "1914dd2f-81c6-5fcd-8719-6d5c9610ff09"
version = "0.5.17"

[[deps.Markdown]]
deps = ["Base64", "JuliaSyntaxHighlighting", "StyledStrings"]
uuid = "d6f4376e-aef5-505a-96c1-9c027394607a"
version = "1.11.0"

[[deps.Measures]]
git-tree-sha1 = "b513cedd20d9c914783d8ad83d08120702bf2c77"
registries = "General"
uuid = "442fdcdd-2543-5da2-b0f3-8c86c306513e"
version = "0.3.3"

[[deps.Missings]]
deps = ["DataAPI"]
git-tree-sha1 = "d9d20d6eb2a3290ba5c70a1c013b45305cc39c9e"
registries = "General"
uuid = "e1d29d7a-bbdc-5cf2-9ac0-f12de2c33e28"
version = "1.2.1"

[[deps.Mmap]]
uuid = "a63ad114-7e13-5084-954f-fe012c677804"
version = "1.11.0"

[[deps.MozillaCACerts_jll]]
uuid = "14a3606d-f60d-562e-9121-12d972cd8159"
version = "2026.11.5"

[[deps.NaNMath]]
deps = ["OpenLibm_jll"]
git-tree-sha1 = "d11a866698b49e2f1e7dd718621d0fb82e338b42"
registries = "General"
uuid = "77ba4419-2d1f-58cd-9bb1-8ffee604a2e3"
version = "1.2.0"

    [deps.NaNMath.extensions]
    ChainRulesCoreExt = "ChainRulesCore"

    [deps.NaNMath.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"

[[deps.NetworkOptions]]
uuid = "ca575930-c2e3-43a9-ace4-1e988b2c1908"
version = "1.3.0"

[[deps.Ogg_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b6aa4566bb7ae78498a5e68943863fa8b5231b59"
registries = "General"
uuid = "e7412a2a-1a6e-54c0-be00-318e2571c051"
version = "1.3.6+0"

[[deps.OpenBLAS_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "4536629a-c528-5b80-bd46-f80d51c5b363"
version = "0.3.30+1"

[[deps.OpenLibm_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "05823500-19ac-5b8b-9628-191a04bc5112"
version = "0.8.7+0"

[[deps.OpenSSL_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "458c3c95-2e84-50aa-8efc-19380b2a3a95"
version = "3.5.8+0"

[[deps.Opus_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e2bb57a313a74b8104064b7efd01406c0a50d2ff"
registries = "General"
uuid = "91d4177d-7536-5919-b921-800302f37372"
version = "1.6.1+0"

[[deps.OrderedCollections]]
git-tree-sha1 = "b079a6affebde167dad8ffe0d670b53917fbcb68"
registries = "General"
uuid = "bac558e1-5e72-5ebc-8fee-abe8a469f55d"
version = "2.0.3"

[[deps.PCRE2_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "efcefdf7-47ab-520b-bdef-62a2eaa19f15"
version = "10.47.0+0"

[[deps.Pango_jll]]
deps = ["Artifacts", "Cairo_jll", "Fontconfig_jll", "FreeType2_jll", "FriBidi_jll", "Glib_jll", "HarfBuzz_jll", "JLLWrappers", "Libdl"]
git-tree-sha1 = "6c490af1fdadf975983184d5d6d6daea61acd830"
registries = "General"
uuid = "36c8627f-9965-5494-a995-c6b170f724f3"
version = "1.58.3+0"

[[deps.Parsers]]
deps = ["Dates", "PrecompileTools"]
git-tree-sha1 = "e5ae52d1f4f19a9591d615cb0f1ef8d415b40933"
registries = "General"
uuid = "69de0a69-1ddd-5017-9359-2bf0b02dc9f0"
version = "3.0.6"

[[deps.Pixman_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "LLVMOpenMP_jll", "Libdl"]
git-tree-sha1 = "e4a6721aa89e62e5d4217c0b21bd714263779dda"
registries = "General"
uuid = "30392449-352a-5448-841d-b1acce4e97dc"
version = "0.46.4+0"

[[deps.Pkg]]
deps = ["Artifacts", "Dates", "Downloads", "FileWatching", "LibGit2", "Libdl", "Logging", "Markdown", "Printf", "Random", "SHA", "TOML", "Tar", "UUIDs", "Zstd_jll", "p7zip_jll"]
uuid = "44cfe95a-1eb2-52ea-b672-e2afdf69b78f"
version = "1.13.0"
weakdeps = ["REPL"]

    [deps.Pkg.extensions]
    REPLExt = "REPL"

[[deps.PlotThemes]]
deps = ["PlotUtils", "Statistics"]
git-tree-sha1 = "41031ef3a1be6f5bbbf3e8073f210556daeae5ca"
registries = "General"
uuid = "ccf2f8ad-2431-5c83-bf29-c5338b663b6a"
version = "3.3.0"

[[deps.PlotUtils]]
deps = ["ColorSchemes", "Colors", "Dates", "PrecompileTools", "Printf", "Reexport", "Statistics"]
git-tree-sha1 = "1a8f2144fec20e819fdb0c33911c1fc4832c14da"
registries = "General"
uuid = "995b91a9-d308-5afd-9ec6-746e21dbc043"
version = "1.5.2"

[[deps.Plots]]
deps = ["Base64", "Contour", "Dates", "Downloads", "FFMPEG", "GR", "JLFzf", "JSON", "LaTeXStrings", "Latexify", "LinearAlgebra", "Measures", "NaNMath", "Pkg", "PlotThemes", "PlotUtils", "PrecompileTools", "Printf", "REPL", "Random", "RecipesBase", "RecipesPipeline", "Reexport", "RelocatableFolders", "Requires", "Scratch", "Showoff", "SparseArrays", "Statistics", "StatsBase", "TOML", "UUIDs", "UnicodeFun", "Unzip"]
git-tree-sha1 = "3182a9ea8ef8d9f8849f1d0bd2f77af43db746e1"
registries = "General"
uuid = "91a5bcdd-55d7-5caf-9e0b-520d859cae80"
version = "1.41.11"

    [deps.Plots.extensions]
    FileIOExt = "FileIO"
    GeometryBasicsExt = "GeometryBasics"
    IJuliaExt = "IJulia"
    ImageInTerminalExt = "ImageInTerminal"
    UnitfulExt = "Unitful"

    [deps.Plots.weakdeps]
    FileIO = "5789e2e9-d7fb-5bc7-8068-2c6fae9b9549"
    GeometryBasics = "5c1252a2-5f33-56bf-86c9-59e7332b4326"
    IJulia = "7073ff75-c697-5162-941a-fcdaad2a7d2a"
    ImageInTerminal = "d8c32880-2388-543b-8c61-d9f865259254"
    Unitful = "1986cc42-f94f-5a68-af5c-568840ba703d"

[[deps.PlutoUI]]
deps = ["AbstractPlutoDingetjes", "Base64", "ColorTypes", "Dates", "Downloads", "FixedPointNumbers", "Hyperscript", "HypertextLiteral", "IOCapture", "InteractiveUtils", "Logging", "MIMEs", "Markdown", "Random", "Reexport", "URIs", "UUIDs"]
git-tree-sha1 = "9869376035f47756b8b8e711fd0d06a06d51da6f"
registries = "General"
uuid = "7f904dfe-b85e-4ff6-b463-dae2292396a8"
version = "0.7.84"

[[deps.PrecompileTools]]
deps = ["Preferences"]
git-tree-sha1 = "1e697ad6f68af89cd3651bbe9b4a7b5d800adf5a"
registries = "General"
uuid = "aea7be01-6a6a-4083-8856-8a6e6704d82a"
version = "1.4.0"

[[deps.Preferences]]
deps = ["TOML"]
git-tree-sha1 = "aef1987d90dcc2e2cbd919ad10b2d25bcce4f418"
registries = "General"
uuid = "21216c6a-2e73-6563-6e65-726566657250"
version = "1.6.1"

[[deps.Printf]]
deps = ["Unicode"]
uuid = "de0858da-6303-5e67-8744-51eddeeeb8d7"
version = "1.11.0"

[[deps.PtrArrays]]
git-tree-sha1 = "4fbbafbc6251b883f4d2705356f3641f3652a7fe"
registries = "General"
uuid = "43287f4e-b6f4-7ad1-bb20-aadabca52c3d"
version = "1.4.0"

[[deps.Qt6Base_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Fontconfig_jll", "Glib_jll", "JLLWrappers", "Libdl", "Libglvnd_jll", "OpenSSL_jll", "Vulkan_Loader_jll", "Xorg_libSM_jll", "Xorg_libXext_jll", "Xorg_libXrender_jll", "Xorg_libxcb_jll", "Xorg_xcb_util_cursor_jll", "Xorg_xcb_util_image_jll", "Xorg_xcb_util_keysyms_jll", "Xorg_xcb_util_renderutil_jll", "Xorg_xcb_util_wm_jll", "Zlib_jll", "libinput_jll", "xkbcommon_jll"]
git-tree-sha1 = "144895f6166994730ee7ff8113b981fc360638f1"
registries = "General"
uuid = "c0090381-4147-56d7-9ebc-da0b1113ec56"
version = "6.10.2+2"

[[deps.Qt6Declarative_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Qt6Base_jll", "Qt6ShaderTools_jll", "Qt6Svg_jll"]
git-tree-sha1 = "159d253ab126d5b29230cf53521899bea4ef4648"
registries = "General"
uuid = "629bc702-f1f5-5709-abd5-49b8460ea067"
version = "6.10.2+2"

[[deps.Qt6ShaderTools_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Qt6Base_jll"]
git-tree-sha1 = "4d85eedf69d875982c46643f6b4f66919d7e157b"
registries = "General"
uuid = "ce943373-25bb-56aa-8eca-768745ed7b5a"
version = "6.10.2+1"

[[deps.Qt6Svg_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Qt6Base_jll"]
git-tree-sha1 = "81587ff5ff25a4e1115ce191e36285ede0334c9d"
registries = "General"
uuid = "6de9746b-f93d-5813-b365-ba18ad4a9cf3"
version = "6.10.2+0"

[[deps.Qt6Wayland_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Qt6Base_jll", "Qt6Declarative_jll"]
git-tree-sha1 = "672c938b4b4e3e0169a07a5f227029d4905456f2"
registries = "General"
uuid = "e99dba38-086e-5de3-a5b1-6e4c66e897c3"
version = "6.10.2+1"

[[deps.REPL]]
deps = ["Base64", "Dates", "FileWatching", "InteractiveUtils", "JuliaSyntaxHighlighting", "Markdown", "Sockets", "StyledStrings", "Unicode"]
uuid = "3fa0cd96-eef1-5676-8a61-b3b8758bbffb"
version = "1.11.0"

[[deps.Random]]
deps = ["SHA"]
uuid = "9a3f8284-a2c9-5f02-9a11-845980a1fd5c"
version = "1.11.0"

[[deps.RecipesBase]]
deps = ["PrecompileTools"]
git-tree-sha1 = "0c0dcffc464cda2ff33fc8ffc1dd1bdd53cd98be"
registries = "General"
uuid = "3cdcf5f2-1ef4-517c-9805-6587b60abb01"
version = "1.4.0"

[[deps.RecipesPipeline]]
deps = ["Dates", "NaNMath", "PlotUtils", "PrecompileTools", "RecipesBase"]
git-tree-sha1 = "45cf9fd0ca5839d06ef333c8201714e888486342"
registries = "General"
uuid = "01d81517-befc-4cb6-b9ec-a95719d0359c"
version = "0.6.12"

[[deps.Reexport]]
git-tree-sha1 = "45e428421666073eab6f2da5c9d310d99bb12f9b"
registries = "General"
uuid = "189a3867-3050-52da-a836-e630ba90ab69"
version = "1.2.2"

[[deps.RelocatableFolders]]
deps = ["SHA", "Scratch"]
git-tree-sha1 = "ffdaf70d81cf6ff22c2b6e733c900c3321cab864"
registries = "General"
uuid = "05181044-ff0b-4ac5-8273-598c1e38db00"
version = "1.0.1"

[[deps.Requires]]
deps = ["UUIDs"]
git-tree-sha1 = "62389eeff14780bfe55195b7204c0d8738436d64"
registries = "General"
uuid = "ae029012-a4dd-5104-9daa-d747884805df"
version = "1.3.1"

[[deps.SHA]]
uuid = "ea8e919c-243c-51af-8825-aaa63cd721ce"
version = "1.0.0"

[[deps.Scratch]]
deps = ["Dates"]
git-tree-sha1 = "9b81b8393e50b7d4e6d0a9f14e192294d3b7c109"
registries = "General"
uuid = "6c6a2e73-6563-6170-7368-637461726353"
version = "1.3.0"

[[deps.Serialization]]
uuid = "9e88b42a-f829-5b0c-bbe9-9e923198166b"
version = "1.11.0"

[[deps.Showoff]]
deps = ["Dates"]
git-tree-sha1 = "8238217340ad0aaabe11afe39c1098b5bc9f4c8e"
registries = "General"
uuid = "992d4aef-0814-514b-bc4d-f2e9a6c4116f"
version = "1.1.1"

[[deps.Sockets]]
uuid = "6462fe0b-24de-5631-8697-dd941f90decc"
version = "1.11.0"

[[deps.SortingAlgorithms]]
deps = ["DataStructures"]
git-tree-sha1 = "13cd91cc9be159e3f4d95b857fa2aa383b53772a"
registries = "General"
uuid = "a2af1166-a08f-5f64-846c-94a0d3cef48c"
version = "1.2.3"

[[deps.SparseArrays]]
deps = ["Libdl", "LinearAlgebra", "Random", "Serialization", "SuiteSparse_jll"]
uuid = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"
version = "1.13.0"

[[deps.Statistics]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "e2b53ce13a53367e96601081e33d34746b571bad"
registries = "General"
uuid = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"
version = "1.11.5"
weakdeps = ["SparseArrays"]

    [deps.Statistics.extensions]
    SparseArraysExt = ["SparseArrays"]

[[deps.StatsAPI]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "178ed29fd5b2a2cfc3bd31c13375ae925623ff36"
registries = "General"
uuid = "82ae8749-77ed-4fe6-ae5f-f523153014b0"
version = "1.8.0"

[[deps.StatsBase]]
deps = ["AliasTables", "DataAPI", "DataStructures", "IrrationalConstants", "LinearAlgebra", "LogExpFunctions", "Missings", "Printf", "Random", "SortingAlgorithms", "SparseArrays", "Statistics", "StatsAPI"]
git-tree-sha1 = "85faad09701372d7cbd37f3d1acdc06986d495dc"
registries = "General"
uuid = "2913bbd2-ae8a-5f71-8c99-4fb6c76f3a91"
version = "0.34.14"

[[deps.StructUtils]]
deps = ["Dates", "UUIDs"]
git-tree-sha1 = "e55e357772dd3b17e104c5a121e525c6f2173586"
registries = "General"
uuid = "ec057cc2-7a8d-4b58-b3b3-92acb9f63b42"
version = "2.13.1"

    [deps.StructUtils.extensions]
    StructUtilsDBInterfaceExt = ["DBInterface", "Tables"]
    StructUtilsDataFramesExt = ["DataFrames"]
    StructUtilsLazilyInitializedFieldsExt = ["LazilyInitializedFields"]
    StructUtilsMeasurementsExt = ["Measurements"]
    StructUtilsStaticArraysCoreExt = ["StaticArraysCore"]
    StructUtilsTablesExt = ["Tables"]

    [deps.StructUtils.weakdeps]
    DBInterface = "a10d1c49-ce27-4219-8d33-6db1a4562965"
    DataFrames = "a93c6f00-e57d-5684-b7b6-d8193f3e46c0"
    LazilyInitializedFields = "0e77f7df-68c5-4e49-93ce-4cd80f5598bf"
    Measurements = "eff96d63-e80a-5855-80a2-b1b0885c5ab7"
    StaticArraysCore = "1e83bf80-4336-4d27-bf5d-d5a4f845583c"
    Tables = "bd369af6-aec1-5ad0-b16a-f7cc5008161c"

[[deps.StyledStrings]]
uuid = "f489334b-da3d-4c2e-b8f0-e476e12c162b"
version = "1.11.0"

[[deps.SuiteSparse_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl", "libblastrampoline_jll"]
uuid = "bea87d4a-7f5b-5778-9afe-8cc45184846c"
version = "7.10.1+0"

[[deps.TOML]]
deps = ["Dates"]
uuid = "fa267f1f-6049-4f14-aa54-33bafae1ed76"
version = "1.0.3"

[[deps.Tar]]
deps = ["ArgTools", "SHA"]
uuid = "a4e569a6-e804-4fa4-b0f3-eef7a1d5b13e"
version = "1.10.0"

[[deps.TensorCore]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "1feb45f88d133a655e001435632f019a9a1bcdb6"
registries = "General"
uuid = "62fd8b95-f654-4bbd-a8a5-9c27f68ccd50"
version = "0.1.1"

[[deps.Test]]
deps = ["InteractiveUtils", "Logging", "Random", "Serialization"]
uuid = "8dfed614-e22c-5e08-85e1-65c5234f0b40"
version = "1.11.0"

[[deps.Tricks]]
git-tree-sha1 = "311349fd1c93a31f783f977a71e8b062a57d4101"
registries = "General"
uuid = "410a4b4d-49e4-4fbc-ab6d-cb71b17b3775"
version = "0.1.13"

[[deps.URIs]]
deps = ["Serialization"]
git-tree-sha1 = "0a90f22045ab5e6a76b04698c74588ccd96de0a8"
registries = "General"
uuid = "5c2747f8-b7ea-4ff2-ba2e-563bfd36b1d4"
version = "1.8.1"

[[deps.UUIDs]]
deps = ["Random", "SHA"]
uuid = "cf7118a7-6976-5b1a-9a39-7adc72f591a4"
version = "1.11.0"

[[deps.Unicode]]
uuid = "4ec0a83e-493e-50e2-b9ac-8f72acf5a8f5"
version = "1.11.0"

[[deps.UnicodeFun]]
deps = ["REPL"]
git-tree-sha1 = "53915e50200959667e78a92a418594b428dffddf"
registries = "General"
uuid = "1cfade01-22cf-5700-b092-accc4b62d6e1"
version = "0.4.1"

[[deps.Unzip]]
git-tree-sha1 = "ca0969166a028236229f63514992fc073799bb78"
registries = "General"
uuid = "41fe7b60-77ed-43a1-b4f0-825fd5a5650d"
version = "0.2.0"

[[deps.Vulkan_Loader_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Wayland_jll", "Xorg_libX11_jll", "Xorg_libXrandr_jll", "xkbcommon_jll"]
git-tree-sha1 = "2f0486047a07670caad3a81a075d2e518acc5c59"
registries = "General"
uuid = "a44049a8-05dd-5a78-86c9-5fde0876e88c"
version = "1.3.243+0"

[[deps.Wayland_jll]]
deps = ["Artifacts", "EpollShim_jll", "Expat_jll", "JLLWrappers", "Libdl", "Libffi_jll"]
git-tree-sha1 = "96478df35bbc2f3e1e791bc7a3d0eeee559e60e9"
registries = "General"
uuid = "a2964d1f-97da-50d4-b82a-358c7fce9d89"
version = "1.24.0+0"

[[deps.XZ_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "fa1ee5ad9fa54c034e5b076efb2040a271bfd891"
registries = "General"
uuid = "ffd25f8a-64ca-5728-b0f7-c24cf3aae800"
version = "5.8.5+0"

[[deps.Xorg_libICE_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "a3ea76ee3f4facd7a64684f9af25310825ee3668"
registries = "General"
uuid = "f67eecfb-183a-506d-b269-f58e52b52d7c"
version = "1.1.2+0"

[[deps.Xorg_libSM_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libICE_jll"]
git-tree-sha1 = "9c7ad99c629a44f81e7799eb05ec2746abb5d588"
registries = "General"
uuid = "c834827a-8449-5923-a945-d239c165b7dd"
version = "1.2.6+0"

[[deps.Xorg_libX11_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libxcb_jll", "Xorg_xtrans_jll"]
git-tree-sha1 = "e975c358830aa5e4b102417c6a966d2a0bdc1940"
registries = "General"
uuid = "4f6342f7-b3d2-589e-9d20-edeb45f2b2bc"
version = "1.8.14+1"

[[deps.Xorg_libXau_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "aa1261ebbac3ccc8d16558ae6799524c450ed16b"
registries = "General"
uuid = "0c0b7dd1-d40b-584c-a123-a41640f87eec"
version = "1.0.13+0"

[[deps.Xorg_libXcursor_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXfixes_jll", "Xorg_libXrender_jll"]
git-tree-sha1 = "e1d55c0032160011d64a1fa689ab11b64af9655e"
registries = "General"
uuid = "935fb764-8cf2-53bf-bb30-45bb1f8bf724"
version = "1.2.4+1"

[[deps.Xorg_libXdmcp_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "52858d64353db33a56e13c341d7bf44cd0d7b309"
registries = "General"
uuid = "a3789734-cfe1-5b06-b2d0-1dd0d9d62d05"
version = "1.1.6+0"

[[deps.Xorg_libXext_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll"]
git-tree-sha1 = "1a4a26870bf1e5d26cd585e38038d399d7e65706"
registries = "General"
uuid = "1082639a-0dae-5f34-9b06-72781eeb8cb3"
version = "1.3.8+0"

[[deps.Xorg_libXfixes_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll"]
git-tree-sha1 = "75e00946e43621e09d431d9b95818ee751e6b2ef"
registries = "General"
uuid = "d091e8ba-531a-589c-9de9-94069b037ed8"
version = "6.0.2+0"

[[deps.Xorg_libXi_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXext_jll", "Xorg_libXfixes_jll"]
git-tree-sha1 = "704274ca960c42049fd9bda089fc4be32af5cdca"
registries = "General"
uuid = "a51aa0fd-4e3c-5386-b890-e753decda492"
version = "1.8.5+0"

[[deps.Xorg_libXinerama_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXext_jll"]
git-tree-sha1 = "0ba01bc7396896a4ace8aab67db31403c71628f4"
registries = "General"
uuid = "d1454406-59df-5ea1-beac-c340f2130bc3"
version = "1.1.7+0"

[[deps.Xorg_libXrandr_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXext_jll", "Xorg_libXrender_jll"]
git-tree-sha1 = "6c174ef70c96c76f4c3f4d3cfbe09d018bcd1b53"
registries = "General"
uuid = "ec84b674-ba8e-5d96-8ba1-2a689ba10484"
version = "1.5.6+0"

[[deps.Xorg_libXrender_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll"]
git-tree-sha1 = "a54cf54677c9f6eac0d97e9d757c233b56bc21b9"
registries = "General"
uuid = "ea2f1a96-1ddc-540d-b46f-429655e07cfa"
version = "0.9.13+0"

[[deps.Xorg_libpciaccess_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "7d187cdd221c689cdac5021493600f0d4646a2bf"
registries = "General"
uuid = "a65dc6b1-eb27-53a1-bb3e-dea574b5389e"
version = "0.19.1+0"

[[deps.Xorg_libxcb_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXau_jll", "Xorg_libXdmcp_jll"]
git-tree-sha1 = "bfcaf7ec088eaba362093393fe11aa141fa15422"
registries = "General"
uuid = "c7cfdc94-dc32-55de-ac96-5a1b8d977c5b"
version = "1.17.1+0"

[[deps.Xorg_libxkbfile_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll"]
git-tree-sha1 = "ed756a03e95fff88d8f738ebc2849431bdd4fd1a"
registries = "General"
uuid = "cc61e674-0454-545c-8b26-ed2c68acab7a"
version = "1.2.0+0"

[[deps.Xorg_xcb_util_cursor_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_image_jll", "Xorg_xcb_util_jll", "Xorg_xcb_util_renderutil_jll"]
git-tree-sha1 = "9750dc53819eba4e9a20be42349a6d3b86c7cdf8"
registries = "General"
uuid = "e920d4aa-a673-5f3a-b3d7-f755a4d47c43"
version = "0.1.6+0"

[[deps.Xorg_xcb_util_image_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_jll"]
git-tree-sha1 = "f4fc02e384b74418679983a97385644b67e1263b"
registries = "General"
uuid = "12413925-8142-5f55-bb0e-6d7ca50bb09b"
version = "0.4.1+0"

[[deps.Xorg_xcb_util_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libxcb_jll"]
git-tree-sha1 = "68da27247e7d8d8dafd1fcf0c3654ad6506f5f97"
registries = "General"
uuid = "2def613f-5ad1-5310-b15b-b15d46f528f5"
version = "0.4.1+0"

[[deps.Xorg_xcb_util_keysyms_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_jll"]
git-tree-sha1 = "44ec54b0e2acd408b0fb361e1e9244c60c9c3dd4"
registries = "General"
uuid = "975044d2-76e6-5fbe-bf08-97ce7c6574c7"
version = "0.4.1+0"

[[deps.Xorg_xcb_util_renderutil_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_jll"]
git-tree-sha1 = "5b0263b6d080716a02544c55fdff2c8d7f9a16a0"
registries = "General"
uuid = "0d47668e-0667-5a69-a72c-f761630bfb7e"
version = "0.3.10+0"

[[deps.Xorg_xcb_util_wm_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_jll"]
git-tree-sha1 = "f233c83cad1fa0e70b7771e0e21b061a116f2763"
registries = "General"
uuid = "c22f9ab0-d5fe-5066-847c-f4bb1cd4e361"
version = "0.4.2+0"

[[deps.Xorg_xkbcomp_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libxkbfile_jll"]
git-tree-sha1 = "9a5e6e8f1a7c40941465c04840145e527f0d6b4b"
registries = "General"
uuid = "35661453-b289-5fab-8a00-3d9160c6a3a4"
version = "1.5.0+0"

[[deps.Xorg_xkeyboard_config_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xkbcomp_jll"]
git-tree-sha1 = "df77b22eb77051b3d0ef30aab979684f7482c66f"
registries = "General"
uuid = "33bec58e-1273-512f-9401-5d533626f822"
version = "2.48.0+0"

[[deps.Xorg_xtrans_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "a63799ff68005991f9d9491b6e95bd3478d783cb"
registries = "General"
uuid = "c5fb5394-a638-5e4d-96e5-b29de1b5cf10"
version = "1.6.0+0"

[[deps.ZipFile]]
deps = ["Libdl", "Printf", "Zlib_jll"]
git-tree-sha1 = "f492b7fe1698e623024e873244f10d89c95c340a"
registries = "General"
uuid = "a5390f91-8eb1-5f08-bee0-b1d1ffed6cea"
version = "0.10.1"

[[deps.Zlib_jll]]
deps = ["Libdl"]
uuid = "83775a58-1f1d-513f-b197-d71354ab007a"
version = "1.3.2+0"

[[deps.Zstd_jll]]
deps = ["CompilerSupportLibraries_jll", "Libdl"]
uuid = "3161d3a3-bdf6-5164-811a-617609db77b4"
version = "1.5.7+1"

[[deps.eudev_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "c3b0e6196d50eab0c5ed34021aaa0bb463489510"
registries = "General"
uuid = "35ca27e7-8b34-5b7f-bca9-bdc33f59eb06"
version = "3.2.14+0"

[[deps.fzf_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b6a34e0e0960190ac2a4363a1bd003504772d631"
registries = "General"
uuid = "214eeab7-80f7-51ab-84ad-2988db7cef09"
version = "0.61.1+0"

[[deps.libaom_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "21e05cef1411bfe6b22a1ca8cbdc64a297d4b447"
registries = "General"
uuid = "a4ae2306-e953-59d6-aa16-d00cac43593b"
version = "3.15.3+0"

[[deps.libass_jll]]
deps = ["Artifacts", "Bzip2_jll", "FreeType2_jll", "FriBidi_jll", "HarfBuzz_jll", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "cb007192783c56d8249db4cf0e3495001edfe414"
registries = "General"
uuid = "0ac62f75-1d6f-5e53-bd7c-93b484bb37c0"
version = "0.17.5+0"

[[deps.libblastrampoline_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "8e850b90-86db-534c-a0d3-1478176c7d93"
version = "5.15.0+0"

[[deps.libdecor_jll]]
deps = ["Artifacts", "Dbus_jll", "JLLWrappers", "Libdl", "Libglvnd_jll", "Pango_jll", "Wayland_jll", "xkbcommon_jll"]
git-tree-sha1 = "9bf7903af251d2050b467f76bdbe57ce541f7f4f"
registries = "General"
uuid = "1183f4f0-6f2a-5f1a-908b-139f9cdfea6f"
version = "0.2.2+0"

[[deps.libdrm_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libpciaccess_jll"]
git-tree-sha1 = "28e57478e8a160d346a19c28b3fffb9273bcc9c2"
registries = "General"
uuid = "8e53e030-5e6c-5a89-a30b-be5b7263a166"
version = "2.4.134+0"

[[deps.libevdev_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "56d643b57b188d30cccc25e331d416d3d358e557"
registries = "General"
uuid = "2db6ffa8-e38f-5e21-84af-90c45d0032cc"
version = "1.13.4+0"

[[deps.libfdk_aac_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "f4b5792967cc898b39fe56ef7c93e0075d2027f4"
registries = "General"
uuid = "f638f0a6-7fb0-5443-88ba-1cc74229b280"
version = "3.0.0+0"

[[deps.libinput_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "eudev_jll", "libevdev_jll", "mtdev_jll"]
git-tree-sha1 = "a0b057654f8888fb1e13422febfaf1b7cf90b636"
registries = "General"
uuid = "36db933b-70db-51c0-b978-0f229ee0e533"
version = "1.30.4+0"

[[deps.libpng_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "1fcd6cf05d23adab0b5ffc496d020537215751dc"
registries = "General"
uuid = "b53b4c65-9356-5827-b1ea-8c7a1a84506f"
version = "1.6.59+1"

[[deps.libva_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll", "Xorg_libXext_jll", "Xorg_libXfixes_jll", "libdrm_jll"]
git-tree-sha1 = "21cbc8fc2ac0bb182ed461e556d9c062ae6a3164"
registries = "General"
uuid = "9a156e7d-b971-5f62-b2c9-67348b8fb97c"
version = "2.24.1+0"

[[deps.libvorbis_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Ogg_jll"]
git-tree-sha1 = "11e1772e7f3cc987e9d3de991dd4f6b2602663a5"
registries = "General"
uuid = "f27f6e37-5d2b-51aa-960f-b287f2bc3b7a"
version = "1.3.8+0"

[[deps.mpg123_jll]]
deps = ["Artifacts", "LazyJLLWrappers", "Libdl"]
git-tree-sha1 = "6ba307937e0ec95521aeea5492083e0e7b8fa5c1"
registries = "General"
uuid = "3205ef68-7822-558b-ad0d-1b4740f12437"
version = "1.34.0"

[[deps.mtdev_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b4d631fd51f2e9cdd93724ae25b2efc198b059b1"
registries = "General"
uuid = "009596ad-96f7-51b1-9f1b-5ce2d5e8a71e"
version = "1.1.7+0"

[[deps.nghttp2_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "8e850ede-7688-5339-a07c-302acd2aaf8d"
version = "1.70.0+0"

[[deps.p7zip_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "3f19e933-33d8-53b3-aaab-bd5110c3b7a0"
version = "17.8.5+0"

[[deps.x264_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "259b60b03674ab6a9eb638ec31b8705762c4c31d"
registries = "General"
uuid = "1270edf5-f2f9-52d2-97e9-ab00b5d0237a"
version = "10165.0.0+0"

[[deps.x265_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "2157099b8ffffc130d5ebc67d38ea501b6101f97"
registries = "General"
uuid = "dfaa095f-4041-5dcd-9319-2fabd8486b76"
version = "4.2.0+0"

[[deps.xkbcommon_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libxcb_jll", "Xorg_xkeyboard_config_jll"]
git-tree-sha1 = "a1fc6507a40bf504527d0d4067d718f8e179b2b8"
registries = "General"
uuid = "d8fb68d0-12a3-5cfd-a85a-d49703b185fd"
version = "1.13.0+0"

[registries.General]
url = "https://github.com/JuliaRegistries/General.git"
uuid = "23338594-aafe-5451-b93e-139f81909106"
"""

# ╔═╡ Cell order:
# ╠═723ba64b-64d3-41d2-b6f2-e40ad0735b7a
# ╠═a2feec6e-4ff9-415e-b66e-d2cbedc5dd09
# ╠═1af64d30-a7cf-4d6f-ad0f-32d6841c4e06
# ╠═cd472b22-0519-4649-903e-61ea28093a0f
# ╠═4d6373ba-66ae-49de-a9d0-d8fc3fbc86cd
# ╠═15c6b54e-b530-4f99-80f9-8f92ec04257b
# ╠═d8b8ac4c-8a14-4553-ba59-3cb0b9f8a3ae
# ╠═d5f971f8-bce3-4e90-8851-ddc2ea65dc88
# ╠═414aba86-e75a-4568-b7ff-97ca0774e8cc
# ╠═f1721083-ea0b-41ed-a836-594fb5f917fa
# ╠═4f56723e-0e54-4b04-bd66-b1c9af483690
# ╠═714cdf1e-7f34-4e1b-b537-b438d60b9486
# ╠═adfb1bf2-ade0-4ed0-bb52-1c0957e90966
# ╠═cb71052b-628b-4a9c-b065-9748a373814f
# ╠═2db9c87d-4c5b-4912-bfad-01a7aeef10d8
# ╠═88c6a5a9-3163-40ac-8929-29e459ee9b41
# ╠═b2288663-8579-43db-9528-3dbc0dd3abbd
# ╠═3ecca6dc-d30e-463f-9bb8-7fd505c26d59
# ╠═172b2ac9-8915-48f9-a998-bb2a8c1aa20a
# ╠═6034428c-1b40-45fc-a013-a0e34c54dda5
# ╠═f6f01084-cdff-410e-90d1-faa6f4976a79
# ╠═afddc74d-deb5-45bb-aef0-3b38b5068f94
# ╠═e5174a98-c3d8-4e9e-9033-ee732f4d4e5b
# ╠═3c29e215-6c8b-4184-918f-40fd4268c6e1
# ╠═a83da6fb-a29e-427b-857c-4722cc8e8c13
# ╠═ee106229-7e02-4a35-a1c4-54299e965633
# ╠═1f15837f-337b-40f2-a41e-ceb5c4134bc9
# ╠═f3a38ca0-54b0-4cf9-b584-5818bd4978dc
# ╠═aeddad42-ff43-47e2-9ab6-72643aa7b5e2
# ╠═5d3b0734-2f68-4c76-9fad-25ecd4ccb1e3
# ╠═0fd85fdb-0ef9-4794-8851-3fb01c91223b
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
