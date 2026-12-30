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

# ╔═╡ 87fbc3d9-0d92-44aa-ac65-58b05ba854ff
begin
	# Pluto's own package manager is off here: these notebooks use flexOPT's environment (LabSetup.jl)
	import Pkg
	Pkg.activate(get(ENV, "FLEXOPT_DIR", normpath(joinpath(@__DIR__, "..", "..", ".."))); io=devnull)
	LAB_READY = include(joinpath(@__DIR__, "LabSetup.jl"))
end

# ╔═╡ e1f18ace-6fd8-4da6-9e67-72c4a69333a1
begin
	LAB_READY
	include(joinpath(FLEXOPT_DIR, "dev", "inverseLab_jan2027", "mars1D", "env.jl"))
	include(joinpath(@__DIR__, "MarsCore.jl"))
	include(joinpath(FLEXOPT_DIR, "dev", "inverseLab_jan2027", "mars1D", "marsDSM.jl"))
	MARS_READY = true
	TableOfContents(title="8b · Mars flexOPT")
end

# ╔═╡ c21e8815-de02-4a58-a317-667fc17737e6
md"""
# 8b · Mars : formes d'onde de référence avec flexOPT (1-D, OPT3)
**flexOPT Lab — M2 Problème inverse · N. Fuji** · *Reference waveforms of the lab's 1-D Mars*

Le bac à sable du notebook 8 simule une **tranche 2-D** de la planète (différences finies en temps, source linéique) : les temps sont justes, pas les amplitudes. Ici, on calcule les formes d'onde **d'une vraie source ponctuelle dans le Mars 1-D** avec le solveur sphérique de flexOPT (`dev/spherical1Delastic`), comme pour le catalogue lunaire (`dev/moonRSGT`) :

* le champ est développé en harmoniques sphériques ; pour chaque fréquence ω et chaque degré l, il reste une équation **radiale** (P-SV avec le noyau liquide en q = P/ω, et SH dans le manteau et la croûte) ;
* l'opérateur radial est le schéma **OPT3** de flexOPT (recette faible, une zone par couche) : A(ω, l) = Ω²T + H₀ + k H_k + Λ H_Λ avec Λ = l(l + 1) ;
* chaque système (ω, l) est résolu par **LU** creuse (la règle de flexOPT pour le 1-D en fréquence) ; la source est placée au pôle et le champ est ensuite tourné vers la géométrie réelle (événement → InSight) ;
* la somme sur l et la transformée de Fourier inverse (avec la fréquence complexe ω − iω_I qui amortit le repliement) donnent les sismogrammes Z, R, T.

Coût : f ≤ 1/30 Hz, h = 10 km, environ 110 fréquences × 400 degrés → **une minute environ** par source (toutes les distances d'un coup). La première fois, flexOPT construit les recettes OPT3 du sphérique (deux minutes environ), ensuite elles sont lues sur le disque.

Rien n'est écrit dans `src/` : le code est dans `dev/inverseLab_jan2027/mars1D/marsDSM.jl` (le modèle du labo → planet1D, puis le solveur de `dev/spherical1Delastic` et le disque de `dev/spherical1DelasticKernel`).
"""

# ╔═╡ 89adc7d9-d7bc-4ee8-9361-6879034e40b8
md"""
## 1 · Le modèle
Les mêmes curseurs que dans le notebook 8 : profondeurs (CMB comprise) et facteurs appliqués au modèle de départ.

croûte (km) $(@bind sd1 Slider(20:2:90; default=50, show_value=true)) transition (km) $(@bind sd2 Slider(400:20:1500; default=1000, show_value=true))
 **profondeur de la CMB (km)** $(@bind sCMB Slider(1300:10:2000; default=1560, show_value=true)) couche fondue (km) $(@bind sHM Slider(0:10:300; default=0, show_value=true))

V<sub>P</sub> manteau sup. × $(@bind sUP Slider(0.9:0.005:1.15; default=1.0, show_value=true)) V<sub>S</sub> manteau sup. × $(@bind sUS Slider(0.9:0.005:1.15; default=1.0, show_value=true))
 V<sub>P</sub> manteau inf. × $(@bind sLP Slider(0.9:0.005:1.2; default=1.0, show_value=true)) V<sub>S</sub> manteau inf. × $(@bind sLS Slider(0.9:0.005:1.2; default=1.0, show_value=true))
 ρ manteau × $(@bind sMR Slider(0.85:0.005:1.2; default=1.0, show_value=true)) ρ noyau × $(@bind sCR Slider(0.8:0.005:1.3; default=1.0, show_value=true))
"""

# ╔═╡ 249cd7a6-8733-4c87-ad6a-213d4f8c4d04
begin
	MARS_READY
	function sliderModel(d1, d2, cmb, hm, up, us, lp, ls, mr, cr)
		m = startModel(); m.d1 = d1; m.d2 = d2; m.rc = MARS_R - cmb; m.hm = hm
		m.L[:umantle][:vp] .*= up; m.L[:umantle][:vs] .*= us; m.L[:lmantle][:vp] .*= lp; m.L[:lmantle][:vs] .*= ls
		for l in (:umantle, :lmantle); m.L[l][:rho] .*= mr; end
		m.L[:core][:rho] .*= cr
		m
	end
	myModel = sliderModel(sd1, sd2, sCMB, sHM, sUP, sUS, sLP, sLS, sMR, sCR)
	checkModel(myModel) ? md"Modèle cohérent." : md"**Modèle incohérent** : croûte < transition < couche fondue + noyau."
end

# ╔═╡ 5529e896-6158-4c17-a163-b1f69c93dd5c
md"""
## 2 · La source et le calcul
Les événements du labo (`events.csv` des données ; profondeurs et positions, la station est InSight). Les séismes reçoivent un double couple (choisissez-le), les impacts une **force verticale** en surface.

événement $(@bind evK Select([1 => "cf (séisme, 28.5°)", 2 => "S1222a (séisme, 37.0°)", 3 => "S1094b (impact, 58.5°)", 4 => "S1000a (impact, 126.7°)", 5 => "q1 (séisme, 26.1°)", 6 => "i2 (impact, 149.1°)", 7 => "q3 (séisme, 35.4°)", 8 => "i4 (impact, 77.9°)"]; default=2))
 mécanisme (séismes) : direction $(@bind dcS Slider(0:5:355; default=30, show_value=true))° pendage $(@bind dcD Slider(5:5:90; default=60, show_value=true))° glissement $(@bind dcR Slider(-180:5:180; default=90, show_value=true))°

f max $(@bind fmaxS Select([1 / 50 => "1/50 Hz (T ≥ 50 s, ~15 s)", 1 / 30 => "1/30 Hz (T ≥ 30 s, ~1 min)", 1 / 20 => "1/20 Hz (T ≥ 20 s, ~3 min)"]; default=1 / 30))
 pas radial $(@bind hS Select([10.0 => "h = 10 km", 5.0 => "h = 5 km (vérifier la convergence)"]))
 grandeur $(@bind qtyS Select([:velocity => "vitesse", :displacement => "déplacement"]))
 $(@bind runDSM CheckBox(default=false)) **Lancer**
"""

# ╔═╡ e04ae8d1-c7fd-4aeb-9bcd-4d7c7836c332
begin
	# the lab's events (events.csv of mars_pluto_data.zip): id, kind, lat, lon, distance (°), depth (km)
	EVENTS = [("cf", :quake, 9.0, 164.0, 28.52, 30.0), ("s1222a", :quake, -3.0, 171.9, 37.02, 22.0), ("s1094b", :impact, 34.8, 189.9, 58.48, 0.0),
		("s1000a", :impact, 38.1, 281.0, 126.67, 0.0), ("q1", :quake, 15.99, 159.52, 26.13, 29.0), ("i2", :impact, 24.9, 305.88, 149.11, 0.0),
		("q3", :quake, 15.75, 169.82, 35.42, 12.0), ("i4", :impact, 15.37, 214.28, 77.88, 0.0)]
	ev = EVENTS[evK]
	# stations: InSight first, then along the great circle from the event through InSight, every 2°
	azIns = let (φ1, λ1, φ2, λ2) = deg2rad.((ev[3], ev[4], INSIGHT...)); rad2deg(atan(sin(λ2 - λ1) * cos(φ2), cos(φ1) * sin(φ2) - sin(φ1) * cos(φ2) * cos(λ2 - λ1))) end
	rsDist = collect(2.0:2.0:178.0)
	stations = vcat([INSIGHT], [destination(ev[3], ev[4], Δ, azIns) for Δ in rsDist])
	Markdown.parse("**$(ev[1])** : $(ev[2] == :quake ? "séisme" : "impact") à $(ev[6]) km, azimut vers InSight $(round(azIns; digits=1))°, $(length(stations)) stations (InSight + une tous les 2° sur le grand cercle).")
end

# ╔═╡ 6e7793e1-5702-4f21-bfe5-d094a01301f9
begin
	dsmParams = marsDSMParams(fmax=fmaxS, h=hS)
	dsmSys = (runDSM && checkModel(myModel)) ? marsSystems(myModel, dsmParams; recipes=marsRecipes, configs=shConfigs) : nothing
	dsmSys === nothing ? md"*(cochez Lancer)*" : md"Systèmes : P-SV $(maximum(maximum, dsmSys[2].dofmap)) inconnues radiales, SH $(maximum(maximum, dsmSys[3].dofmap)) ($(length(dsmSys[2].segments)) zones)."
end

# ╔═╡ 774f22af-adb1-4ca9-8959-ff5fe49dac70
begin
	dsm = dsmSys === nothing ? nothing : let src = (ev[3], ev[4], max(ev[6], 1.0))
		kw = (source=src, stations=stations, params=dsmParams, recipes=marsRecipes, configs=shConfigs, systems=dsmSys, quantity=qtyS)
		ev[2] == :quake ? marsSeismograms(myModel; M=doubleCouple(strike=dcS, dip=dcD, rake=dcR, M0=1e17), kw...) :
			marsSeismograms(myModel; F=(1e10, 0.0, 0.0), kw...)      # impact: vertical force 1e10 N (our pick)
	end
	dsm === nothing ? md"" : Markdown.parse("Calcul : $(round(dsm.info.solve_s; digits=1)) s, $(dsm.info.nω) fréquences, l ≤ $(dsm.info.lmax). Δ(InSight) = $(round(dsm.Δ[1]; digits=2))° (events.csv : $(ev[5])°). Source : $(ev[2] == :quake ? "double couple M₀ = 10¹⁷ N·m" : "force verticale 10¹⁰ N").")
end

# ╔═╡ 7a5849ef-a646-4a78-9981-368b963c47a0
md"""
### Section le long du grand cercle
Traces **brutes** (une seule échelle pour toutes, fixée par les stations au-delà de 20° : pas de normalisation ; les déviations sont écrêtées à ±2,4°), une tous les 2°, avec les temps des rais du même modèle (tirets). gain $(@bind rsGain Slider(0.5:0.5:20; default=2, show_value=true)) fenêtre (s) $(@bind rsTmax Slider(600:100:3000; default=1800, show_value=true))
"""

# ╔═╡ 7c41a783-d927-4903-8aa0-b705a227c7c8
if dsm !== nothing
	let m = myModel, d = rsDist, tt = dsm.t, k = tt .<= rsTmax
		curves = [(ph, filter(!isnothing, phaseTable(m, ph, MARS_R - max(ev[6], 1.0)))) for ph in PHASES]
		far = findall(>=(20), d) .+ 1                       # one common scale, set by the stations beyond 20° (the nearest ones are much larger: clipped)
		sc = maximum(abs, vcat(vec(dsm.Z[k, far]), vec(dsm.R[k, far]), vec(dsm.T[k, far]))) + 1e-30
		panels = map(((dsm.Z, "Z"), (dsm.R, "R"), (dsm.T, "T"))) do (U, lab)
			p = plot(; yflip=true, xlabel="distance (°)", ylabel="temps depuis l'origine (s)", title="$(lab) (une échelle commune)", legend=:bottomright, legendfontsize=6, ylims=(0, rsTmax))
			for (j, Δ) in enumerate(d)
				plot!(p, Δ .+ clamp.(rsGain .* 2 .* U[k, j+1] ./ sc, -2.4, 2.4), tt[k]; color=:black, lw=0.5, label="")
			end
			for (ph, tb) in curves
				isempty(tb) && continue; dd = [(x = rad2deg(t[2]) % 360; x > 180 ? 360 - x : x) for t in tb]
				plot!(p, dd, [t[3] for t in tb]; ls=:dash, lw=1, label=ph)
			end
			vline!(p, [dsm.Δ[1]]; color=:dodgerblue, ls=:dot, label="InSight"); p
		end
		plot(panels...; layout=(1, 3), size=(1200, 520))
	end
else
	md""
end

# ╔═╡ e0fe62d9-fee3-494a-a71c-fda3326ac732
md"### À InSight"

# ╔═╡ 2243b110-4f55-4638-b2de-925bd1a04293
if dsm !== nothing
	let arr = arrivals(myModel, deg2rad(dsm.Δ[1]), max(ev[6], 1.0)), tt = dsm.t, k = tt .<= rsTmax
		u = qtyS == :velocity ? "m/s" : "m"
		ps = [begin
			p = plot(tt[k], U[k, 1]; color=:black, lw=0.8, ylabel="$(lab) ($u)", legend=false)
			for a in arr; a[2] < rsTmax && (vline!(p, [a[2]]; alpha=0.4); annotate!(p, a[2], maximum(abs, U[k, 1]), text(a[1], 7, :bottom))); end; p
		end for (U, lab) in ((dsm.Z, "Z"), (dsm.R, "R"), (dsm.T, "T"))]
		plot(ps...; layout=(3, 1), size=(1000, 520), xlabel="temps depuis l'origine (s) — Δ = $(round(dsm.Δ[1]; digits=2))°")
	end
else
	md""
end

# ╔═╡ 2a5189b1-33d9-4d8c-af46-e1beb0f9613c
md"""
## 3 · Comparer à la tranche 2-D du bac à sable
Même modèle, même profondeur, même distance ; les deux avec la source M<sub>rr</sub> (la seule commune : la tranche 2-D n'autorise que M<sub>rr</sub> et M<sub>θθ</sub>). Les unités ne sont pas les mêmes (source ponctuelle en 3-D contre source linéique en 2-D) : chaque trace garde ses propres valeurs, sur son propre axe. Comparez les **temps** (ils doivent coïncider) et la **forme** (la source linéique déphase l'impulsion d'environ 45° et l'étale en 1/√r). Les ondes de surface de la tranche arrivent **trop tard** : la croûte de 50 km n'y a que quelques mailles et la dispersion numérique ralentit les ondes de Rayleigh (pic de Z à 37° pour S1222a : 1126 s avec Δr = 12 km, 945 s avec Δr = 6 km, 830 s environ ici). Les ondes de volume de la tranche, elles, sont à l'heure.

$(@bind runCmp CheckBox(default=false)) Lancer la comparaison (une minute de flexOPT + quelques secondes de différences finies)
"""

# ╔═╡ ff77e335-9035-4a13-9943-71fb12459623
if runCmp && dsmSys !== nothing
	let Δ = dsm.Δ[1], z = max(ev[6], 1.0), ns = destination(90.0, 0.0, Δ, 180.0)
		a = marsSeismograms(myModel; source=(90.0, 0.0, z), stations=[ns], M=(1e17, 0, 0, 0, 0, 0), params=dsmParams, recipes=marsRecipes, configs=shConfigs, systems=dsmSys)
		T0 = round(1 / fmaxS)
		f = fdRun(myModel; dr=12.0, T0=max(T0, 40.0), tmax=min(rsTmax, 1500), depth=z, src=:mrr, nsnap=0)
		j = round(Int, deg2rad(Δ) / f.dth) + 1; tf = ((1:f.nrec) .- 1) .* f.dtRec .- f.t0; k = a.t .<= min(rsTmax, 1500)
		arr = arrivals(myModel, deg2rad(Δ), z)
		p1 = plot(a.t[k], a.Z[k, 1]; color=:black, label="flexOPT 1-D, point Mrr (m/s)", title="Z à Δ = $(round(Δ; digits=1))°, profondeur $(z) km", legend=:topright)
		p2 = plot(tf, f.recZ[:, j]; color=:crimson, label="tranche 2-D, ligne Mrr (unités du code)", legend=:topright, xlabel="temps depuis l'origine (s)")
		for p in (p1, p2), x in arr; x[2] < 1500 && vline!(p, [x[2]]; alpha=0.3, label=""); end
		plot(p1, p2; layout=(2, 1), size=(1000, 460), link=:x)
	end
else
	md""
end

# ╔═╡ 23aaa377-44c0-47bc-8f91-3241c2314394
md"""
## 4 · Une dérivée de Fréchet des formes d'onde
Pour une profondeur d'interface (ici la CMB), la dérivée de la trace par rapport au paramètre s'obtient par différences finies : deux calculs, u(m) et u(m + δh). On voit **où** dans la trace l'information sur la CMB se trouve (PcP, ScS, SKS…), et ce que l'inversion de formes d'onde doit ajuster.

δh (km) $(@bind dCMB Slider(5:5:50; default=20, show_value=true)) $(@bind runFre CheckBox(default=false)) Lancer (un calcul de plus)
"""

# ╔═╡ abd97ea8-880a-4875-a144-3c6a7b28804d
if runFre && dsm !== nothing
	let m2 = copy(myModel)
		m2.rc -= dCMB                                       # the CMB deeper by δh
		if !checkModel(m2)
			md"*Modèle perturbé incohérent : réduisez δh.*"
		else
			sys2 = marsSystems(m2, dsmParams; recipes=marsRecipes, configs=shConfigs)
			kw = (source=(ev[3], ev[4], max(ev[6], 1.0)), stations=[INSIGHT], params=dsmParams, recipes=marsRecipes, configs=shConfigs, systems=sys2, quantity=qtyS)
			b = ev[2] == :quake ? marsSeismograms(m2; M=doubleCouple(strike=dcS, dip=dcD, rake=dcR, M0=1e17), kw...) : marsSeismograms(m2; F=(1e10, 0.0, 0.0), kw...)
			k = dsm.t .<= rsTmax; arr = arrivals(myModel, deg2rad(dsm.Δ[1]), max(ev[6], 1.0))
			ps = []
			for (U, V, lab) in ((dsm.Z, b.Z, "Z"), (dsm.R, b.R, "R"), (dsm.T, b.T, "T"))
				p = plot(dsm.t[k], U[k, 1]; color=:black, lw=0.8, label="u(m)", ylabel=lab, legend=:topright)
				plot!(p, dsm.t[k], V[k, 1]; color=:dodgerblue, lw=0.8, label="u(m + δh)")
				q = plot(dsm.t[k], (V[k, 1] .- U[k, 1]); color=:crimson, lw=1, label="u(m + δh) − u(m) (son propre axe)", ylabel="δ$(lab)", legend=:topright)
				for pp in (p, q), x in arr
					x[1] in ("PcP", "ScS", "SKS", "PKP") && x[2] < rsTmax && (vline!(pp, [x[2]]; alpha=0.4, label=""); annotate!(pp, x[2], maximum(abs, pp === p ? U[k, 1] : V[k, 1] .- U[k, 1]), text(x[1], 7, :bottom)))
				end
				push!(ps, p, q)
			end
			plot(ps...; layout=(6, 1), size=(1000, 900), xlabel="temps depuis l'origine (s) — CMB $(round(Int, MARS_R - myModel.rc)) → $(round(Int, MARS_R - m2.rc)) km ; ∂u/∂h ≈ différence / δh")
		end
	end
else
	md""
end

# ╔═╡ 3aea15a4-d30a-4239-8863-c43e2bd6b4dc
md"""
**À faire.**
1. S1222a, f ≤ 1/30 Hz : repérez P, S, les ondes de surface (Rayleigh sur Z et R, Love sur T). Pourquoi les ondes de surface dominent-elles sur Mars avec une croûte de 50 km ?
2. Changez le mécanisme (direction, pendage) : qu'est-ce qui change sur Z, R et T ? Et pour un impact (force verticale) : pourquoi T est-il nul ?
3. Convergence : h = 10 km puis 5 km. De combien les traces changent-elles ? (Le script `dev/inverseLab_jan2027/mars1D/check.jl` donne 3 % sur Z et R, 0,2 % sur T à 1/30 Hz.)
4. Comparaison 2-D / 3-D (partie 3) : les temps coïncident-ils ? Mesurez le déphasage.
5. Dérivée de Fréchet (partie 4) : sur quelles phases la CMB agit-elle ? Comparez avec ∂T/∂(profondeur CMB) du notebook 8.

*Les données du « Mars caché » du notebook 8 ne sont pas calculées ainsi* : ce sont des impulsions aux temps des rais (pour pointer). Ces formes d'onde de référence permettent une vraie inversion de formes d'onde, sur des données qui seraient calculées avec le même solveur.

### Sources
Geller & Ohminato (1994), *GJI* 116, 421 et Kawai, Takeuchi & Geller (2006), *GJI* 164, 411 (DSM) · Takeuchi & Saito (1972), *Methods in Computational Physics* 11 · Zhao & Chevrot (2011), *GJI* 185, 922 (tenseurs de Green des déformations) · Golombek et al. (2020), *Nature Communications* (position d'InSight). Nos choix : le modèle de départ, M₀ = 10¹⁷ N·m, la force 10¹⁰ N des impacts, f ≤ 1/30 Hz.
"""

# ╔═╡ Cell order:
# ╠═c21e8815-de02-4a58-a317-667fc17737e6
# ╠═87fbc3d9-0d92-44aa-ac65-58b05ba854ff
# ╠═e1f18ace-6fd8-4da6-9e67-72c4a69333a1
# ╠═89adc7d9-d7bc-4ee8-9361-6879034e40b8
# ╠═249cd7a6-8733-4c87-ad6a-213d4f8c4d04
# ╠═5529e896-6158-4c17-a163-b1f69c93dd5c
# ╠═e04ae8d1-c7fd-4aeb-9bcd-4d7c7836c332
# ╠═6e7793e1-5702-4f21-bfe5-d094a01301f9
# ╠═774f22af-adb1-4ca9-8959-ff5fe49dac70
# ╠═7a5849ef-a646-4a78-9981-368b963c47a0
# ╠═7c41a783-d927-4903-8aa0-b705a227c7c8
# ╠═e0fe62d9-fee3-494a-a71c-fda3326ac732
# ╠═2243b110-4f55-4638-b2de-925bd1a04293
# ╠═2a5189b1-33d9-4d8c-af46-e1beb0f9613c
# ╠═ff77e335-9035-4a13-9943-71fb12459623
# ╠═23aaa377-44c0-47bc-8f91-3241c2314394
# ╠═abd97ea8-880a-4875-a144-3c6a7b28804d
# ╠═3aea15a4-d30a-4239-8863-c43e2bd6b4dc
