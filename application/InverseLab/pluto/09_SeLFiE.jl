### A Pluto.jl notebook ###
# v0.20.21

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

# ╔═╡ 252bac67-6600-4ccd-9cf4-10b062f2264b
md"""
# 9 · SeLFiE
**flexOPT Lab — M2 Problème inverse · N. Fuji** · *Constrain a property from data attributes, not from an image*

**SeLFiE** (Franken, Armitage, Fuji, Fournier et al. 2020 ; projet MuseSeLFiE ; ateliers CLEEDI) : au lieu de faire une image du sous-sol puis de l'interpréter, on pose directement une **question** (« y a-t-il un objet lent ? ») et on apprend, sur des modèles simulés, quels **attributs des données** y répondent. Ici, les simulations sont celles de flexOPT (recette OPT3 de l'onde SH), et l'on compare à côté à une inversion de formes d'onde (une image).

**Avant de commencer** : Julia ≥ 1.12 (1.13 conseillé) et Pluto (`] add Pluto`, puis `using Pluto; Pluto.run()`) ; ouvrez ce fichier depuis le dépôt flexOPT (`application/InverseLab/pluto/`). La première ouverture installe PlutoUI et Plots dans `plotenv/` à côté des notebooks et charge flexOPT (quelques minutes). Les recettes OPT sont lues dans `helpers/famousOperators/`, rien n'est recalculé. Les cellules lourdes ne tournent que si « Lancer » est coché.
"""

# ╔═╡ c52a7b65-23bb-40da-8b8a-3b02492afb45
begin
	# Pluto's own package manager is off here: these notebooks use flexOPT's environment (LabSetup.jl)
	import Pkg
	Pkg.activate(get(ENV, "FLEXOPT_DIR", normpath(joinpath(@__DIR__, "..", "..", ".."))); io=devnull)
	LAB_READY = include(joinpath(@__DIR__, "LabSetup.jl"))
end

# ╔═╡ 63514b7e-e756-4b67-9154-1d7ed19e9219
begin
	LAB_READY
	TableOfContents(title="9 · SeLFiE")
end

# ╔═╡ 697486f7-f00f-488b-9013-c20fd34191a7
md"""
## 1 · L'expérience et les familles de modèles
Un tir en surface, une ligne de récepteurs, une onde SH. La **propriété** : *y a-t-il un objet lent (μ réduit) dans le sous-sol ?* Choisissez les familles qui entrent dans l'apprentissage — c'est votre **a priori** : ce que vous ne montrez pas, le classifieur ne le connaît pas.
"""

# ╔═╡ d96a81fd-8788-4618-a33c-10cd93940d84
md"""
familles d'apprentissage $(@bind fams MultiCheckBox(["bg" => "fond seul (gradient aléatoire) — non", "layer" => "fond + couche — non", "disc" => "objet disque — oui", "ellipse" => "objet allongé — oui", "deep" => "petit objet profond — oui"]; default=["bg", "layer", "disc", "ellipse"]))

modèles par famille $(@bind nPer Slider(10:5:60; default=30, show_value=true)) attributs $(@bind attrs MultiCheckBox(["energy" => "énergie par récepteur", "late" => "énergie tardive / précoce", "pick" => "temps de première arrivée", "resid" => "écart au modèle de référence", "lag" => "décalage par corrélation"]; default=["late", "resid", "lag"]))
 $(@bind runTrain CheckBox(default=false)) Simuler et apprendre
"""

# ╔═╡ c90d54b8-15e7-4276-aa30-fe9b46d3a8e4
begin
	LAB_READY
	SNX, SNZ, SNT = 54, 38, 260
	SRD = labRecipe("SH", "div"); sg = LabGrid(SNX, SNZ, 10)
	sEnt, sNdof = buildEntries(SRD, sg)
	sRef = uniformModel(sg, "SH")
	sDamp = referenceDamping(SRD, sg, sEnt, sNdof, sRef)
	sWav = labRicker(SNT, SRD["Δ"][end], 0.1)
	sSrc = (SNX ÷ 3, sg.pad + 2)
	sRecs = [(i, sg.pad + 2) for i in sg.pad+2:3:SNX-sg.pad-2]
	sRecD = [receiverDof(SRD, sg, r...) for r in sRecs]
	sSrcD = sourceDofs(SRD, sg, sSrc...)
	simulate(m) = labForward(TimeSim(SRD, sg, sEnt, sNdof, m, sDamp; nt=SNT), [(k, a .* sWav) for (k, a) in sSrcD]; rec=sRecD).traces
	dRef = simulate(sRef)
	# model families: (label, has object?)
	function familyModel(f, rng)
		m = uniformModel(sg, "SH"); μ0 = m["μ"][1]
		gr_ = 0.25 * rand(rng)                                     # background gradient with depth
		for j in 1:SNZ, i in 1:SNX; m["μ"][i, j] = μ0 * (1 + gr_ * (j - sg.pad) / SNZ); end
		if f == "layer"
			zl = rand(rng, sg.pad+6:SNZ-sg.pad); m["μ"][:, zl:end] .*= 1 + 0.3rand(rng)
		elseif f in ("disc", "ellipse", "deep")
			ic = rand(rng, sg.pad+6:SNX-sg.pad-6)
			jc = f == "deep" ? rand(rng, SNZ-sg.pad-6:SNZ-sg.pad-2) : rand(rng, sg.pad+6:SNZ-sg.pad-4)
			a = f == "deep" ? 2 + 2rand(rng) : 3 + 4rand(rng); b = f == "ellipse" ? a / (2 + 2rand(rng)) : a
			fac = 0.55 + 0.3rand(rng)
			for j in 1:SNZ, i in 1:SNX; ((i - ic) / a)^2 + ((j - jc) / b)^2 < 1 && (m["μ"][i, j] *= fac); end
		end
		m, f in ("disc", "ellipse", "deep")
	end
	md"Expérience : grille $(SNX) × $(SNZ), $(length(sRecs)) récepteurs, $(SNT) pas de temps. Une simulation ≈ $(round(@elapsed(simulate(sRef)); digits=2)) s."
end

# ╔═╡ b09d40a7-4671-429d-aa34-684f208f397e
begin
	"Attributes of one data set (receivers × time), relative to the reference data."
	function attributes(d, which)
		v = Float64[]; nr, nt = size(d); half = nt ÷ 2
		for r in 1:nr
			tr = d[r, :]; ref = dRef[r, :]
			"energy" in which && push!(v, log(sum(abs2, tr) + 1e-12))
			"late" in which && push!(v, log((sum(abs2, tr[half:end]) + 1e-12) / (sum(abs2, tr[1:half]) + 1e-12)))
			"pick" in which && push!(v, something(findfirst(x -> abs(x) > 0.05maximum(abs, tr), tr), nt) / nt)
			"resid" in which && push!(v, log(sum(abs2, tr .- ref) + 1e-12))
			if "lag" in which
				cc = [sum(tr[max(1, 1 + l):min(nt, nt + l)] .* ref[max(1, 1 - l):min(nt, nt - l)]) for l in -20:20]
				push!(v, argmax(cc) - 21.0)
			end
		end
		v
	end
	"Logistic regression with an L2 penalty, by Newton's method (IRLS)."
	function logistic(X, y; λ=1e-2, it=30)
		A = hcat(ones(size(X, 1)), X); w = zeros(size(A, 2))
		for _ in 1:it
			p = 1 ./ (1 .+ exp.(-A * w)); W = p .* (1 .- p)
			H = A' * (W .* A) + λ * I; w -= H \ (A' * (p .- y) + λ * w)
		end
		w
	end
	predict(w, X) = 1 ./ (1 .+ exp.(-(hcat(ones(size(X, 1)), X) * w)))
	md"Attributs et classifieur définis (régression logistique) : à vous de les changer."
end

# ╔═╡ fd0d6b67-e335-4e4d-9868-bb0d6f08675d
if !runTrain || isempty(fams) || isempty(attrs)
	md"*(choisissez au moins une famille et un attribut, puis cochez « Simuler et apprendre » : $(length(fams) * nPer) simulations)*"
else
	rng = MersenneTwister(2020)
	trainSet = [(f, familyModel(f, rng)...) for f in fams for _ in 1:nPer]
	Xraw = vcat([attributes(simulate(m), attrs)' for (_, m, _) in trainSet]...)
	yAll = Float64[o for (_, _, o) in trainSet]
	μX = mean(Xraw; dims=1); σX = std(Xraw; dims=1) .+ 1e-9
	Xs = (Xraw .- μX) ./ σX
	nAll = length(yAll); perm = randperm(MersenneTwister(1), nAll); nTr = round(Int, 0.7nAll)
	itr, ite = perm[1:nTr], perm[nTr+1:end]
	wLog = logistic(Xs[itr, :], yAll[itr])
	pTe = predict(wLog, Xs[ite, :])
	acc = mean((pTe .> 0.5) .== (yAll[ite] .> 0.5))
	priorYes = mean(yAll[itr])
	md"""
**$(nAll) modèles simulés**, $(nTr) pour apprendre, $(nAll - nTr) pour tester. Proportion de « oui » à l'apprentissage (a priori) : **$(round(priorYes; digits=2))**. Précision sur le test : **$(round(100acc; digits=1)) %**.
"""
end

# ╔═╡ 66b38731-ee49-4489-85ba-62c0664713af
if runTrain && !isempty(fams) && !isempty(attrs)
	let
		bins = 0:0.1:1; mids = Float64[]; freq = Float64[]
		for k in 1:length(bins)-1
			sel = (pTe .>= bins[k]) .& (pTe .< bins[k+1] + (k == length(bins) - 1))
			any(sel) && (push!(mids, mean(pTe[sel])); push!(freq, mean(yAll[ite][sel])))
		end
		p1 = plot([0, 1], [0, 1]; ls=:dash, color=:gray, label="parfait", xlabel="probabilité prédite", ylabel="fréquence observée", title="fiabilité (test)")
		scatter!(p1, mids, freq; label="classifieur")
		p2 = histogram(pTe[yAll[ite] .> 0.5]; bins=bins, alpha=0.6, label="vrai : oui", xlabel="p(oui)", title="séparation")
		histogram!(p2, pTe[yAll[ite] .< 0.5]; bins=bins, alpha=0.6, label="vrai : non")
		plot(p1, p2; layout=(1, 2), size=(800, 300))
	end
else
	md""
end

# ╔═╡ cad5bc35-32bd-423a-8ac9-a8f6c98182da
md"""
## 2 · Le modèle mystère : conclure, ou donner la plausibilité
On tire un modèle caché (peut-être d'une famille que vous n'avez pas montrée). Le classifieur donne p(oui | d) ; avec l'a priori π de l'apprentissage, le **facteur de Bayes**

$$B = \frac{p/(1-p)}{\pi/(1-\pi)}$$

dit de combien les données ont changé les chances (échelle de Jeffreys : B > 3 substantiel, > 10 fort, > 100 décisif). Mais d'abord : les attributs du mystère sont-ils **dans le nuage** d'apprentissage ? (distance de Mahalanobis.)

mystère n° $(@bind mystery NumberField(1:99; default=1)) $(@bind reveal CheckBox(default=false)) Révéler
"""

# ╔═╡ e14ded00-d962-4be8-b2fe-7848d6cdc3e8
begin
	trained = runTrain && !isempty(fams) && !isempty(attrs)
	if trained
		mrng = MersenneTwister(7919 * mystery)
		mysteryFam = rand(mrng, ["bg", "layer", "disc", "ellipse", "deep"])
		mysteryModel, mysteryHas = familyModel(mysteryFam, mrng)
		mysteryData = simulate(mysteryModel)
	end
	trained
end

# ╔═╡ 55ddadd5-c13a-4e41-8fa0-911de0858ff0
if trained
	let
		xm = (attributes(mysteryData, attrs)' .- μX) ./ σX
		pm = predict(wLog, xm)[1]
		B = (pm / (1 - pm + 1e-12)) / (priorYes / (1 - priorYes + 1e-12))
		Σ = cov(Xs[itr, :]) + 1e-3I; dM = sqrt((xm * (Σ \ xm'))[1])
		dTr = [sqrt((Xs[k:k, :] * (Σ \ Xs[k:k, :]'))[1]) for k in itr]
		inCloud = dM <= quantile(dTr, 0.95)
		jeff = B > 100 ? "décisif pour oui" : B > 10 ? "fort pour oui" : B > 3 ? "substantiel pour oui" : B > 1 / 3 ? "peu concluant" : B > 1 / 10 ? "substantiel pour non" : B > 1 / 100 ? "fort pour non" : "décisif pour non"
		Markdown.parse("""
p(objet | données) = **$(round(pm; digits=3))** ; facteur de Bayes **B = $(round(B; sigdigits=3))** ($(jeff)).
Distance de Mahalanobis au nuage d'apprentissage : $(round(dM; digits=2)) ($(inCloud ? "dans le nuage : la réponse a un sens" : "**hors du nuage** : ce cas ne ressemble à rien de ce qu'on a appris, la réponse ne vaut rien"))
$(reveal ? "\n**Révélé** : famille « $(mysteryFam) », objet : **$(mysteryHas ? "oui" : "non")**." : "")
""")
	end
else
	md""
end

# ╔═╡ f06428d7-f79b-40d3-ac16-652abf3c6852
md"""
## 3 · À côté : l'image par inversion de formes d'onde
Les mêmes données du mystère, inversées pour μ (descente de gradient, gradient adjoint exact, départ homogène). L'image montre-t-elle un objet ? Peut-on conclure à partir d'elle, et avec quelle confiance ?

itérations $(@bind nFWI Slider(1:1:10; default=5, show_value=true)) $(@bind runFWI CheckBox(default=false)) Lancer
"""

# ╔═╡ 3c506642-8fc0-4a25-adcf-24b243d35ed5
if trained && runFWI
	let
		dmp = sDamp; m = deepcopy(sRef); hist = Float64[]
		mask = [j > sg.pad ÷ 2 + 3 && j < SNZ - sg.pad && i > sg.pad && i < SNX - sg.pad for i in 1:SNX, j in 1:SNZ]
		srcL = [(k, a .* sWav) for (k, a) in sSrcD]
		Jm(mm) = 0.5 * sum(abs2, labForward(TimeSim(SRD, sg, sEnt, sNdof, mm, dmp; nt=SNT), srcL; rec=sRecD).traces .- mysteryData)
		for it in 1:nFWI
			S = TimeSim(SRD, sg, sEnt, sNdof, m, dmp; nt=SNT)
			f = labForward(S, srcL; rec=sRecD, store=true); res = f.traces .- mysteryData; J = 0.5 * sum(abs2, res); push!(hist, J)
			Λ = labAdjoint(S, k -> (v = zeros(sNdof); v[sRecD] .= res[:, k]; v))
			G = labGradient(S, m, f.U, Λ, ["μ"])["μ"] .* mask
			dir = -G ./ (maximum(abs, G) + eps()); α = 0.2
			while α > 1e-3
				mt = deepcopy(m); mt["μ"] .= max.(0.2, m["μ"] .+ α .* dir)
				Jm(mt) < J && (m = mt; break); α /= 2
			end
		end
		lo, hi = extrema(mysteryModel["μ"])
		p1 = heatmap(m["μ"]'; yflip=true, aspect_ratio=1, clims=(lo, hi), title="image FWI ($(nFWI) it.)")
		scatter!(p1, [sSrc[1]], [sSrc[2]]; m=:star5, ms=7, c=:deeppink, label=""); scatter!(p1, first.(sRecs), last.(sRecs); m=:utriangle, ms=3, c=:lightblue, label="")
		p2 = reveal ? heatmap(mysteryModel["μ"]'; yflip=true, aspect_ratio=1, clims=(lo, hi), title="vrai (révélé)") : plot(; title="vrai : cochez Révéler", axis=nothing, grid=false)
		plot(p1, p2; layout=(1, 2), size=(800, 280))
	end
else
	md"*(apprenez d'abord, puis cochez Lancer)*"
end

# ╔═╡ 0efdc75c-2552-4eda-a424-508a272b86df
md"""
**À faire** : (1) apprenez sans la famille « petit objet profond », puis tirez des mystères : que dit la distance au nuage quand le mystère en vient ? (2) changez les attributs : lesquels portent l'information ? (3) changez la proportion (enlevez une famille « non ») : comment bougent p et B ? (4) Comparez avec l'image FWI : l'image donne-t-elle une probabilité ? Quel est le rôle de la régularisation (le masque, le départ) dans ce qu'on « voit » ?

**Pour le compte rendu** : écrivez ce que vaut p(oui | d) et ce qu'il suppose (familles, attributs, classifieur) ; pourquoi le facteur de Bayes, et non p, est-il comparable d'une expérience à l'autre ? En quoi est-ce différent d'interpréter une image ?
"""

# ╔═╡ Cell order:
# ╠═252bac67-6600-4ccd-9cf4-10b062f2264b
# ╠═c52a7b65-23bb-40da-8b8a-3b02492afb45
# ╠═63514b7e-e756-4b67-9154-1d7ed19e9219
# ╠═697486f7-f00f-488b-9013-c20fd34191a7
# ╠═d96a81fd-8788-4618-a33c-10cd93940d84
# ╠═c90d54b8-15e7-4276-aa30-fe9b46d3a8e4
# ╠═b09d40a7-4671-429d-aa34-684f208f397e
# ╠═fd0d6b67-e335-4e4d-9868-bb0d6f08675d
# ╠═66b38731-ee49-4489-85ba-62c0664713af
# ╠═cad5bc35-32bd-423a-8ac9-a8f6c98182da
# ╠═e14ded00-d962-4be8-b2fe-7848d6cdc3e8
# ╠═55ddadd5-c13a-4e41-8fa0-911de0858ff0
# ╠═f06428d7-f79b-40d3-ac16-652abf3c6852
# ╠═3c506642-8fc0-4a25-adcf-24b243d35ed5
# ╠═0efdc75c-2552-4eda-a424-508a272b86df
