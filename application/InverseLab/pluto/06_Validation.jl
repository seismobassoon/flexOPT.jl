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

# ╔═╡ ed74b989-f155-4f2d-8736-aa31fcd87a88
md"""
# 6 · Validation : le test en damier
**flexOPT Lab — M2 Problème inverse · N. Fuji** · *Checkerboard test*

Même acquisition, même algorithme, même bruit, mais un modèle vrai fait de cases. Là où les cases sont retrouvées, le problème est bien posé ; ailleurs, l'image montre l'empreinte de l'acquisition. C'est une sonde de la matrice de résolution 𝐑 = 𝐆⁻ᵍ𝐆.

**Avant de commencer** : Julia ≥ 1.12 (1.13 conseillé) et Pluto (`] add Pluto`, puis `using Pluto; Pluto.run()`) ; ouvrez ce fichier depuis le dépôt flexOPT (`application/InverseLab/pluto/`). La première ouverture installe PlutoUI et Plots dans `plotenv/` à côté des notebooks et charge flexOPT (quelques minutes). Les recettes OPT sont lues dans `helpers/famousOperators/`, rien n'est recalculé. Les cellules lourdes ne tournent que si « Lancer » est coché.
"""

# ╔═╡ de7e9834-ed5e-4885-af0e-a281fab02dd8
begin
	# Pluto's own package manager is off here: these notebooks use flexOPT's environment (LabSetup.jl)
	import Pkg
	Pkg.activate(get(ENV, "FLEXOPT_DIR", normpath(joinpath(@__DIR__, "..", "..", ".."))); io=devnull)
	LAB_READY = include(joinpath(@__DIR__, "LabSetup.jl"))
end

# ╔═╡ 3046378b-6682-4a13-9cbb-a0c4893317c8
begin
	LAB_READY
	TableOfContents(title="6 · Validation")
end

# ╔═╡ 89f31033-66e2-4f71-922c-9a25626d92a2
md"""
## L'équation : SH, ρ ∂ₜ²u − ∇·(μ∇u) = f
Les données sont toujours calculées avec la forme **div** (la vraie physique) ; vous choisissez la forme utilisée pour **inverser**.

forme de l'inversion $(@bind form Select(["div", "expanded", "frozen"]))
 nx $(@bind nx Slider(50:10:120; default=70, show_value=true))
 nz $(@bind nz Slider(40:10:80; default=50, show_value=true))
"""

# ╔═╡ 27840218-9740-47c3-ba69-a77886c10ffd
begin
	LAB_READY
	pde = "SH"; withDisc = true
	RD = labRecipe("SH", form)
	md"Recette d'inversion **lab2D_SH_$(form)_OPT3**."
end

# ╔═╡ ae23e6b8-1132-47f4-b3d0-7ca1d76eb235
md"""
source x $(@bind si Slider(5:5:115; default=20, show_value=true)) z $(@bind sj Slider(3:2:60; default=10, show_value=true))
 pas de temps $(@bind ntSel Slider(200:50:600; default=350, show_value=true))
"""

# ╔═╡ 3bd56776-8378-41d5-9cd6-0b4fb58cf851
begin
	LAB_READY
	g = LabGrid(nx, nz, 15)
	mRef = uniformModel(g, "SH")
	entries, ndof = buildEntries(RD, g)
	src = (clamp(si, 3, nx - 2), clamp(sj, 3, nz - 2))
	recs = [(i, g.pad + 2) for i in g.pad+2:3:nx-g.pad-2]
	wav = labRicker(ntSel, RD["Δ"][end], 0.08)
	Markdown.parse("Grille $(nx) × $(nz), $(ndof) inconnues ; $(length(recs)) récepteurs ; 3 tirs.")
end

# ╔═╡ c6be8d87-8388-4733-ba2c-b073f2e38aac
begin
	"""
	    fwiSH(mT, nIter; noise=0.0, seed=1)

	Données synthétiques (forme div, modèle vrai `mT`, bruit relatif `noise`), inversion de μ par
	descente de gradient (gradient adjoint exact, recherche linéaire par moitiés), modèle de départ homogène.
	"""
	function fwiSH(mT, nIter; noise=0.0, seed=1)
		Dd = labRecipe("SH", "div"); entD, _ = buildEntries(Dd, g)
		shots = [(round(Int, f * nx), recs[1][2] + 1) for f in (0.25, 0.5, 0.75)]
		rD = [receiverDof(RD, g, r...) for r in recs]
		dmp = referenceDamping(RD, g, entries, ndof, mRef)
		SD = TimeSim(Dd, g, entD, ndof, mT, referenceDamping(Dd, g, entD, ndof, mRef); nt=ntSel)
		obs = [labForward(SD, [(receiverDof(RD, g, s...), wav)]; rec=rD).traces for s in shots]
		rng = MersenneTwister(seed); amp = maximum(maximum(abs, o) for o in obs)
		obs = [o .+ noise * amp .* randn(rng, size(o)) for o in obs]
		function misfitGrad(m)
			Sx = TimeSim(RD, g, entries, ndof, m, dmp; nt=ntSel)
			J = 0.0; G = zeros(nx, nz)
			for (s, d) in zip(shots, obs)
				f = labForward(Sx, [(receiverDof(RD, g, s...), wav)]; rec=rD, store=true)
				res = f.traces .- d; J += 0.5 * sum(abs2, res)
				Λ = labAdjoint(Sx, k -> (v = zeros(ndof); v[rD] .= res[:, k]; v))
				G .+= labGradient(Sx, m, f.U, Λ, ["μ"])["μ"]
			end
			J, G
		end
		Jmis(m) = sum(0.5 * sum(abs2, labForward(TimeSim(RD, g, entries, ndof, m, dmp; nt=ntSel), [(receiverDof(RD, g, s...), wav)]; rec=rD).traces .- d) for (s, d) in zip(shots, obs))
		m = deepcopy(mRef); hist = Float64[]
		mask = [j > 5 && j < nz - 15 && i > 15 && i < nx - 15 for i in 1:nx, j in 1:nz]
		for it in 1:nIter
			J, G = misfitGrad(m); push!(hist, J)
			G .*= mask
			dir = -G ./ (maximum(abs, G) + eps())
			α = 0.2
			while α > 1e-3
				mt = deepcopy(m); mt["μ"] .= max.(0.3, m["μ"] .+ α .* dir)
				Jmis(mt) < J && (m = mt; break); α /= 2
			end
		end
		push!(hist, Jmis(m))
		(m=m, hist=hist, shots=shots)
	end
end

# ╔═╡ db32fd24-7c96-4228-8dcb-49a9313677e7
md"""
## Le damier
taille des cases (mailles) $(@bind cell Select([12, 6, 18])) contraste $(@bind contrast Slider(0.05:0.05:0.4; default=0.2, show_value=true))
 itérations $(@bind nIter Slider(1:1:15; default=6, show_value=true)) bruit $(@bind noise Select([0.0 => "0 %", 0.05 => "5 %", 0.15 => "15 %"])) $(@bind runChk CheckBox(default=false)) Lancer
"""

# ╔═╡ 68be894e-a0ca-440d-968c-2bf0e00b76a6
if !runChk
	md"*(cochez Lancer)*"
else let
	mT = uniformModel(g, "SH")
	for j in g.pad÷3:nz-g.pad, i in g.pad:nx-g.pad
		mT["μ"][i, j] *= 1 + contrast * (isodd(fld(i, cell) + fld(j, cell)) ? 1 : -1)
	end
	res = fwiSH(mT, nIter; noise)
	lo, hi = extrema(mT["μ"])
	p1 = heatmap(mT["μ"]'; yflip=true, aspect_ratio=1, clims=(lo, hi), title="μ vrai")
	scatter!(p1, first.(res.shots), last.(res.shots); m=:star5, ms=7, c=:deeppink, label="")
	scatter!(p1, first.(recs), last.(recs); m=:utriangle, ms=3, c=:lightblue, label="")
	p2 = heatmap(res.m["μ"]'; yflip=true, aspect_ratio=1, clims=(lo, hi), title="μ retrouvé ($(length(res.hist) - 1) it.)")
	p3 = plot(0:length(res.hist)-1, res.hist ./ res.hist[1]; yscale=:log10, marker=:circle, xlabel="itération", title="J/J₀", legend=false)
	plot(p1, p2, p3; layout=(1, 3), size=(1000, 280))
end end

# ╔═╡ f431ce80-40dc-464d-a5b1-e12e6095aae8
md"""
**À faire** : cases de 12, puis 6, puis 18 mailles ; augmenter le bruit ; comparer avec l'inversion du vrai modèle (notebook 5).

**Pour le compte rendu** : quelle taille de case est résolue, et où ? Reliez-la à la longueur d'onde et à la géométrie. Un damier bien retrouvé garantit-il que l'anomalie du notebook 5 est vraie ? (limites du test)
"""

# ╔═╡ Cell order:
# ╠═ed74b989-f155-4f2d-8736-aa31fcd87a88
# ╠═de7e9834-ed5e-4885-af0e-a281fab02dd8
# ╠═3046378b-6682-4a13-9cbb-a0c4893317c8
# ╠═89f31033-66e2-4f71-922c-9a25626d92a2
# ╠═27840218-9740-47c3-ba69-a77886c10ffd
# ╠═ae23e6b8-1132-47f4-b3d0-7ca1d76eb235
# ╠═3bd56776-8378-41d5-9cd6-0b4fb58cf851
# ╠═c6be8d87-8388-4733-ba2c-b073f2e38aac
# ╠═db32fd24-7c96-4228-8dcb-49a9313677e7
# ╠═68be894e-a0ca-440d-968c-2bf0e00b76a6
# ╠═f431ce80-40dc-464d-a5b1-e12e6095aae8
