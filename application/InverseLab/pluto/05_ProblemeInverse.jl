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

# ╔═╡ 5c8ff1ca-529b-4586-b648-6a1f4c05ca00
md"""
# 5 · Problème inverse
**flexOPT Lab — M2 Problème inverse · N. Fuji** · *A small full-waveform inversion (SH)*

Trois tirs, récepteurs en surface, modèle de départ homogène, descente de gradient avec recherche linéaire ; le gradient est l'adjoint exact du schéma OPT.

**Avant de commencer** : Julia ≥ 1.12 (1.13 conseillé) et Pluto (`] add Pluto`, puis `using Pluto; Pluto.run()`) ; ouvrez ce fichier depuis le dépôt flexOPT (`application/InverseLab/pluto/`). La première ouverture installe PlutoUI et Plots dans `plotenv/` à côté des notebooks et charge flexOPT (quelques minutes). Les recettes OPT sont lues dans `helpers/famousOperators/`, rien n'est recalculé. Les cellules lourdes ne tournent que si « Lancer » est coché.
"""

# ╔═╡ 1e198918-c3d9-476c-935b-cebed429f929
begin
	# Pluto's own package manager is off here: these notebooks use flexOPT's environment (LabSetup.jl)
	import Pkg
	Pkg.activate(get(ENV, "FLEXOPT_DIR", normpath(joinpath(@__DIR__, "..", "..", ".."))); io=devnull)
	LAB_READY = include(joinpath(@__DIR__, "LabSetup.jl"))
end

# ╔═╡ d5790fe1-2d10-4dac-90b0-17e00239bf9d
begin
	LAB_READY
	TableOfContents(title="5 · Problème inverse")
end

# ╔═╡ 68c0c99e-6925-46c5-b294-84c8739ade50
md"""
## L'équation : SH, ρ ∂ₜ²u − ∇·(μ∇u) = f
Les données sont toujours calculées avec la forme **div** (la vraie physique) ; vous choisissez la forme utilisée pour **inverser**.

forme de l'inversion $(@bind form Select(["div", "expanded", "frozen"]))
 nx $(@bind nx Slider(50:10:120; default=70, show_value=true))
 nz $(@bind nz Slider(40:10:80; default=50, show_value=true))
"""

# ╔═╡ 650cedcb-89f3-435e-b4a2-132a3204cdcc
begin
	LAB_READY
	pde = "SH"; withDisc = true
	RD = labRecipe("SH", form)
	md"Recette d'inversion **lab2D_SH_$(form)_OPT3**."
end

# ╔═╡ 9e8b4534-c212-4133-b463-73d3f01d00a5
md"""
source x $(@bind si Slider(5:5:115; default=20, show_value=true)) z $(@bind sj Slider(3:2:60; default=10, show_value=true))
 pas de temps $(@bind ntSel Slider(200:50:600; default=350, show_value=true))
"""

# ╔═╡ 47d7dcfc-5f63-4581-aca6-407bc3f4c73e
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

# ╔═╡ ec9f3f6a-f219-4856-9f3a-5ba85b2da2d9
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

# ╔═╡ 898af89f-7bfb-4f2c-9506-f900c03a9cc9
md"""
## Inverser
itérations $(@bind nIter Slider(1:1:15; default=6, show_value=true)) bruit $(@bind noise Select([0.0 => "0 %", 0.05 => "5 %", 0.15 => "15 %"])) $(@bind runInv CheckBox(default=false)) Lancer
"""

# ╔═╡ 2f287440-5961-492a-8e44-e25b214fd6a5
if !runInv
	md"*(cochez Lancer)*"
else let
	mT = uniformModel(g, "SH"); addDisc!(mT, g, LAB_DEFAULTS["SH"].anom...)
	res = fwiSH(mT, nIter; noise)
	lo, hi = extrema(mT["μ"])
	p1 = heatmap(mT["μ"]'; yflip=true, aspect_ratio=1, clims=(lo, hi), title="μ vrai")
	scatter!(p1, first.(res.shots), last.(res.shots); m=:star5, ms=7, c=:deeppink, label="")
	scatter!(p1, first.(recs), last.(recs); m=:utriangle, ms=3, c=:lightblue, label="")
	p2 = heatmap(res.m["μ"]'; yflip=true, aspect_ratio=1, clims=(lo, hi), title="μ retrouvé ($(length(res.hist) - 1) it.)")
	p3 = plot(0:length(res.hist)-1, res.hist ./ res.hist[1]; yscale=:log10, marker=:circle, xlabel="itération", title="J/J₀", legend=false)
	plot(p1, p2, p3; layout=(1, 3), size=(1000, 280))
end end

# ╔═╡ 11a04d52-9d94-417b-aeb1-d711e9939d9a
md"""
**À faire** : (1) réglages par défaut : décrire le modèle retrouvé et la décroissance de J. (2) bruit 0 %, 5 %, 15 % et nombre d'itérations : où s'arrêter ? (3) inverser avec la forme **frozen** des données produites par la forme div : c'est une erreur de théorie, que le bruit ne peut pas expliquer. (4) Valider par le test en damier (notebook 6).

**Pour le compte rendu** : écrivez le misfit, son gradient et l'algorithme ; combien de simulations coûte une itération ? Rôle du masque et de la recherche linéaire. Le code est à vous : changez le misfit, ajoutez une régularisation.
"""

# ╔═╡ Cell order:
# ╠═5c8ff1ca-529b-4586-b648-6a1f4c05ca00
# ╠═1e198918-c3d9-476c-935b-cebed429f929
# ╠═d5790fe1-2d10-4dac-90b0-17e00239bf9d
# ╠═68c0c99e-6925-46c5-b294-84c8739ade50
# ╠═650cedcb-89f3-435e-b4a2-132a3204cdcc
# ╠═9e8b4534-c212-4133-b463-73d3f01d00a5
# ╠═47d7dcfc-5f63-4581-aca6-407bc3f4c73e
# ╠═ec9f3f6a-f219-4856-9f3a-5ba85b2da2d9
# ╠═898af89f-7bfb-4f2c-9506-f900c03a9cc9
# ╠═2f287440-5961-492a-8e44-e25b214fd6a5
# ╠═11a04d52-9d94-417b-aeb1-d711e9939d9a
