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

# ╔═╡ 61ac1f47-b24c-4ff9-84e8-d8adc0f11370
md"""
# 3 · Réciprocité
**flexOPT Lab — M2 Problème inverse · N. Fuji** · *Reciprocity for the three forms*

G(A, B) = G(B, A) ? On échange source et récepteur pour les trois formes des dérivées du matériau (div, expanded, frozen) d'une même EDP.

**Avant de commencer** : Julia ≥ 1.12 (1.13 conseillé) et Pluto (`] add Pluto`, puis `using Pluto; Pluto.run()`) ; ouvrez ce fichier depuis le dépôt flexOPT (`application/InverseLab/pluto/`). La première ouverture installe PlutoUI et Plots dans `plotenv/` à côté des notebooks et charge flexOPT (quelques minutes). Les recettes OPT sont lues dans `helpers/famousOperators/`, rien n'est recalculé. Les cellules lourdes ne tournent que si « Lancer » est coché.
"""

# ╔═╡ 90ec9b5f-fdab-4d62-ba30-70a372a7a195
begin
	# Pluto's own package manager is off here: these notebooks use flexOPT's environment (LabSetup.jl)
	import Pkg
	Pkg.activate(get(ENV, "FLEXOPT_DIR", normpath(joinpath(@__DIR__, "..", "..", ".."))); io=devnull)
	LAB_READY = include(joinpath(@__DIR__, "LabSetup.jl"))
end

# ╔═╡ de1adb28-5adb-404c-8f30-e63c39a42a54
begin
	LAB_READY
	TableOfContents(title="3 · Réciprocité")
end

# ╔═╡ 56817042-277d-4acb-94c7-b240790ffd67
md"""
## Choisir l'équation et la forme
| EDP | équation | variables |
|:--|:--|:--|
| SH | ρ ∂ₜ²u − ∇·(μ∇u) = f | ρ, μ |
| GPR | ε ∂ₜ²E + σ ∂ₜE − ∇·(ν∇E) = f | ε, σ, ν |
| diffusion | c ∂ₜu − ∇·(K∇u) = f | c, K |
| advdiff | ∂ₜC + v·∇C − ∇·(K∇C) = f | vx, vz, K |
| elastic | ρ ∂ₜ²u − ∇·(C:∇u) = F | ρ, λ, μ |
| helmholtz | ρω²u + ∇·(μ∇u) = f | ρ, μ, ω |
| static | −∇·(C:∇u) = F (InSAR) | λ, μ |

Forme des dérivées du matériau : **div** ∇·(μ∇u), **expanded** μ∇²u + ∇μ·∇u, **frozen** μ∇²u (celle du playground et du notebook Colab).
"""

# ╔═╡ 77595b43-fea8-428c-82ad-c80a956bddc9
md"""
EDP $(@bind pde Select(["SH", "GPR", "diffusion", "advdiff", "elastic", "helmholtz", "static"]))
 forme $(@bind form Select(["div", "expanded", "frozen"]))
 nx $(@bind nx Slider(50:10:140; default=80, show_value=true))
 nz $(@bind nz Slider(40:10:100; default=50, show_value=true))
 anomalie (disque) $(@bind withDisc CheckBox(default=true))
"""

# ╔═╡ 94657f73-6664-4c88-894b-9d4b480d3ab3
begin
	LAB_READY
	recipeName = "lab2D_$(pde)_$(form)_OPT3"
	recipe = famousOperator(recipeName)                  # stored recipe: nothing is rebuilt
	RD = recipeToDict(recipe, _famousParams(FAMOUS_OPERATOR_CATALOGUE[recipeName]...); name=recipeName)
	Markdown.parse("Recette **$(recipeName)** : coordonnées $(join(RD["coordinates"], ", ")), stencil $(join(RD["shape"], " × ")), Δ = $(RD["Δ"]), variables $(join(labVars(RD), ", ")), $(length(RD["lhs"])) coefficients non nuls.")
end

# ╔═╡ a2a34f3f-f25e-4f61-beb1-789083892e7d
md"""
## Simulation directe
Source ★ et ligne de récepteurs ▲. **Conditions aux limites, bord par bord** : u = 0 (bord fixe), surface libre (σ·n = 0, soit ∂u/∂n = 0, par un nœud fantôme miroir), ou absorbant (couche éponge de 15 mailles, dont l'amortissement est figé à partir du modèle homogène pour ne pas dépendre du modèle). La surface libre n'est proposée ici que pour les EDP à un champ (SH, GPR, diffusion, advdiff, helmholtz) : en élastique et en statique, σ·n = 0 mélange λ et μ, et flexOPT le fait avec ses nœuds fantômes (`src/cutCells/ghostBoundaries.jl`).

haut $(@bind bcTop Select([:fixed => "u = 0", :free => "surface libre", :absorbing => "absorbant"]; default=:fixed))
 bas $(@bind bcBottom Select([:fixed => "u = 0", :free => "surface libre", :absorbing => "absorbant"]; default=:absorbing))
 gauche $(@bind bcLeft Select([:fixed => "u = 0", :free => "surface libre", :absorbing => "absorbant"]; default=:absorbing))
 droite $(@bind bcRight Select([:fixed => "u = 0", :free => "surface libre", :absorbing => "absorbant"]; default=:absorbing))

source x $(@bind si Slider(5:5:135; default=20, show_value=true)) z $(@bind sj Slider(3:2:60; default=10, show_value=true))
 pas de temps $(@bind ntSel Slider(200:50:800; default=400, show_value=true))
 ω (Helmholtz) $(@bind ωSel Slider(0.2:0.05:1.2; default=0.6, show_value=true))
 $(@bind runSim CheckBox(default=true)) Lancer
"""

# ╔═╡ be314c64-5125-4801-93d4-ca25432a3267
begin
	LAB_READY
	g = LabGrid(nx, nz, 15, (top=bcTop, bottom=bcBottom, left=bcLeft, right=bcRight))
	mTrue = uniformModel(g, pde)
	withDisc && addDisc!(mTrue, g, LAB_DEFAULTS[pde].anom...)
	mRef = uniformModel(g, pde)
	entries, ndof = buildEntries(RD, g)
	src = (clamp(si, 3, nx - 2), clamp(sj, 3, nz - 2))
	recDepth = bcTop == :absorbing ? g.pad + 2 : 3                        # below the sponge if the top absorbs
	recs = [(i, recDepth) for i in g.pad+2:4:nx-g.pad-2]                  # a line of receivers near the top
	isTime = isTimeRecipe(RD)
	Markdown.parse("Grille $(nx) × $(nz), $(ndof) inconnues, $(length(entries)) coefficients ; $(isTime ? "domaine temporel" : pde == "static" ? "statique" : "fréquence ω = $(ωSel)") ; bords : haut $(g.bc.top), bas $(g.bc.bottom), gauche $(g.bc.left), droite $(g.bc.right).")
end

# ╔═╡ 50b20f04-6dbf-4567-a8f0-9a4474a730a1
begin
	runSim
	wav = pde in ("diffusion", "advdiff") ? labGaussPulse(ntSel, RD["Δ"][end], 4.0) : labRicker(ntSel, isTime ? RD["Δ"][end] : 1.0, 0.08)
	if isTime
		damp = LAB_DEFAULTS[pde].damped ? referenceDamping(RD, g, entries, ndof, mRef) : zeros(ndof)
		S = TimeSim(RD, g, entries, ndof, mTrue, damp; nt=ntSel)
		srcList = [(k, a .* wav) for (k, a) in sourceDofs(RD, g, src...)]
		recDofs = [receiverDof(RD, g, r...) for r in recs]
		fw = labForward(S, srcList; rec=recDofs, store=true)
		simInfo = "$(ntSel) pas, Δt = $(S.dt)"
	else
		scal = pde == "helmholtz" ? Dict("ω" => ωSel) : Dict{String,Float64}()
		fdamp = pde == "helmholtz" ? freqDamping(RD, g, entries, ndof, mRef, ωSel) : nothing
		K = freqMatrix(RD, g, entries, ndof, mTrue, scal; damp=fdamp)
		rhs = zeros(eltype(K), ndof)
		for (k, a) in sourceDofs(RD, g, src...; kind=(pde == "static" ? :expansion : :point)); rhs[k] += a; end
		uF = K \ rhs
		simInfo = "système creux résolu (LU)"
	end
	simInfo
end

# ╔═╡ 287eef0d-9ba3-446e-9341-673fbc2eb18f
md"instant affiché $(@bind snapFrac Slider(0.05:0.05:1.0; default=0.5, show_value=true))"

# ╔═╡ 083ccf38-63eb-4faf-a6d7-4998f27d4884
let
	runSim
	mv = LAB_DEFAULTS[pde].anom[1]
	pm = heatmap(mTrue[mv]'; yflip=true, aspect_ratio=1, c=:viridis, title="modèle $(mv)", colorbar=true)
	scatter!(pm, [src[1]], [src[2]]; m=:star5, ms=9, c=:deeppink, label="")
	scatter!(pm, first.(recs), last.(recs); m=:utriangle, ms=4, c=:lightblue, label="")
	if isTime
		n = clamp(round(Int, snapFrac * ntSel), 1, ntSel)
		f = reshape(fw.U[1:labNodes(g), n], nx, nz)'
		nFields(RD) == 2 && (f = reshape(fw.U[labNodes(g)+1:end, n], nx, nz)')
		a = maximum(abs, f) + eps()
		ps = heatmap(f; yflip=true, aspect_ratio=1, c=:balance, clims=(-0.3a, 0.3a), title="champ à t = $(round(n * S.dt; digits=1))")
		tr = fw.traces; sc = maximum(abs, tr) + eps(); t = (0:ntSel-1) .* S.dt
		pt = plot(; title="traces (gain commun)", xlabel="t", yticks=false, legend=false, size=(700, 300))
		for r in axes(tr, 1); plot!(pt, t, r .+ 1.6 .* tr[r, :] ./ sc; c=:black, lw=0.8); end
		plot(plot(pm, ps; layout=(1, 2), size=(900, 280)), pt; layout=(2, 1), size=(900, 600))
	else
		f = pde == "static" ? reshape(uF[labNodes(g)+1:end], nx, nz)' : real.(reshape(uF[1:labNodes(g)], nx, nz))'
		a = maximum(abs, f) + eps()
		ps = heatmap(f; yflip=true, aspect_ratio=1, c=:balance, clims=(-a, a), title=pde == "static" ? "u_z" : "Re u (ω = $(ωSel))")
		plot(pm, ps; layout=(1, 2), size=(900, 300))
	end
end

# ╔═╡ ad9c3c59-644a-4615-9beb-89745d376dce
md"""
## Réciprocité : G(A, B) contre G(B, A), pour les trois formes
A = la source ★, B = le premier récepteur ▲ (déplacez la source dans le disque pour voir la forme figée échouer). Avec une surface libre, la réciprocité tient tant que A et B ne sont pas sur le bord libre lui-même (la ligne du bord couple deux fois vers l'intérieur).

$(@bind runRec CheckBox(default=false)) Lancer
"""

# ╔═╡ 693268ac-7a63-4018-bda1-27913f3841da
if !runRec
	md"*(cochez Lancer)*"
else let
	A, B = src, recs[1]
	rows = []
	for fm in ("div", "expanded", "frozen")
		nm = "lab2D_$(pde)_$(fm)_OPT3"
		Df = recipeToDict(famousOperator(nm), _famousParams(FAMOUS_OPERATOR_CATALOGUE[nm]...); name=nm)
		ent, nd = buildEntries(Df, g)
		if isTimeRecipe(Df)
			dmp = LAB_DEFAULTS[pde].damped ? referenceDamping(Df, g, ent, nd, mRef) : zeros(nd)
			Sf = TimeSim(Df, g, ent, nd, mTrue, dmp; nt=ntSel)
			kA, kB = receiverDof(Df, g, A...), receiverDof(Df, g, B...)
			ab = labForward(Sf, [(kA, wav)]; rec=[kB]).traces[1, :]
			ba = labForward(Sf, [(kB, wav)]; rec=[kA]).traces[1, :]
		else
			sc = pde == "helmholtz" ? Dict("ω" => ωSel) : Dict{String,Float64}()
			Kf = freqMatrix(Df, g, ent, nd, mTrue, sc; damp=(pde == "helmholtz" ? freqDamping(Df, g, ent, nd, mRef, ωSel) : nothing))
			kA, kB = receiverDof(Df, g, A...), receiverDof(Df, g, B...)
			eA = zeros(eltype(Kf), nd); eA[kA] = 1; eB = zeros(eltype(Kf), nd); eB[kB] = 1
			ab = [(Kf \ eA)[kB]]; ba = [(Kf \ eB)[kA]]
		end
		rel = maximum(abs, ab .- ba) / (maximum(abs, ab) + eps())
		ratio = real(sum(ab .* conj.(ab)) / sum(ab .* conj.(ba)))
		push!(rows, (fm, rel, ratio))
	end
	mv = LAB_DEFAULTS[pde].anom[1]
	μA, μB = mTrue[mv][A...], mTrue[mv][B...]
	txt = "| forme | max\\|AB − BA\\| / max\\|AB\\| | G(A,B)/G(B,A) |\n|:--|--:|--:|\n" *
		join(["| $(r[1]) | $(@sprintf("%.2e", r[2])) | $(@sprintf("%.4f", r[3])) |" for r in rows], "\n") *
		"\n\n$(mv)(B)/$(mv)(A) = $(@sprintf("%.4f", μB / μA)) — à comparer avec le rapport de la forme figée."
	Markdown.parse(txt)
end end

# ╔═╡ 0ce13146-f6d8-45d8-a825-cfd394f65122
md"""
**Pour le compte rendu.** Expliquer les trois lignes. Montrer que ⟨μ∇²u, v⟩ pondéré par 1/μ est symétrique. Avec les recettes OPT, div et expanded donnent-elles la même chose ? (cf. poly, chapitre 6 : en forme faible, à l'intérieur, l'intégration par parties rend les deux écritures identiques.)
"""

# ╔═╡ Cell order:
# ╠═61ac1f47-b24c-4ff9-84e8-d8adc0f11370
# ╠═90ec9b5f-fdab-4d62-ba30-70a372a7a195
# ╠═de1adb28-5adb-404c-8f30-e63c39a42a54
# ╠═56817042-277d-4acb-94c7-b240790ffd67
# ╠═77595b43-fea8-428c-82ad-c80a956bddc9
# ╠═94657f73-6664-4c88-894b-9d4b480d3ab3
# ╠═a2a34f3f-f25e-4f61-beb1-789083892e7d
# ╠═be314c64-5125-4801-93d4-ca25432a3267
# ╠═50b20f04-6dbf-4567-a8f0-9a4474a730a1
# ╠═287eef0d-9ba3-446e-9341-673fbc2eb18f
# ╠═083ccf38-63eb-4faf-a6d7-4998f27d4884
# ╠═ad9c3c59-644a-4615-9beb-89745d376dce
# ╠═693268ac-7a63-4018-bda1-27913f3841da
# ╠═0ce13146-f6d8-45d8-a825-cfd394f65122
