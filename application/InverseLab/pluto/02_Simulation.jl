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

# ╔═╡ 5d33e701-b6a2-4be0-a1fc-efd0c682700e
md"""
# 2 · Simulation
**flexOPT Lab — M2 Problème inverse · N. Fuji** · *Forward simulation with the real OPT recipes*

On simule les équations du labo en ligne avec **les vraies recettes OPT de flexOPT** (`helpers/famousOperators.jl`, schéma OPT3), assemblées en matrices creuses par `InverseLabCore.jl`. Sept EDP, trois formes des dérivées du matériau, des conditions aux limites bord par bord.

**Avant de commencer** : Julia ≥ 1.12 (1.13 conseillé) et Pluto (`] add Pluto`, puis `using Pluto; Pluto.run()`) ; ouvrez ce fichier depuis le dépôt flexOPT (`application/InverseLab/pluto/`). La première ouverture installe PlutoUI et Plots dans `plotenv/` à côté des notebooks et charge flexOPT (quelques minutes). Les recettes OPT sont lues dans `helpers/famousOperators/`, rien n'est recalculé. Les cellules lourdes ne tournent que si « Lancer » est coché.
"""

# ╔═╡ 261fdd8d-62fb-4d6b-a76f-6889d67e3ab8
begin
	# Pluto's own package manager is off here: these notebooks use flexOPT's environment (LabSetup.jl)
	import Pkg
	Pkg.activate(get(ENV, "FLEXOPT_DIR", normpath(joinpath(@__DIR__, "..", "..", ".."))); io=devnull)
	LAB_READY = include(joinpath(@__DIR__, "LabSetup.jl"))
end

# ╔═╡ 8628a06a-e7e2-4573-9522-28eec2629c69
begin
	LAB_READY
	TableOfContents(title="2 · Simulation")
end

# ╔═╡ 2e10d573-44fd-414c-be6a-94d5b6d9acd1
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

# ╔═╡ e8a1ac2b-7104-4af0-90cf-a5401fbc23ce
md"""
EDP $(@bind pde Select(["SH", "GPR", "diffusion", "advdiff", "elastic", "helmholtz", "static"]))
 forme $(@bind form Select(["div", "expanded", "frozen"]))
 nx $(@bind nx Slider(50:10:140; default=80, show_value=true))
 nz $(@bind nz Slider(40:10:100; default=50, show_value=true))
 anomalie (disque) $(@bind withDisc CheckBox(default=true))
"""

# ╔═╡ 2bda075d-1c0f-4d7e-aaf5-342bcddad231
begin
	LAB_READY
	recipeName = "lab2D_$(pde)_$(form)_OPT3"
	recipe = famousOperator(recipeName)                  # stored recipe: nothing is rebuilt
	RD = recipeToDict(recipe, _famousParams(FAMOUS_OPERATOR_CATALOGUE[recipeName]...); name=recipeName)
	Markdown.parse("Recette **$(recipeName)** : coordonnées $(join(RD["coordinates"], ", ")), stencil $(join(RD["shape"], " × ")), Δ = $(RD["Δ"]), variables $(join(labVars(RD), ", ")), $(length(RD["lhs"])) coefficients non nuls.")
end

# ╔═╡ 778e35f4-75d7-42a7-a81c-6959f1d3ab92
md"""
### Regarder le schéma lui-même
Poids du stencil (tranche de temps centrale) au nœud central, pour un matériau **linéaire** μ = 1 + 0.3 x : le poids vers la droite w(0, +x) et le poids retour w(+x, −x) diffèrent si l'opérateur n'est pas symétrique. *Look at the weights: symmetry is visible directly.*
"""

# ╔═╡ 3a72332b-f646-44c5-8e23-881d3bb901f0
let
	vars = labVars(RD); mvar = LAB_DEFAULTS[pde].anom[1]
	base = LAB_DEFAULTS[pde].base
	mat(r) = Dict(v => (o -> (v == mvar ? base[v] * (1 + 0.3 * (r[1] + o[1])) : get(base, v, 1.0))) for v in vars if v != "ω")
	scal = Dict("ω" => 0.6)
	w(r, o) = applyStencilDict(RD, 1; field=(f, q) -> (f == 1 && q[1:2] == o && (length(q) < 3 || q[3] == 0) ? 1.0 : 0.0), material=mat(r), scalars=scal)
	W = [w([0.0, 0.0], [Float64(i), Float64(j)]) for j in -1:1, i in -1:1]
	asym = abs(w([0.0, 0.0], [1.0, 0.0]) - w([1.0, 0.0], [-1.0, 0.0])) / abs(w([0.0, 0.0], [1.0, 0.0]))
	heatmap(-1:1, -1:1, W; yflip=true, c=:balance, clims=(-maximum(abs, W), maximum(abs, W)), aspect_ratio=1, size=(330, 300),
		title="poids (temps central) · asym. w(0,+x)/w(+x,−x) : $(round(asym; sigdigits=2))", xlabel="Δx", ylabel="Δz")
end

# ╔═╡ 15515459-b07d-4d5c-a4ba-3898e23403db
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

# ╔═╡ f3d140b5-d1f8-42bf-b05d-6788ee0d2244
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

# ╔═╡ 32969a56-7a03-4dfa-98e1-c022b49dbb83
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

# ╔═╡ e3fa75ae-6c35-48ea-8282-a8ec0026c8ce
md"instant affiché $(@bind snapFrac Slider(0.05:0.05:1.0; default=0.5, show_value=true))"

# ╔═╡ 3d65a1bc-c3e7-4eca-927f-612e4ba6a45d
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

# ╔═╡ ba92b8f6-f486-4ab8-a7a3-3c5fc46312d9
md"""
**À faire.** (0) Changer le bord du haut : u = 0, surface libre, absorbant. Que devient l'onde réfléchie, et son signe ? (1) Sans anomalie, puis avec : identifier arrivée directe, réfléchie, diffractée. (2) Changer la forme dans le modèle hétérogène : qu'est-ce qui change ? (3) Diffusion : pas de front d'onde, une longueur √(Kt). (4) Comparer avec le labo en ligne (mêmes équations, autre discrétisation) : où est la différence ?
"""

# ╔═╡ d8969db8-b664-4c36-becd-ae49f6f9fa7a
md"""
**Pour le compte rendu** : une figure de simulation commentée (arrivées directe, réfléchie, diffractée identifiées), et l'effet du bord du haut.
Pour écrire **votre propre équation** et la simuler de la même façon, voir le notebook `10_MonEquation.jl`.
"""

# ╔═╡ Cell order:
# ╠═5d33e701-b6a2-4be0-a1fc-efd0c682700e
# ╠═261fdd8d-62fb-4d6b-a76f-6889d67e3ab8
# ╠═8628a06a-e7e2-4573-9522-28eec2629c69
# ╠═2e10d573-44fd-414c-be6a-94d5b6d9acd1
# ╠═e8a1ac2b-7104-4af0-90cf-a5401fbc23ce
# ╠═2bda075d-1c0f-4d7e-aaf5-342bcddad231
# ╠═778e35f4-75d7-42a7-a81c-6959f1d3ab92
# ╠═3a72332b-f646-44c5-8e23-881d3bb901f0
# ╠═15515459-b07d-4d5c-a4ba-3898e23403db
# ╠═f3d140b5-d1f8-42bf-b05d-6788ee0d2244
# ╠═32969a56-7a03-4dfa-98e1-c022b49dbb83
# ╠═e3fa75ae-6c35-48ea-8282-a8ec0026c8ce
# ╠═3d65a1bc-c3e7-4eca-927f-612e4ba6a45d
# ╠═ba92b8f6-f486-4ab8-a7a3-3c5fc46312d9
# ╠═d8969db8-b664-4c36-becd-ae49f6f9fa7a
