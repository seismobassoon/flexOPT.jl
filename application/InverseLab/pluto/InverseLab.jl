### A Pluto.jl notebook ###
# v1.1.0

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

# ╔═╡ 7ddcc36d-0b29-4c44-8674-3d883925a7b3
md"""
# flexOPT Lab — version Pluto
**M2 Problème inverse, janvier 2027 · N. Fuji** — *Pluto version of the web lab, with the real OPT recipes of flexOPT.jl*

Le labo en ligne réimplémente les opérateurs en JavaScript. Ici, on utilise **les vraies recettes OPT de flexOPT** (`helpers/famousOperators.jl`, schéma OPT3), assemblées en matrices creuses. Mêmes tâches : simulation, réciprocité, noyau de Fréchet (adjoint contre Born), petite inversion.

*Here we use the actual OPT recipes of flexOPT, assembled as sparse matrices. Same tasks as the web lab.*

**Avant de commencer** : installer Julia ≥ 1.10 et Pluto (`] add Pluto`, puis `using Pluto; Pluto.run()`), et ouvrir ce fichier depuis le dépôt flexOPT (`application/InverseLab/pluto/InverseLab.jl`). La première ouverture installe PlutoUI et Plots dans un petit environnement à côté du notebook (quelques minutes) ; les recettes sont lues dans `helpers/famousOperators/`, rien n'est recalculé.

Les cellules qui calculent beaucoup ne se relancent que lorsque vous cochez « Lancer ». Les modifications de code sont les bienvenues : c'est le but.
"""

# ╔═╡ 6e2207f3-ede0-4109-b533-3666c2995e19
md"""
## 0 · Installation
Si le notebook n'est pas dans le dépôt flexOPT, mettez le chemin du dépôt ici (ou la variable d'environnement `FLEXOPT_DIR`).
"""

# ╔═╡ b50b6589-d58d-429c-a59f-1bff74b08983
FLEXOPT_DIR = get(ENV, "FLEXOPT_DIR", normpath(joinpath(@__DIR__, "..", "..", "..")))

# ╔═╡ 90f6cad5-3a9d-4604-b122-860faaa3f420
begin
	import Pkg
	# a small environment next to the notebook for the interface packages, stacked on top of flexOPT's
	local plotenv = joinpath(@__DIR__, "plotenv")
	Pkg.activate(plotenv)
	isfile(joinpath(plotenv, "Manifest.toml")) || Pkg.add(["PlutoUI", "Plots"])
	Pkg.instantiate()
	Pkg.activate(FLEXOPT_DIR)
	Pkg.instantiate()
	plotenv in LOAD_PATH || push!(LOAD_PATH, plotenv)
	ENV_READY = true
end

# ╔═╡ 6c50a57b-5c60-45d6-b2d6-fff4346f8cbe
begin
	ENV_READY
	using PlutoUI, Plots, SparseArrays, LinearAlgebra, Printf
	gr(); default(fontfamily="sans-serif", titlefontsize=10, guidefontsize=9, legendfontsize=8)
	PLOTS_READY = true
end

# ╔═╡ 3ce89b20-28c7-4028-839a-e89f8d5f3ab8
begin
	ENV_READY
	# exactly the preamble of dev/inverseLab_jan2027/run.jl
	include(joinpath(FLEXOPT_DIR, "dev", "common", "devBootstrap.jl"))
	!isdefined(@__MODULE__, :commonBatchs) && include(joinpath(FLEXOPT_DIR, "src", "commonBatchs.jl"))
	!isdefined(@__MODULE__, :backend) && include(joinpath(FLEXOPT_DIR, "src", "batchFiles", "batchGPU.jl"))
	!isdefined(@__MODULE__, :flexOPT) && include(joinpath(FLEXOPT_DIR, "src", "flexOPT.jl"))
	FLEXOPT_INCLUDED = true
end

# ╔═╡ e0e47cfb-a2e8-4e2b-90ba-8371469be590
begin
	FLEXOPT_INCLUDED
	using .commonBatchs, .flexOPT
	# the stored recipes were saved from scripts where these modules live in Main (Main.flexOPT…);
	# Pluto puts them in its workspace module, so JLD2 would not find their types: alias them in Main
	for n in (:commonBatchs, :flexOPT)
		isdefined(Main, n) || Core.eval(Main, :(const $n = $(getfield(@__MODULE__, n))))
	end
	flexOPT.set_default_form!(:weak)
	include(joinpath(FLEXOPT_DIR, "helpers", "labEquations.jl"))
	include(joinpath(FLEXOPT_DIR, "helpers", "famousOperators.jl"))
	include(joinpath(FLEXOPT_DIR, "helpers", "exportRecipeJSON.jl"))
	include(joinpath(@__DIR__, "InverseLabCore.jl"))
	LAB_READY = true
end

# ╔═╡ bad1ce1f-404f-42a3-a180-c71d03169590
md"""
## 1 · Choisir l'équation et la forme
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

# ╔═╡ dfa6c117-602e-462b-8b89-4fbf8fa8d55c
md"""
EDP $(@bind pde Select(["SH", "GPR", "diffusion", "advdiff", "elastic", "helmholtz", "static"]))
 forme $(@bind form Select(["div", "expanded", "frozen"]))
 nx $(@bind nx Slider(50:10:140; default=80, show_value=true))
 nz $(@bind nz Slider(40:10:100; default=50, show_value=true))
 anomalie (disque) $(@bind withDisc CheckBox(default=true))
"""

# ╔═╡ b99d3cc1-efa4-419e-8e63-cea3de984144
begin
	LAB_READY
	recipeName = "lab2D_$(pde)_$(form)_OPT3"
	recipe = famousOperator(recipeName)                  # stored recipe: nothing is rebuilt
	RD = recipeToDict(recipe, _famousParams(FAMOUS_OPERATOR_CATALOGUE[recipeName]...); name=recipeName)
	Markdown.parse("Recette **$(recipeName)** : coordonnées $(join(RD["coordinates"], ", ")), stencil $(join(RD["shape"], " × ")), Δ = $(RD["Δ"]), variables $(join(RD["vars"], ", ")), $(length(RD["lhs"])) coefficients non nuls.")
end

# ╔═╡ 4e8ee47d-a48e-4300-bda7-ea8d09bdc3ab
md"""
### Regarder le schéma lui-même
Poids du stencil (tranche de temps centrale) au nœud central, pour un matériau **linéaire** μ = 1 + 0.3 x : le poids vers la droite w(0, +x) et le poids retour w(+x, −x) diffèrent si l'opérateur n'est pas symétrique. *Look at the weights: symmetry is visible directly.*
"""

# ╔═╡ eb96edf5-825f-4571-8088-34ad4e5893b3
let
	vars = RD["vars"]; mvar = LAB_DEFAULTS[pde].anom[1]
	base = LAB_DEFAULTS[pde].base
	mat(r) = Dict(v => (o -> (v == mvar ? base[v] * (1 + 0.3 * (r[1] + o[1])) : get(base, v, 1.0))) for v in vars if v != "ω")
	scal = Dict("ω" => 0.6)
	w(r, o) = applyStencilDict(RD, 1; field=(f, q) -> (f == 1 && q[1:2] == o && (length(q) < 3 || q[3] == 0) ? 1.0 : 0.0), material=mat(r), scalars=scal)
	W = [w([0.0, 0.0], [Float64(i), Float64(j)]) for j in -1:1, i in -1:1]
	asym = abs(w([0.0, 0.0], [1.0, 0.0]) - w([1.0, 0.0], [-1.0, 0.0])) / abs(w([0.0, 0.0], [1.0, 0.0]))
	heatmap(-1:1, -1:1, W; yflip=true, c=:balance, clims=(-maximum(abs, W), maximum(abs, W)), aspect_ratio=1, size=(330, 300),
		title="poids (temps central) · asym. w(0,+x)/w(+x,−x) : $(round(asym; sigdigits=2))", xlabel="Δx", ylabel="Δz")
end

# ╔═╡ b71d0ddf-6120-481e-bfb2-0ecfa4af06ec
md"""
## 2 · Simulation directe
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

# ╔═╡ 0f5417b4-db80-4ce5-ba3f-f76463aac6fd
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

# ╔═╡ e18d1132-e3df-442d-ba6f-e95b51b8f700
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

# ╔═╡ 424060c6-e7c4-432b-a032-0400bdb3436b
md"instant affiché $(@bind snapFrac Slider(0.05:0.05:1.0; default=0.5, show_value=true))"

# ╔═╡ 73554a2b-3216-4a97-b64f-867274baec42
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

# ╔═╡ 76c9ebe6-53c4-46f3-ba20-8031b171f2d2
md"""
**À faire.** (0) Changer le bord du haut : u = 0, surface libre, absorbant. Que devient l'onde réfléchie, et son signe ? (1) Sans anomalie, puis avec : identifier arrivée directe, réfléchie, diffractée. (2) Changer la forme dans le modèle hétérogène : qu'est-ce qui change ? (3) Diffusion : pas de front d'onde, une longueur √(Kt). (4) Comparer avec le labo en ligne (mêmes équations, autre discrétisation) : où est la différence ?
"""

# ╔═╡ 3552c9ac-9a10-4c50-8e43-1358409ac945
md"""
## 3 · Réciprocité : G(A, B) contre G(B, A), pour les trois formes
A = la source ★, B = le premier récepteur ▲ (déplacez la source dans le disque pour voir la forme figée échouer). Avec une surface libre, la réciprocité tient tant que A et B ne sont pas sur le bord libre lui-même (la ligne du bord couple deux fois vers l'intérieur).

$(@bind runRec CheckBox(default=false)) Lancer
"""

# ╔═╡ 640d75ab-35e3-4b16-8928-67ce3a0a8d4f


# ╔═╡ cd079c2f-cd25-40c1-92cb-b13d534c5925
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

# ╔═╡ b3cacee1-6f89-4ae2-bc15-eb2658041947
md"""
**Pour le compte rendu.** Expliquer les trois lignes. Montrer que ⟨μ∇²u, v⟩ pondéré par 1/μ est symétrique. Avec les recettes OPT, div et expanded donnent-elles la même chose ? (cf. poly, chapitre 6 : en forme faible, à l'intérieur, l'intégration par parties rend les deux écritures identiques.)
"""

# ╔═╡ 7ccc26bf-e9d5-4eb2-92a5-debfeb21dc41
md"""
## 4 · Noyau de Fréchet : adjoint contre Born
J = ½ Σ_r Σ_t u_r(t)² sur tous les récepteurs. Gradient par l'adjoint (transposée exacte du système espace-temps, deux simulations), puis vérification par perturbation en un point q (différences finies, *Born test*).

point q : x $(@bind qi Slider(5:1:135; default=40, show_value=true)) z $(@bind qj Slider(3:1:95; default=25, show_value=true))
 $(@bind runKer CheckBox(default=false)) Lancer
"""

# ╔═╡ 99f34229-d164-470b-b5f1-df673a0b9772
begin
	runKer || (kernelOut = nothing)
	if runKer
		mvK = LAB_DEFAULTS[pde].anom[1]
		if isTime
			JK(tr) = 0.5 * sum(abs2, tr)
			gk(k) = (v = zeros(ndof); v[recDofs] .= fw.U[recDofs, k]; v)
			Λ = labAdjoint(S, gk)
			Gk = labGradient(S, mTrue, fw.U, Λ, [mvK])[mvK]
			jfun = mm -> JK(labForward(TimeSim(RD, g, entries, ndof, mm, damp; nt=ntSel), srcList; rec=recDofs).traces)
		else
			edge = Set(edgeRows(g, nFields(RD)))
			recF = [receiverDof(RD, g, r...) for r in recs]
			gvec = zeros(eltype(K), ndof); gvec[recF] .= -conj.(uF[recF])
			λF = transpose(K) \ gvec
			Gk = freqGradient(entries, edge, mTrue, scal, uF, λF, [mvK], g)[mvK]
			jfun = mm -> (u = freqMatrix(RD, g, entries, ndof, mm, scal; damp=fdamp) \ rhs; 0.5 * sum(abs2, u[recF]))
		end
		q = (clamp(qi, 2, nx - 1), clamp(qj, 2, nz - 1))
		h = 1e-4 * mTrue[mvK][q...]
		mp = deepcopy(mTrue); mp[mvK][q...] += h
		mmn = deepcopy(mTrue); mmn[mvK][q...] -= h
		fd = (jfun(mp) - jfun(mmn)) / (2h)
		kernelOut = (G=Gk, q=q, adj=Gk[q...], fd=fd, var=mvK)
	end
	kernelOut === nothing ? md"*(cochez Lancer)*" : Markdown.parse("Au point q = $(kernelOut.q) : adjoint = $(@sprintf("%.6e", kernelOut.adj)), différences finies = $(@sprintf("%.6e", kernelOut.fd)), **rapport = $(@sprintf("%.6f", kernelOut.adj / kernelOut.fd))**")
end

# ╔═╡ a3df9c37-9089-44cf-b57f-fa914595a165
if kernelOut === nothing
	md""
else let
	Gm = kernelOut.G'; a = maximum(abs, Gm) + eps()
	p = heatmap(Gm; yflip=true, aspect_ratio=1, c=:balance, clims=(-0.5a, 0.5a), title="∂J/∂$(kernelOut.var) (adjoint)", size=(700, 420))
	scatter!(p, [src[1]], [src[2]]; m=:star5, ms=9, c=:deeppink, label="")
	scatter!(p, first.(recs), last.(recs); m=:utriangle, ms=4, c=:lightblue, label="")
	scatter!(p, [kernelOut.q[1]], [kernelOut.q[2]]; m=:circle, ms=6, c=:yellow, label="q")
end end

# ╔═╡ 3a0ea8a8-0a2e-4a53-bbdf-1361354132da
md"""
**À faire.** Le rapport doit valoir 1 à ~10⁻⁶ près, pour toutes les EDP et toutes les formes : pourquoi aucune n'y échappe, même la forme figée et l'advection ? (indice : on transpose la matrice du schéma, on ne suppose aucune symétrie). Décrire la forme du noyau (zones de Fresnel, signes) et comparer ondes, diffusion, advection.
"""

# ╔═╡ b21b0352-4412-4a22-8177-436aecbb16b3
md"""
## 5 · Petite inversion de formes d'onde (SH, facultatif)
Trois tirs, récepteurs en surface, modèle de départ homogène, descente de gradient avec recherche linéaire. Données calculées avec la forme **div** (la vraie physique), inversion avec la forme choisie ci-dessus.

itérations $(@bind nIter Slider(1:1:12; default=5, show_value=true)) $(@bind runInv CheckBox(default=false)) Lancer
"""

# ╔═╡ 347d57ce-9200-4362-acdd-a82cbce0e3d7
if !runInv
	md"*(cochez Lancer ; uniquement pour l'EDP SH)*"
elseif pde != "SH"
	md"*Choisissez l'EDP SH pour cette partie.*"
else let
	nmD = "lab2D_SH_div_OPT3"
	Dd = recipeToDict(famousOperator(nmD), _famousParams(FAMOUS_OPERATOR_CATALOGUE[nmD]...); name=nmD)
	entD, _ = buildEntries(Dd, g)
	shots = [(round(Int, f * nx), recs[1][2] + 1) for f in (0.25, 0.5, 0.75)]
	rD = [receiverDof(RD, g, r...) for r in recs]
	dmp = referenceDamping(RD, g, entries, ndof, mRef)
	SD = TimeSim(Dd, g, entD, ndof, mTrue, referenceDamping(Dd, g, entD, ndof, mRef); nt=ntSel)
	obs = [labForward(SD, [(receiverDof(RD, g, s...), wav)]; rec=rD).traces for s in shots]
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
		α = 0.2; Jt = Inf
		while α > 1e-3
			mt = deepcopy(m); mt["μ"] .= max.(0.3, m["μ"] .+ α .* dir)
			Jt = Jmis(mt); Jt < J && (m = mt; break); α /= 2
		end
	end
	push!(hist, Jmis(m))
	lo, hi = extrema(mTrue["μ"])
	p1 = heatmap(mTrue["μ"]'; yflip=true, aspect_ratio=1, clims=(lo, hi), title="μ vrai")
	p2 = heatmap(m["μ"]'; yflip=true, aspect_ratio=1, clims=(lo, hi), title="μ retrouvé ($(nIter) it.)")
	p3 = plot(0:length(hist)-1, hist ./ hist[1]; yscale=:log10, marker=:circle, xlabel="itération", title="J/J₀", legend=false)
	plot(p1, p2, p3; layout=(1, 3), size=(1000, 280))
end end

# ╔═╡ a2825fdc-4bc9-4f20-8783-788ec522359e
md"""
## 6 · Mars, pour de vrai : bon courage !
Les données d'un **Mars caché** (un modèle qu'on ne peut pas révéler dans le labo en ligne), au format brut, comme on les reçoit :
* `waveforms/*.csv` : 8 enregistrements de la station InSight (composantes Z et H, 0,02–4 Hz, Δt = 0,1 s) — **aucun pointé** : c'est à vous ;
* `events.csv` : position, distance et profondeur de chaque événement ; **l'heure origine n'est pas donnée** ;
* `neutrinos.csv` : 10⁷ neutrinos atmosphériques vus par un détecteur parfait **fictif** au même endroit (νμ et νe, par direction et énergie), avec les comptes attendus sans oscillation ;
* `geodesy.csv` : masse et moment d'inertie.

Réels : la position d'InSight et les distances de S1222a, S1094b et S1000a. Fictifs ou simplifiés : le modèle, les sismogrammes synthétiques, le flux de neutrinos et le détecteur (voir la fiche « 7 · Mars » du labo en ligne, avec ses sources).

À vous d'écrire le problème direct (temps de trajet dans une planète sphérique en couches ; oscillations des neutrinos avec le module Neurthino de flexOPT, voir `application/Neutrino_Earth/README.md` ; masse et moment d'inertie), puis l'inversion. Le labo en ligne (tâche 8 · Mars) a la même physique : servez-vous-en pour vérifier votre code. **Bon courage !**
"""

# ╔═╡ cd0201d3-8666-4e81-b633-6b805933bb03
begin
	ENV_READY
	using ZipFile, DelimitedFiles, Downloads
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

# ╔═╡ 1795bea4-fcab-4f12-a32d-c969260b19ce
md"""
événement $(@bind marsEv Select(["cf", "s1222a", "s1094b", "s1000a", "q1", "i2", "q3", "i4"]; default="s1222a"))
 début (s) $(@bind marsT0 Slider(0:20:2400; default=0, show_value=true))
 durée (s) $(@bind marsW Slider(50:50:3000; default=1200, show_value=true))
"""

# ╔═╡ 06375abf-1bdf-4648-bd87-6fb9aa6be631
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

# ╔═╡ 0e19d3fd-0ea0-49ad-b239-46f21553aac4
let
	cz = sort(unique(Float64.(marsNu[:, 2]))); E = sort(unique(Float64.(marsNu[:, 4])))
	row(fl, c, e) = findfirst(k -> marsNu[k, 1] == fl && marsNu[k, 2] == c && marsNu[k, 4] == e, axes(marsNu, 1))
	ratio(fl) = [marsNu[row(fl, c, e), 6] / marsNu[row(fl, c, e), 7] for e in E, c in cz]
	hm(fl, ttl) = heatmap(cz .+ (cz[2] - cz[1]) / 2, 1:length(E), ratio(fl); c=:balance, clims=(0, 2), yticks=(1:length(E), string.(E)),
		xlabel="cos z (−1 : à travers le centre)", ylabel="E min (GeV)", title=ttl)
	plot(hm("numu", "νμ : comptes / sans oscillation"), hm("nue", "νe : comptes / sans oscillation"); layout=(1, 2), size=(900, 320))
end

# ╔═╡ 504ba281-52ff-4ca0-8d56-48ed16dcf609
md"""
**À faire, dans l'ordre que vous voulez.**
1. Pointer P, S et les autres phases que vous voyez (PP, SS, ScS…) ; pourquoi S − P, et pas P seul ?
2. Écrire T(Δ) pour une planète en couches (rais dans une sphère : p = r sin i / v) et ajuster un modèle 1D.
3. Calculer les comptes de neutrinos pour votre modèle (densité d'électrons ρ·Z/A le long de chaque corde) et les comparer aux données : que voient-ils vraiment ?
4. Imposer la masse et le moment d'inertie. Quels paramètres restent mal contraints ? Donnez des barres d'erreur.

Rendez votre modèle (profondeurs, V<sub>P</sub>, V<sub>S</sub>, ρ, Z/A) avec ses incertitudes : on le comparera au modèle caché.
"""

# ╔═╡ ff82d3fe-03d3-45f5-b2b4-3e866c397928
md"""
## Compte rendu (5 pages au plus)
1. Une figure de simulation commentée (arrivées identifiées).
2. Le tableau de réciprocité et son explication, avec la démonstration pour la forme figée.
3. Un noyau de Fréchet, le rapport adjoint/Born, et la dérivation de δG (approximation de Born, réciprocité).
4. Pour les plus motivés : la petite inversion, et l'effet d'inverser avec la forme figée des données produites par la forme div (erreur de théorie).
5. Pour les très motivés : le Mars caché de la partie 6, avec votre modèle et ses incertitudes.

*Le code est à vous : `InverseLabCore.jl` est court ; changez la source, le misfit, ajoutez une régularisation.*
"""

# ╔═╡ Cell order:
# ╟─7ddcc36d-0b29-4c44-8674-3d883925a7b3
# ╟─6e2207f3-ede0-4109-b533-3666c2995e19
# ╠═b50b6589-d58d-429c-a59f-1bff74b08983
# ╠═90f6cad5-3a9d-4604-b122-860faaa3f420
# ╠═6c50a57b-5c60-45d6-b2d6-fff4346f8cbe
# ╠═3ce89b20-28c7-4028-839a-e89f8d5f3ab8
# ╠═e0e47cfb-a2e8-4e2b-90ba-8371469be590
# ╟─bad1ce1f-404f-42a3-a180-c71d03169590
# ╟─dfa6c117-602e-462b-8b89-4fbf8fa8d55c
# ╠═b99d3cc1-efa4-419e-8e63-cea3de984144
# ╟─4e8ee47d-a48e-4300-bda7-ea8d09bdc3ab
# ╠═eb96edf5-825f-4571-8088-34ad4e5893b3
# ╟─b71d0ddf-6120-481e-bfb2-0ecfa4af06ec
# ╠═0f5417b4-db80-4ce5-ba3f-f76463aac6fd
# ╠═e18d1132-e3df-442d-ba6f-e95b51b8f700
# ╟─424060c6-e7c4-432b-a032-0400bdb3436b
# ╠═73554a2b-3216-4a97-b64f-867274baec42
# ╟─76c9ebe6-53c4-46f3-ba20-8031b171f2d2
# ╟─3552c9ac-9a10-4c50-8e43-1358409ac945
# ╠═640d75ab-35e3-4b16-8928-67ce3a0a8d4f
# ╠═cd079c2f-cd25-40c1-92cb-b13d534c5925
# ╟─b3cacee1-6f89-4ae2-bc15-eb2658041947
# ╟─7ccc26bf-e9d5-4eb2-92a5-debfeb21dc41
# ╠═99f34229-d164-470b-b5f1-df673a0b9772
# ╠═a3df9c37-9089-44cf-b57f-fa914595a165
# ╟─3a0ea8a8-0a2e-4a53-bbdf-1361354132da
# ╟─b21b0352-4412-4a22-8177-436aecbb16b3
# ╠═347d57ce-9200-4362-acdd-a82cbce0e3d7
# ╟─a2825fdc-4bc9-4f20-8783-788ec522359e
# ╠═cd0201d3-8666-4e81-b633-6b805933bb03
# ╟─1795bea4-fcab-4f12-a32d-c969260b19ce
# ╠═06375abf-1bdf-4648-bd87-6fb9aa6be631
# ╠═0e19d3fd-0ea0-49ad-b239-46f21553aac4
# ╟─504ba281-52ff-4ca0-8d56-48ed16dcf609
# ╟─ff82d3fe-03d3-45f5-b2b4-3e866c397928
