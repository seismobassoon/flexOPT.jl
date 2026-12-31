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

# ╔═╡ f5575a37-b5d7-4afb-99e1-80c503a8885d
md"""
# 4 · Noyau de Fréchet
**flexOPT Lab — M2 Problème inverse · N. Fuji** · *Fréchet kernel: adjoint against Born*

Le gradient d'un misfit par l'état adjoint (transposée exacte du système espace-temps, deux simulations), vérifié par différences finies en un point.

**Avant de commencer** : Julia ≥ 1.12 (1.13 conseillé) et Pluto (`] add Pluto`, puis `using Pluto; Pluto.run()`) ; ouvrez ce fichier depuis le dépôt flexOPT (`application/InverseLab/pluto/`). La première ouverture installe PlutoUI et Plots dans `plotenv/` à côté des notebooks et charge flexOPT (quelques minutes). Les recettes OPT sont lues dans `helpers/famousOperators/`, rien n'est recalculé. Les cellules lourdes ne tournent que si « Lancer » est coché.
"""

# ╔═╡ d992c1d8-8052-4857-91a0-326ab51dbab0
begin
	# Pluto's own package manager is off here: these notebooks use flexOPT's environment (LabSetup.jl)
	import Pkg
	Pkg.activate(get(ENV, "FLEXOPT_DIR", normpath(joinpath(@__DIR__, "..", "..", ".."))); io=devnull)
	LAB_READY = include(joinpath(@__DIR__, "LabSetup.jl"))
end

# ╔═╡ 7813c81a-6b96-4f5c-8d0e-5c1a56c532ba
begin
	LAB_READY
	TableOfContents(title="4 · Noyau de Fréchet")
end

# ╔═╡ 69c2d9b7-1f25-4e49-8a5b-24845c3f1a3f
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

# ╔═╡ fc4dd984-b18d-430f-9445-1dbaa5ae5d05
md"""
EDP $(@bind pde Select(["SH", "GPR", "diffusion", "advdiff", "elastic", "helmholtz", "static"]))
 forme $(@bind form Select(["div", "expanded", "frozen"]))
 nx $(@bind nx Slider(50:10:140; default=80, show_value=true))
 nz $(@bind nz Slider(40:10:100; default=50, show_value=true))
 anomalie (disque) $(@bind withDisc CheckBox(default=true))
"""

# ╔═╡ fa320670-6842-4ab3-9f79-30d9250ee8c2
begin
	LAB_READY
	recipeName = "lab2D_$(pde)_$(form)_OPT3"
	recipe = famousOperator(recipeName)                  # stored recipe: nothing is rebuilt
	RD = recipeToDict(recipe, _famousParams(FAMOUS_OPERATOR_CATALOGUE[recipeName]...); name=recipeName)
	Markdown.parse("Recette **$(recipeName)** : coordonnées $(join(RD["coordinates"], ", ")), stencil $(join(RD["shape"], " × ")), Δ = $(RD["Δ"]), variables $(join(labVars(RD), ", ")), $(length(RD["lhs"])) coefficients non nuls.")
end

# ╔═╡ e955f895-83c5-4256-8867-148726302b4d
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

# ╔═╡ d82fba77-8772-41b7-aee0-7412e3a4c339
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

# ╔═╡ 48663b5c-0d8f-41dd-9ca0-abff2c641134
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

# ╔═╡ 2722fce3-57dd-481b-8007-1ad4deea87a7
md"instant affiché $(@bind snapFrac Slider(0.05:0.05:1.0; default=0.5, show_value=true))"

# ╔═╡ 4e16d534-cb1d-45c8-bae0-e559e4f4b968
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

# ╔═╡ deb785d4-41a1-4f8a-bae9-a7eb919f70be
md"""
## Noyau de Fréchet : adjoint contre Born
J = ½ Σ_r Σ_t u_r(t)² sur tous les récepteurs. Gradient par l'adjoint (transposée exacte du système espace-temps, deux simulations), puis vérification par perturbation en un point q (différences finies, *Born test*).

point q : x $(@bind qi Slider(5:1:135; default=40, show_value=true)) z $(@bind qj Slider(3:1:95; default=25, show_value=true))
 $(@bind runKer CheckBox(default=false)) Lancer
"""

# ╔═╡ be8363f2-892a-44c0-a260-f14961ca3d7c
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

# ╔═╡ 10055c25-e6c8-4263-bf45-2e35796e6ed4
if kernelOut === nothing
	md""
else let
	Gm = kernelOut.G'; a = maximum(abs, Gm) + eps()
	p = heatmap(Gm; yflip=true, aspect_ratio=1, c=:balance, clims=(-0.5a, 0.5a), title="∂J/∂$(kernelOut.var) (adjoint)", size=(700, 420))
	scatter!(p, [src[1]], [src[2]]; m=:star5, ms=9, c=:deeppink, label="")
	scatter!(p, first.(recs), last.(recs); m=:utriangle, ms=4, c=:lightblue, label="")
	scatter!(p, [kernelOut.q[1]], [kernelOut.q[2]]; m=:circle, ms=6, c=:yellow, label="q")
end end

# ╔═╡ 1b8faa1b-efb2-4e41-abf0-d8de520dc89a
md"""
**À faire.** Le rapport doit valoir 1 à ~10⁻⁶ près, pour toutes les EDP et toutes les formes : pourquoi aucune n'y échappe, même la forme figée et l'advection ? (indice : on transpose la matrice du schéma, on ne suppose aucune symétrie). Décrire la forme du noyau (zones de Fresnel, signes) et comparer ondes, diffusion, advection.
"""

# ╔═╡ Cell order:
# ╠═f5575a37-b5d7-4afb-99e1-80c503a8885d
# ╠═d992c1d8-8052-4857-91a0-326ab51dbab0
# ╠═7813c81a-6b96-4f5c-8d0e-5c1a56c532ba
# ╠═69c2d9b7-1f25-4e49-8a5b-24845c3f1a3f
# ╠═fc4dd984-b18d-430f-9445-1dbaa5ae5d05
# ╠═fa320670-6842-4ab3-9f79-30d9250ee8c2
# ╠═e955f895-83c5-4256-8867-148726302b4d
# ╠═d82fba77-8772-41b7-aee0-7412e3a4c339
# ╠═48663b5c-0d8f-41dd-9ca0-abff2c641134
# ╠═2722fce3-57dd-481b-8007-1ad4deea87a7
# ╠═4e16d534-cb1d-45c8-bae0-e559e4f4b968
# ╠═deb785d4-41a1-4f8a-bae9-a7eb919f70be
# ╠═be8363f2-892a-44c0-a260-f14961ca3d7c
# ╠═10055c25-e6c8-4263-bf45-2e35796e6ed4
# ╠═1b8faa1b-efb2-4e41-abf0-d8de520dc89a
