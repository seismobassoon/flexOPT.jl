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

# ╔═╡ f46896a8-9046-4e32-9f14-5f4ee952914c
md"""
# 7 · Optimiseurs
**flexOPT Lab — M2 Problème inverse · N. Fuji** · *Gradient descent, L-BFGS and Gauss-Newton on the same misfit*

Trois façons de descendre le même coût J(q) = ½ ‖d(q) − d_obs‖² : descente de gradient, L-BFGS et Gauss-Newton avec le hessien complet. Même problème (inversion de formes d'onde SH, recette OPT), mêmes inconnues (μ par blocs), même départ : on compte ce que coûte une itération (en simulations) et ce qu'elle rapporte.

**Avant de commencer** : Julia ≥ 1.12 (1.13 conseillé) et Pluto (`] add Pluto`, puis `using Pluto; Pluto.run()`) ; ouvrez ce fichier depuis le dépôt flexOPT (`application/InverseLab/pluto/`). La première ouverture installe PlutoUI et Plots dans `plotenv/` à côté des notebooks et charge flexOPT (quelques minutes). Les recettes OPT sont lues dans `helpers/famousOperators/`, rien n'est recalculé. Les cellules lourdes ne tournent que si « Lancer » est coché.
"""

# ╔═╡ bd7275ed-be7d-4a38-8002-f576d679522f
begin
	# Pluto's own package manager is off here: these notebooks use flexOPT's environment (LabSetup.jl)
	import Pkg
	Pkg.activate(get(ENV, "FLEXOPT_DIR", normpath(joinpath(@__DIR__, "..", "..", ".."))); io=devnull)
	LAB_READY = include(joinpath(@__DIR__, "LabSetup.jl"))
end

# ╔═╡ da388a98-a8ad-4acc-877a-9c197bb7f246
begin
	LAB_READY
	TableOfContents(title="7 · Optimiseurs")
end

# ╔═╡ 372ab54d-67c6-4eee-bd3d-fbda8ab8f71b
md"""
## Rappel
Avec le jacobien 𝐉 = ∂d/∂q (une ligne par échantillon de donnée, une colonne par inconnue) :

$$J(q+\delta q) \approx J(q) + \mathbf g^\mathsf T\delta q + \tfrac12\,\delta q^\mathsf T\mathbf H\,\delta q,\qquad \mathbf g = \mathbf J^\mathsf T\mathbf r,\qquad \mathbf H \approx \mathbf J^\mathsf T\mathbf J$$

* **Descente de gradient** : δq = −α𝐠 ; 𝐠 coûte une directe + une adjointe par tir, quel que soit le nombre d'inconnues ; α par essais (une directe par tir chacun).
* **L-BFGS** : δq = −α𝐁𝐠, 𝐁 ≈ 𝐇⁻¹ à partir des 5 dernières paires (Δq, Δ𝐠) ; même coût par itération.
* **Gauss-Newton** : (𝐉ᵀ𝐉 + λ𝐈)δq = −𝐉ᵀ𝐫 ; il faut tout 𝐉 : ici une directe par inconnue et par tir (colonnes).
"""

# ╔═╡ e9ace316-fd03-4451-9a44-ce36f11adda3
md"""
taille des blocs (mailles) $(@bind blk Select([10, 8, 5]))
 itérations $(@bind nIt Slider(1:1:12; default=6, show_value=true))
 méthodes $(@bind methods MultiCheckBox(["GD" => "descente de gradient", "LBFGS" => "L-BFGS", "GN" => "Gauss-Newton"]; default=["GD", "LBFGS", "GN"]))
 $(@bind runOpt CheckBox(default=false)) Lancer
"""

# ╔═╡ 5d5edede-a5fc-42b5-a1ad-a43d7a4a90e5
begin
	LAB_READY
	nx, nz, ntO = 60, 44, 300
	RD = labRecipe("SH", "div"); g = LabGrid(nx, nz, 12)
	entries, ndof = buildEntries(RD, g)
	mRef = uniformModel(g, "SH")
	dmp = referenceDamping(RD, g, entries, ndof, mRef)
	wav = labRicker(ntO, RD["Δ"][end], 0.09)
	recs = [(i, g.pad + 2) for i in g.pad+2:2:nx-g.pad-2]
	rD = [receiverDof(RD, g, r...) for r in recs]
	shots = [(round(Int, f * nx), g.pad + 3) for f in (0.3, 0.7)]
	# blocks of the inner region
	i0, i1, j0, j1 = g.pad + 1, nx - g.pad, g.pad ÷ 2 + 4, nz - g.pad
	blocks = [(ib:min(ib + blk - 1, i1), jb:min(jb + blk - 1, j1)) for jb in j0:blk:j1 for ib in i0:blk:i1]
	nq = length(blocks)
	function modelOf(q)
		m = deepcopy(mRef)
		for (b, (I, Jr)) in enumerate(blocks); m["μ"][I, Jr] .= mRef["μ"][1] * (1 + q[b]); end
		m
	end
	mTrue = uniformModel(g, "SH"); addDisc!(mTrue, g, "μ", 1.35; ic=nx ÷ 2, jc=round(Int, 0.55nz), r=0.17nz)
	STrue = TimeSim(RD, g, entries, ndof, mTrue, dmp; nt=ntO)
	dObs = [labForward(STrue, [(receiverDof(RD, g, s...), wav)]; rec=rD).traces for s in shots]
	md"$(nq) inconnues (blocs de $(blk) mailles), $(length(shots)) tirs, $(length(recs)) récepteurs, $(ntO) pas de temps."
end

# ╔═╡ ce57c457-03ee-49ff-9742-b2d289237847
begin
	mutable struct Counter; fwd::Int; adj::Int; end
	function Jof(q, C)
		S = TimeSim(RD, g, entries, ndof, modelOf(q), dmp; nt=ntO); J = 0.0
		for (s, d) in zip(shots, dObs)
			C.fwd += 1; J += 0.5 * sum(abs2, labForward(S, [(receiverDof(RD, g, s...), wav)]; rec=rD).traces .- d)
		end
		J
	end
	function JandGrad(q, C)
		m = modelOf(q); S = TimeSim(RD, g, entries, ndof, m, dmp; nt=ntO); J = 0.0; Gμ = zeros(nx, nz)
		for (s, d) in zip(shots, dObs)
			f = labForward(S, [(receiverDof(RD, g, s...), wav)]; rec=rD, store=true); C.fwd += 1
			res = f.traces .- d; J += 0.5 * sum(abs2, res)
			Λ = labAdjoint(S, k -> (v = zeros(ndof); v[rD] .= res[:, k]; v)); C.adj += 1
			Gμ .+= labGradient(S, m, f.U, Λ, ["μ"])["μ"]
		end
		J, [sum(Gμ[I, Jr]) * mRef["μ"][1] for (I, Jr) in blocks]     # chain rule μ = μ₀(1 + q_b)
	end
	function residualsJac(q, C; h=1e-3)
		dat(q) = (S = TimeSim(RD, g, entries, ndof, modelOf(q), dmp; nt=ntO);
			vcat([vec(labForward(S, [(receiverDof(RD, g, s...), wav)]; rec=rD).traces) for s in shots]...))
		d0 = dat(q); C.fwd += length(shots); r = d0 .- vcat(vec.(dObs)...)
		Jm = zeros(length(r), nq)
		for b in 1:nq; qp = copy(q); qp[b] += h; Jm[:, b] = (dat(qp) .- d0) ./ h; C.fwd += length(shots); end
		r, Jm
	end
	function linesearch(q, J, dir, C; α=1.0)
		for _ in 1:8
			qt = clamp.(q .+ α .* dir, -0.5, 1.5); Jt = Jof(qt, C)
			Jt < J && return qt, Jt
			α /= 2
		end
		q, J
	end
	function optimise(kind, nIt)
		C = Counter(0, 0); q = zeros(nq); hist = Tuple{Int,Float64}[]; lastJ = nothing
		J, gq = JandGrad(q, C); push!(hist, (C.fwd + C.adj, J))
		S_, Y_ = Vector{Vector{Float64}}(), Vector{Vector{Float64}}(); λ = 1e-2
		for it in 1:nIt
			if kind == "GD"
				q, J = linesearch(q, J, -gq ./ (maximum(abs, gq) + eps()) .* 0.3, C)
			elseif kind == "LBFGS"
				p = copy(gq); αs = Float64[]
				for k in length(S_):-1:1; a = dot(S_[k], p) / dot(Y_[k], S_[k]); push!(αs, a); p .-= a .* Y_[k]; end
				p .*= isempty(S_) ? 0.3 / (maximum(abs, gq) + eps()) : dot(S_[end], Y_[end]) / dot(Y_[end], Y_[end])
				for (k, a) in zip(1:length(S_), reverse(αs)); b = dot(Y_[k], p) / dot(Y_[k], S_[k]); p .+= (a - b) .* S_[k]; end
				qn, Jn = linesearch(q, J, -p, C)
				if qn == q; empty!(S_); empty!(Y_); else
					Jn2, gn = JandGrad(qn, C); push!(S_, qn .- q); push!(Y_, gn .- gq); length(S_) > 5 && (popfirst!(S_); popfirst!(Y_))
					q, J, gq = qn, Jn2, gn
				end
				push!(hist, (C.fwd + C.adj, J)); continue
			else
				r, Jm = residualsJac(q, C); lastJ = Jm
				H = Jm' * Jm; dq = -(H + λ * maximum(diag(H)) * I) \ (Jm' * r)
				qn = clamp.(q .+ dq, -0.5, 1.5); Jn = Jof(qn, C)
				if Jn < J; q, J = qn, Jn; λ /= 3; else; λ *= 5; end
				push!(hist, (C.fwd + C.adj, J)); continue
			end
			J, gq = JandGrad(q, C); push!(hist, (C.fwd + C.adj, J))
		end
		(q=q, hist=hist, sims=C.fwd + C.adj, Jac=lastJ)
	end
	md"Les trois optimiseurs sont définis : à vous de les modifier."
end

# ╔═╡ 3984db08-7366-436a-9cb7-fdb3879fd39f
if !runOpt
	md"*(cochez Lancer : quelques minutes pour Gauss-Newton avec de petits blocs)*"
else
	results = Dict(k => optimise(k, nIt) for k in methods)
	qTrue = [mean(mTrue["μ"][I, Jr]) / mRef["μ"][1] - 1 for (I, Jr) in blocks]
	Markdown.parse("| méthode | simulations | J/J₀ final | erreur ‖q − q_vrai‖/‖q_vrai‖ |\n|:--|--:|--:|--:|\n" *
		join(["| $(k) | $(r.sims) | $(@sprintf("%.3e", r.hist[end][2] / r.hist[1][2])) | $(@sprintf("%.3f", norm(r.q - qTrue) / norm(qTrue))) |" for (k, r) in sort(collect(results); by=first)], "\n"))
end

# ╔═╡ 2393bc99-ac0a-4365-9b54-8767c163e1c6
if runOpt
	let
		p1 = plot(; xlabel="nombre de simulations", ylabel="J/J₀", yscale=:log10, title="coût contre simulations")
		p2 = plot(; xlabel="itération", ylabel="J/J₀", yscale=:log10, title="coût contre itérations")
		for (k, r) in sort(collect(results); by=first)
			plot!(p1, first.(r.hist), last.(r.hist) ./ r.hist[1][2]; marker=:circle, ms=3, label=k)
			plot!(p2, 0:length(r.hist)-1, last.(r.hist) ./ r.hist[1][2]; marker=:circle, ms=3, label=k)
		end
		mp(q, t) = heatmap(modelOf(q)["μ"]'; yflip=true, aspect_ratio=1, clims=extrema(mTrue["μ"]), title=t, colorbar=false, axis=nothing)
		plot(plot(p1, p2; layout=(1, 2)), plot(heatmap(mTrue["μ"]'; yflip=true, aspect_ratio=1, title="vrai", colorbar=false, axis=nothing), [mp(r.q, k) for (k, r) in sort(collect(results); by=first)]...; layout=(1, 1 + length(results))); layout=(2, 1), size=(900, 560))
	end
end

# ╔═╡ 402dd45b-2bab-4b98-ad06-eed2738ea164
if runOpt && haskey(results, "GN") && results["GN"].Jac !== nothing
	let Jm = results["GN"].Jac, H = Jm' * Jm
		sens = [norm(Jm[:, b]) for b in 1:nq]; m = zeros(nx, nz)
		for (b, (I, Jr)) in enumerate(blocks); m[I, Jr] .= sens[b]; end
		plot(heatmap(H ./ maximum(abs, H); c=:balance, clims=(-1, 1), aspect_ratio=1, yflip=true, title="hessien JᵀJ (normalisé)"),
			heatmap(m'; yflip=true, aspect_ratio=1, title="‖colonne de J‖ : blocs éclairés", c=:viridis); layout=(1, 2), size=(860, 320))
	end
else
	md""
end

# ╔═╡ 0c5e2a14-6f5d-4ec9-8393-8c8ea1176424
md"""
**À faire** : (1) lancez les trois méthodes : coût d'une itération, J/J₀ final, erreur du modèle. (2) Sur J/J₀ contre le nombre de simulations, laquelle est la plus efficace ? Et par itération ? (3) Divisez la taille des blocs par deux : comment évolue le coût de Gauss-Newton, et celui des deux autres ? Pourquoi le hessien complet devient-il inabordable pour une vraie FWI ? (4) Le hessien : quels blocs se compensent (hors diagonale) ? Reliez-les aux blocs mal retrouvés.

**Pour le compte rendu** : le coût d'une itération de chaque méthode en fonction du nombre de tirs, de récepteurs et d'inconnues.
"""

# ╔═╡ Cell order:
# ╠═f46896a8-9046-4e32-9f14-5f4ee952914c
# ╠═bd7275ed-be7d-4a38-8002-f576d679522f
# ╠═da388a98-a8ad-4acc-877a-9c197bb7f246
# ╠═372ab54d-67c6-4eee-bd3d-fbda8ab8f71b
# ╠═e9ace316-fd03-4451-9a44-ce36f11adda3
# ╠═5d5edede-a5fc-42b5-a1ad-a43d7a4a90e5
# ╠═ce57c457-03ee-49ff-9742-b2d289237847
# ╠═3984db08-7366-436a-9cb7-fdb3879fd39f
# ╠═2393bc99-ac0a-4365-9b54-8767c163e1c6
# ╠═402dd45b-2bab-4b98-ad06-eed2738ea164
# ╠═0c5e2a14-6f5d-4ec9-8393-8c8ea1176424
