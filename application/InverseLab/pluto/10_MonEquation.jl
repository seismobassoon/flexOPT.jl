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

# ╔═╡ 72c4503a-3d8c-4f07-aeb3-99592bd5a0c3
md"""
# 10 · Mon équation
**flexOPT Lab — M2 Problème inverse · N. Fuji** · *Write your own PDE, get its OPT scheme, simulate it*

Les équations du labo viennent de la galerie `famousEquations` de flexOPT. Ici, vous écrivez **la vôtre** dans une cellule, flexOPT en construit le schéma OPT (la « recette ») en quelques secondes, et on la simule avec le même code que le notebook 2. Rien n'est écrit dans `src/` : votre équation vit dans ce notebook.

**Avant de commencer** : Julia ≥ 1.12 (1.13 conseillé) et Pluto (`] add Pluto`, puis `using Pluto; Pluto.run()`) ; ouvrez ce fichier depuis le dépôt flexOPT (`application/InverseLab/pluto/`). La première ouverture installe PlutoUI et Plots dans `plotenv/` à côté des notebooks et charge flexOPT (quelques minutes). Les recettes OPT sont lues dans `helpers/famousOperators/`, rien n'est recalculé. Les cellules lourdes ne tournent que si « Lancer » est coché.
"""

# ╔═╡ a2291aaf-a5bb-49de-b20d-62b7d7da7c87
begin
	# Pluto's own package manager is off here: these notebooks use flexOPT's environment (LabSetup.jl)
	import Pkg
	Pkg.activate(get(ENV, "FLEXOPT_DIR", normpath(joinpath(@__DIR__, "..", "..", ".."))); io=devnull)
	LAB_READY = include(joinpath(@__DIR__, "LabSetup.jl"))
end

# ╔═╡ 8d7efcd6-c063-47a3-95cd-575688d09931
begin
	LAB_READY
	TableOfContents(title="10 · Mon équation")
end

# ╔═╡ ac9b00fd-98d4-46cd-80a4-163681a46b70
md"""
## 1 · Comment une équation est décrite
Une entrée de la galerie est une **méthode** de `flexOPT.famousEquation`, choisie par son nom : `famousEquations("monEquation")` appelle `famousEquation(Val(:eq_monEquation))`. Elle rend neuf choses :

| élément | rôle | exemple (SH) |
|:--|:--|:--|
| `exprs` | l'opérateur (membre de gauche), une expression ou un tuple d'expressions (une par équation) | `ρ*∂t²(u) - (∂x(μ*∂x(u)) + ∂z(μ*∂z(u)))` |
| `fields` | les inconnues | `u` (ou `(u[1], u[2])`) |
| `vars` | les paramètres du matériau, **dans l'ordre** | `(ρ, μ)` |
| `extexprs`, `extfields`, `extvars` | le second membre (la source) | `f`, `f`, `f` |
| `coordinates` | les coordonnées ; **le temps s'appelle `t`** (c'est ainsi que le schéma en temps est détecté) | `(x, z, t)` |
| `∂`, `∂²` | les dérivées utiles | `usefulPartials(coordinates)` |

Les champs se déclarent avec `@variables` (Symbolics) en donnant leurs dépendances : un matériau dépend de `(x, z)`, un champ de `(x, z, t)`. Les opérateurs `∂x, ∂z, ∂t, ∂x², ∂z², ∂t²` sont fournis par flexOPT.

**Forme div ou développée ?** Écrire `∂x(μ*∂x(u))` (forme div) laisse flexOPT intégrer par parties sur la fonction test (forme faible) ; écrire `μ*∂x²(u) + ∂x(μ)*∂x(u)` donne la forme développée ; `μ*∂x²(u)` seul est la forme figée (une autre physique). Voir le notebook 3.
"""

# ╔═╡ d31ff60c-3aca-41e5-be83-c93d54943d97
md"""
## 2 · Écrivez votre équation
L'exemple : une onde SH **amortie et rappelée** (équation des télégraphistes avec un terme de Klein-Gordon),

$$\rho\,\partial_t^2 u + \gamma\,\partial_t u - \nabla\cdot(\mu\nabla u) + \kappa\,u = f$$

Modifiez la cellule ci-dessous (ajoutez un terme, un matériau, une advection…), puis cochez « Construire ». Gardez le nom `eq_monEquation`, ou changez-le partout.
"""

# ╔═╡ 585122dc-ce8a-48c2-95e1-f79ca34c5857
function flexOPT.famousEquation(::Val{:eq_monEquation})
	@variables ρ(x, z) γ(x, z) μ(x, z) κ(x, z) u(x, z, t) f(x, z, t)
	exprs = ρ * ∂t²(u) + γ * ∂t(u) - (∂x(μ * ∂x(u)) + ∂z(μ * ∂z(u))) + κ * u
	fields = u
	vars = (ρ, γ, μ, κ)                 # the order matters: values below are matched by name
	extexprs = f; extfields = f; extvars = f
	coordinates = (x, z, t)
	∂, ∂² = usefulPartials(coordinates)
	return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

# ╔═╡ 0d24ec45-e6b5-4b24-97f0-98f60f8c5867
md"""
schéma $(@bind scheme Select(["OPT3", "OPT5"])) $(@bind build CheckBox(default=false)) Construire la recette (quelques secondes à une minute)
"""

# ╔═╡ 030d8a44-d63d-4ce0-bdf6-415a9f3cb7d3
if !build
	md"*(cochez Construire)*"
else
	myParams = _famousParams("monEquation", scheme, (1.0, 1.0, 0.5))   # Δx = Δz = 1, Δt = 0.5 (grid units)
	myRuntime = copy(myParams); myRuntime["recipe_backend"] = :cpu
	tBuild = @elapsed myRecipe = flexOPT.makeOPTsemiSymbolic(myRuntime)
	MY = recipeToDict(myRecipe, myParams; name="monEquation_$(scheme)")
	Markdown.parse("Recette construite en $(round(tBuild; digits=1)) s : coordonnées $(join(MY["coordinates"], ", ")), stencil $(join(MY["shape"], " × ")), variables **$(join(labVars(MY), ", "))**, $(length(MY["lhs"])) coefficients non nuls.")
end

# ╔═╡ d51df52d-24c8-491f-8810-d56ff5b1a456
md"""
## 3 · Les valeurs du matériau et la simulation
Donnez une valeur à chaque variable (les noms doivent être ceux de `vars`) et, si vous voulez, un disque où une variable est multipliée par un facteur.
"""

# ╔═╡ f606f17b-48b6-40df-a1bb-52d740ec0df6
begin
	myValues = Dict("ρ" => 1.0, "γ" => 0.02, "μ" => 0.64, "κ" => 0.0)
	myAnomaly = ("μ", 1.44)               # (variable, factor) inside the disc; nothing for none
end

# ╔═╡ 3449b1f3-997b-4006-af39-193edf35d673
md"""
nx $(@bind nx Slider(50:10:140; default=90, show_value=true)) nz $(@bind nz Slider(40:10:100; default=60, show_value=true))
 pas de temps $(@bind ntSel Slider(100:50:800; default=400, show_value=true))
 bord du haut $(@bind bcTop Select([:fixed => "u = 0", :free => "surface libre", :absorbing => "absorbant"]))
 $(@bind runMine CheckBox(default=false)) Lancer
"""

# ╔═╡ 1b5f5b12-4e77-492f-868d-5972522343e3
if !(build && runMine)
	md"*(construisez la recette, puis cochez Lancer)*"
else
	gM = LabGrid(nx, nz, 15, (top=bcTop,))
	missingVars = setdiff(labVars(MY), keys(myValues))
	isempty(missingVars) || error("donnez une valeur à : $(join(missingVars, ", "))")
	mM = Dict(v => fill(Float64(myValues[v]), nx, nz) for v in labVars(MY))
	mRefM = deepcopy(mM)
	myAnomaly === nothing || addDisc!(mM, gM, myAnomaly...)
	entM, ndofM = buildEntries(MY, gM)
	isTimeRecipe(MY) || error("ce notebook simule les équations en temps ; pour une équation statique ou en fréquence, voir freqMatrix dans InverseLabCore.jl")
	dampM = referenceDamping(MY, gM, entM, ndofM, mRefM)
	SM = TimeSim(MY, gM, entM, ndofM, mM, dampM; nt=ntSel)
	srcM = (nx ÷ 4, bcTop == :absorbing ? gM.pad + 4 : 8)
	recsM = [(i, srcM[2]) for i in gM.pad+2:4:nx-gM.pad-2]
	wavM = labRicker(ntSel, MY["Δ"][end], 0.08)
	fwM = labForward(SM, [(k, a .* wavM) for (k, a) in sourceDofs(MY, gM, srcM...)]; rec=[receiverDof(MY, gM, r...) for r in recsM], store=true)
	md"Simulation : $(ntSel) pas, Δt = $(SM.dt), $(ndofM) inconnues."
end

# ╔═╡ 2d5ff8d9-b410-45f0-b043-cb3014ff8521
md"instant affiché $(@bind snapFrac Slider(0.05:0.05:1.0; default=0.5, show_value=true))"

# ╔═╡ ed6164f8-cebe-4ef8-8301-471e0ce43c83
if build && runMine
	let n = clamp(round(Int, snapFrac * ntSel), 1, ntSel)
		f = reshape(fwM.U[1:labNodes(gM), n], nx, nz)'; a = maximum(abs, f) + eps()
		ps = heatmap(f; yflip=true, aspect_ratio=1, c=:balance, clims=(-0.3a, 0.3a), title="u à t = $(round(n * SM.dt; digits=1))")
		scatter!(ps, [srcM[1]], [srcM[2]]; m=:star5, ms=8, c=:deeppink, label="")
		tr = fwM.traces; sc = maximum(abs, tr) + eps(); tt = (0:ntSel-1) .* SM.dt
		pt = plot(; title="traces", xlabel="t", yticks=false, legend=false)
		for r in axes(tr, 1); plot!(pt, tt, r .+ 1.6 .* tr[r, :] ./ sc; c=:black, lw=0.8); end
		plot(ps, pt; layout=(1, 2), size=(950, 320))
	end
else
	md""
end

# ╔═╡ 4a7163ab-1e66-4967-af74-7db43f3abd78
md"""
## 4 · Vérifier son schéma
* **Stabilité** : si la marche en temps explose, le message le dit ; essayez OPT5, un terme d'amortissement, ou une valeur plus petite (Δt = 0,5 en unités de grille est fixé dans `_famousParams`).
* **Réciprocité** : échangez source et récepteur (notebook 3) ; un terme d'advection la casse, c'est normal.
* **Adjoint** : le gradient par l'adjoint (notebook 4) marche pour n'importe quelle recette, car on transpose la matrice du schéma.

## 5 · Garder son équation
Pour la réutiliser ailleurs (et dans le labo en ligne via `dev/inverseLab_jan2027/run.jl operators`), copiez la méthode dans `helpers/labEquations.jl` et ajoutez une entrée dans `FAMOUS_OPERATOR_CATALOGUE` de `helpers/famousOperators.jl` : `famousOperator("monEquation_OPT3")` la construira une fois et la stockera dans `helpers/famousOperators/`. **Ne touchez pas à `src/`** sans l'accord du propriétaire du dépôt (voir `CLAUDE.md`).

**À faire** : (1) mettez κ > 0 : que deviennent les basses fréquences ? (dispersion de Klein-Gordon) (2) γ grand : l'onde devient-elle une diffusion ? (3) ajoutez une advection `vx * ∂x(u)` : la réciprocité tient-elle encore ? (4) écrivez une équation à deux champs (couplage) en vous inspirant de `elastic` dans `helpers/labEquations.jl`.
"""

# ╔═╡ Cell order:
# ╠═72c4503a-3d8c-4f07-aeb3-99592bd5a0c3
# ╠═a2291aaf-a5bb-49de-b20d-62b7d7da7c87
# ╠═8d7efcd6-c063-47a3-95cd-575688d09931
# ╠═ac9b00fd-98d4-46cd-80a4-163681a46b70
# ╠═d31ff60c-3aca-41e5-be83-c93d54943d97
# ╠═585122dc-ce8a-48c2-95e1-f79ca34c5857
# ╠═0d24ec45-e6b5-4b24-97f0-98f60f8c5867
# ╠═030d8a44-d63d-4ce0-bdf6-415a9f3cb7d3
# ╠═d51df52d-24c8-491f-8810-d56ff5b1a456
# ╠═f606f17b-48b6-40df-a1bb-52d740ec0df6
# ╠═3449b1f3-997b-4006-af39-193edf35d673
# ╠═1b5f5b12-4e77-492f-868d-5972522343e3
# ╠═2d5ff8d9-b410-45f0-b043-cb3014ff8521
# ╠═ed6164f8-cebe-4ef8-8301-471e0ce43c83
# ╠═4a7163ab-1e66-4967-af74-7db43f3abd78
