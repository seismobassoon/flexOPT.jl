# %% [markdown]
# # giacOPT 3 — Galerkin finite elements as an OPT recipe
#
# Paper Sec. 2.3: Galerkin expands the field on the same basis as the test functions.
# For linear elements (P1 in 1-D, Q1 in 2-D) this means: the field is reconstructed
# **linearly on each element** from its two nodes, and tested with the hat. In GiacOPT
# this is a choice of reconstruction, not a new method: the support of W is split into
# `Segment1D`s, each with its own local stencil (the two nodes of the element), and
# the coefficients are interpolated the same way (P1 / Q1 interpolants).
#
# We check, exactly, that the GiacOPT recipe equals a Galerkin assembly written
# independently here, directly from the shape functions $\varphi_j$:
# $$\text{row } 0:\quad -\int \kappa_h\,\nabla\varphi_0\cdot\nabla\varphi_j
#   \;+\; \omega^2\!\int \rho_h\,\varphi_0\,\varphi_j, \qquad
#   \Gamma_{0j} = \int \varphi_0\,\varphi_j .$$
# The equations are in flux form (a P1 field has no second derivative inside an
# element; notebook 2 shows what the strong form gives).

# %%
include("nbsetup.jl")
P1 = [Segment1D(-1, 0, [-1, 0]), Segment1D(0, 1, [0, 1])]   # the two elements around ν

# %% [markdown]
# ## 1. 1-D, variable coefficients: $\rho\,\omega^2 u + (\mu u')' = f$

# %%
r1 = buildRecipe(EQUATIONS["1DsismoFreqHetero"], RecipeOptions(points=[3], segments=[P1]))
showStencil(r1, title="GiacOPT, P1 segments (nodes 1, 2, 3 = ν-1, ν, ν+1):")
showStencil(r1, which=:Γ, title="Γ:")

# %% [markdown]
# Independent Galerkin assembly: hat functions on the nodes $-1, 0, 1$ (piecewise
# definitions per element), P1 interpolants $\rho_h$, $\mu_h$, exact integrals in Giac.

# %%
# shape functions on the two elements E1 = [-1,0], E2 = [0,1]: φ[j] = (piece on E1, piece on E2)
φ = Dict(-1 => ("-x", "0"), 0 => ("1+x", "1-x"), 1 => ("0", "x"))
elements = [(-1, 0, 1), (0, 1, 2)]                          # (a, b, piece index)
interp(name) = (join(("$(name)_$(j+2)*($(φ[j][1]))" for j in -1:1), "+"),
                join(("$(name)_$(j+2)*($(φ[j][2]))" for j in -1:1), "+"))
ρh, μh = interp("rho"), interp("mu")
galerkin = Dict{Int,String}(); mass = Dict{Int,String}()
for j in -1:1
    terms = String[]; mterms = String[]
    for (a, b, e) in elements
        push!(terms, gint("-($(μh[e]))*diff($(φ[0][e]),x)*diff($(φ[j][e]),x) + omega_1^2*($(ρh[e]))*($(φ[0][e]))*($(φ[j][e]))", "x", a, b))
        push!(mterms, gint("($(φ[0][e]))*($(φ[j][e]))", "x", a, b))
    end
    galerkin[j] = string(giac_eval("normal(" * join(terms, "+") * ")"))
    mass[j] = string(giac_eval("normal(" * join(mterms, "+") * ")"))
end
for j in -1:1; println(rpad(j, 4), galerkin[j]); end
checkRow("1-D: GiacOPT P1 recipe = Galerkin P1 (variable ρ, μ)", r1, galerkin)
checkRow("1-D: Γ = consistent mass (1,4,1)/6", r1, mass; which=:Γ)

# %% [markdown]
# For comparison, the OPT recipe (one quadratic reconstruction on the 3 nodes) for the
# same equation: same stiffness, different mass — the difference between GT95 and FEM.

# %%
r1opt = buildRecipe(EQUATIONS["1DsismoFreqHetero"], RecipeOptions(points=[3]))
showStencil(r1opt, title="OPT3 (quadratic reconstruction):")
check("1-D: OPT3 and P1 share the stiffness (∂/∂μ of the rows)",
    all(gequal("diff($(rowDict(r1opt)[k]), mu_$m)", "diff($(rowDict(r1)[k]), mu_$m)") for k in -1:1, m in 1:3))

# %% [markdown]
# ## 2. 2-D, bilinear elements (Q1): $\nabla\cdot(\kappa\nabla T) = f$
#
# Tensor product of the 1-D segments: four elements around ν, each with its 2 × 2 local
# stencil, W = hat ⊗ hat, κ reconstructed bilinearly on each element (Q1 interpolant).

# %%
poisson2D = FluxPDE(coords=["x", "y"], fields=["T"], materials=["kappa" => ["x", "y"]],
    flux=[["kappa*diff(T(x,y),x)", "kappa*diff(T(x,y),y)"]], rem=["0"],
    sources=["f"], force=["f(x,y)"])
t = @elapsed r2 = buildRecipe(poisson2D, RecipeOptions(points=[3, 3], segments=[P1, P1]))
println("recipe built in $(round(t, digits=2)) s")
showStencil(r2, title="GiacOPT Q1 (offsets (x, y); kappa_i_j at node (i, j), ν = (2, 2)):")

# %% [markdown]
# Independent Q1 assembly: $\varphi_{ab}(x,y) = \varphi_a(x)\varphi_b(y)$ on the four
# elements, $\kappa_h = \sum \kappa_{ab}\varphi_{ab}$, double integrals in Giac.

# %%
φy = Dict(k => (replace(v[1], "x" => "y"), replace(v[2], "x" => "y")) for (k, v) in φ)
φ2(a, b, ex, ey) = "($(φ[a][ex]))*($(φy[b][ey]))"
κh(ex, ey) = join(("kappa_$(a+2)_$(b+2)*$(φ2(a, b, ex, ey))" for a in -1:1, b in -1:1), "+")
q1 = Dict{Tuple{Int,Int},String}(); q1mass = Dict{Tuple{Int,Int},String}()
for a in -1:1, b in -1:1
    terms = String[]; mterms = String[]
    for (xa, xb, ex) in elements, (ya, yb, ey) in elements
        grad = "diff($(φ2(0,0,ex,ey)),x)*diff($(φ2(a,b,ex,ey)),x) + diff($(φ2(0,0,ex,ey)),y)*diff($(φ2(a,b,ex,ey)),y)"
        push!(terms, gint(gint("-($(κh(ex, ey)))*($grad)", "x", xa, xb), "y", ya, yb))
        push!(mterms, gint(gint("$(φ2(0,0,ex,ey))*$(φ2(a,b,ex,ey))", "x", xa, xb), "y", ya, yb))
    end
    q1[(a, b)] = string(giac_eval("normal(" * join(terms, "+") * ")"))
    q1mass[(a, b)] = string(giac_eval("normal(" * join(mterms, "+") * ")"))
end
checkRow("2-D: GiacOPT Q1 recipe = Galerkin Q1 (variable κ, 9 coefficients)", r2, q1)
checkRow("2-D: Γ = Q1 consistent mass (1,4,1)⊗(1,4,1)/36", r2,
    Dict((a, b) => "$(Dict(-1=>1,0=>4,1=>1)[a]*Dict(-1=>1,0=>4,1=>1)[b])/36" for a in -1:1, b in -1:1); which=:Γ)

# %% [markdown]
# Constant κ: the classical Q1 Laplacian stencil $\frac{\kappa}{3}\begin{pmatrix}1&1&1\\1&-8&1\\1&1&1\end{pmatrix}$.

# %%
constκ = Dict("kappa_$(i)_$(j)" => "kappa" for i in 1:3, j in 1:3)
for b in 1:-1:-1
    println(join((rpad(string(gsubst(rowDict(r2)[(a, b)], constκ)), 12) for a in -1:1), " "))
end
check("2-D constant κ: κ/3 [1 1 1; 1 -8 1; 1 1 1]",
    all(gequal(gsubst(rowDict(r2)[(a, b)], constκ), (a, b) == (0, 0) ? "-8*kappa/3" : "kappa/3") for a in -1:1, b in -1:1))

# %% [markdown]
# ## 3. Truncation error of the P1 row
#
# Used as a finite-difference scheme with Γ (i.e. with the P1-*interpolated* source), the
# P1 Galerkin row is second-order accurate, for variable and for constant κ.
#
# The classical nodal exactness of 1-D linear elements (constant κ) needs the *exact*
# load $\langle\varphi_0, f\rangle$ instead: then the truncation error vanishes identically.
# Giac checks it to all computed orders, with $\int_{-1}^{1}\varphi_0(y) f(hy)\,dy$ done exactly.

# %%
po = EQUATIONS["1DpoissonHetero"]
rP1 = buildRecipe(po, RecipeOptions(points=[3], segments=[P1]))
Tex = "cos(x)+exp(x/2)"
for (label, κ) in (("variable κ = exp(x/3)", "exp(x/3)"), ("constant κ = 2", "2"))
    s = truncation1D(rP1, Dict("kappa" => "($κ)/h^2"), Tex, "diff(($κ)*diff($Tex,x),x)"; order=6)
    println(rpad(label, 24), "τ (load Γf)  = ", s)
    check("P1, $label, load Γ f: τ = O(h²)", leadingOrder(s) == 2)
end
# exact load ⟨φ0, f⟩ = ∫_{-1}^{0} (1+y) f(hy) dy + ∫_0^1 (1-y) f(hy) dy, constant κ = 2
fy = "subst(diff(2*diff($Tex,x),x),x,h*y)"
load = "(" * gint("(1+y)*$fy", "y", -1, 0) * ")+(" * gint("(1-y)*$fy", "y", 0, 1) * ")"
stiff = join(("($(gsubst(e, Dict("kappa_1"=>"2/h^2","kappa_2"=>"2/h^2","kappa_3"=>"2/h^2"))))*subst($Tex,x,($(k[1]))*h)" for (k, e) in stencil(rP1, rP1.A)), "+")
sExact = giac_eval("series(($stiff)-($load), h=0, 10)")
println("constant κ, exact load ⟨φ0,f⟩: τ = ", sExact)
check("P1, constant κ, exact load: τ ≡ 0 (nodally exact), to O(h¹⁰)", leadingOrder(sExact) > 9)

# %%
summary()
