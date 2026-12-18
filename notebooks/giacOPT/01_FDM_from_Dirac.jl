# %% [markdown]
# # giacOPT 1 — finite differences from the Dirac test function
#
# Paper (CMAME v2), eq. 38: with Dirac test functions $W_\nu = \delta(y-y_\nu)$ the weighted
# residual is the collocation of the strong form at the nodes, and reconstructing the
# derivatives from the nodal values gives the finite-difference method.
#
# Here we let GiacOPT build the recipe with `dirac()` as test function and check, **exactly**
# (rational arithmetic), that it reproduces
# 1. the classical central differences of orders 2, 4, 6 for $u''$ and $u'$ (against
#    weights computed independently from the Taylor/Vandermonde system),
# 2. the collocation of $\partial_x(\kappa\,\partial_x T)$ for variable $\kappa$ (the derivative
#    of the Dirac test function acts as $\langle\delta',f\rangle = -f'(0)$),
# 3. the leapfrog scheme for the 1-D wave equation (Dirac in space *and* time),
# 4. the expected orders of the truncation error.
#
# All recipes are dimensionless ($\Delta = 1$, paper eq. 30–31).

# %%
include("nbsetup.jl")

# %% [markdown]
# ## 1. Second and first derivatives
#
# Equations are given to GiacOPT in flux form, as Giac text. Here no flux, only a remainder
# $R = \mu\,u''$ (resp. $c\,u'$), with $\mu$, $c$ constant.
#
# The independent reference: the weights $c_k$ of the $P$-point central formula for
# $d^m/dx^m$ solve $\sum_k c_k\, k^q/q! = \delta_{qm}$, $q = 0..P-1$ (exact solve in Julia).

# %%
laplace1D = FluxPDE(coords=["x"], fields=["u"], materials=["mu" => String[]],
    flux=[["0"]], rem=["mu*diff(u(x),x,2)"], sources=["f"], force=["f(x)"])
advection1D = FluxPDE(coords=["x"], fields=["u"], materials=["c" => String[]],
    flux=[["0"]], rem=["c*diff(u(x),x)"], sources=["f"], force=["f(x)"])

"Central finite-difference weights for d^m/dx^m on offsets -(P-1)/2..(P-1)/2 (exact)."
function fdWeights(P, m)
    offs = collect(-(P - 1) ÷ 2:(P - 1) ÷ 2)
    V = [Q(k)^q / factorial(big(q)) for q in 0:P-1, k in offs]
    rhs = [Q(q == m) for q in 0:P-1]
    return Dict(zip(offs, V \ rhs))
end

for P in (3, 5, 7)
    local r = buildRecipe(laplace1D, RecipeOptions(points=[P], testFunctions=[dirac()]))
    showStencil(r, title="u'' with Dirac W, P = $P:")
    w = fdWeights(P, 2)
    checkRow("P = $P: Dirac recipe = central FD of order $(P-1) for u''", r,
        Dict(k => "($(qstr(v)))*mu_1" for (k, v) in w))
    checkRow("P = $P: Γ = identity (source collocated at ν)", r, Dict(0 => "1"); which=:Γ)
end

# %%
for P in (3, 5)
    r = buildRecipe(advection1D, RecipeOptions(points=[P], testFunctions=[dirac()]))
    showStencil(r, title="u' with Dirac W, P = $P:")
    checkRow("P = $P: Dirac recipe = central FD for u'", r,
        Dict(k => "($(qstr(v)))*c_1" for (k, v) in fdWeights(P, 1) if !iszero(v)))
end

# %% [markdown]
# ## 2. Variable coefficient: $\partial_x(\kappa\,\partial_x T)$ in flux form
#
# The equation is given in flux form, $\Phi = \kappa\,T'$, so the weak form is
# $-\langle W', \kappa T'\rangle$. With $W=\delta$ this is $+(\tilde\kappa\,\tilde T')'(\nu)$,
# i.e. the collocation of the *expanded* operator $\tilde\kappa'\tilde T' + \tilde\kappa\tilde T''$
# with the quadratic reconstructions $\tilde\kappa$, $\tilde T$ — the classical
# "non-conservative" central scheme:
# $$\kappa_2\,(T_1-2T_2+T_3) + \tfrac{\kappa_3-\kappa_1}{2}\,\tfrac{T_3-T_1}{2}.$$

# %%
r = buildRecipe(EQUATIONS["1DpoissonHetero"], RecipeOptions(points=[3], testFunctions=[dirac()]))
showStencil(r, title="∂x(κ ∂x T) with Dirac W, P = 3 (κ_1, κ_2, κ_3 at nodes ν-1, ν, ν+1):")
checkRow("Dirac recipe = κ₂ δ²T + (δκ)(δT) with central δ", r,
    Dict(-1 => "kappa_2 - (kappa_3-kappa_1)/4", 0 => "-2*kappa_2", 1 => "kappa_2 + (kappa_3-kappa_1)/4"))

# %% [markdown]
# ## 3. Space–time: leapfrog for $\rho\,\partial_t^2 u - \partial_x(\mu\,\partial_x u) = f$
#
# Dirac in $x$ and in $t$ (3 × 3 stencil, ν at the centre): the recipe must be
# $\rho\,(u^{n+1}_j - 2u^n_j + u^{n-1}_j) - \mu\,(u^n_{j+1} - 2u^n_j + u^n_{j-1})$.

# %%
r = buildRecipe(EQUATIONS["1DsismoTimeHomo"], RecipeOptions(points=[3, 3], testFunctions=[dirac(), dirac()]))
showStencil(r, title="offsets (x, t):")
checkRow("Dirac × Dirac = leapfrog (2nd order in space and time)", r,
    Dict((0, -1) => "rho_1_1", (0, 1) => "rho_1_1", (0, 0) => "-2*rho_1_1+2*mu_1_1",
         (-1, 0) => "-mu_1_1", (1, 0) => "-mu_1_1"))

# %% [markdown]
# ## 4. Truncation error
#
# $\tau(h) = \sum_k A_k\,u(kh) - \sum_k \Gamma_k f(kh)$ with $f$ the exact right-hand side,
# the dimensionless coefficient being $\hat\kappa = \kappa/h^2$ (paper eq. 31). Giac expands
# $\tau$ in $h$. Central differences with $P$ points: $\tau = O(h^{P-1})$; variable-κ
# collocation: $O(h^2)$.

# %%
uex = "cos(x)+exp(x/2)"; κex = "exp(x/3)"   # no symmetry about x = 0
for P in (3, 5, 7)
    local r = buildRecipe(laplace1D, RecipeOptions(points=[P], testFunctions=[dirac()]))
    s = truncation1D(r, Dict("mu" => "1/h^2"), uex, "diff($uex,x,2)"; order=P + 3)
    println("P = $P: τ = ", s)
    check("P = $P: τ = O(h^$(P-1))", leadingOrder(s) == P - 1)
end
r = buildRecipe(EQUATIONS["1DpoissonHetero"], RecipeOptions(points=[3], testFunctions=[dirac()]))
s = truncation1D(r, Dict("kappa" => "$κex/h^2"), uex, "diff($κex*diff($uex,x),x)"; order=4)
println("variable κ, P = 3: τ = ", s)
check("variable κ, P = 3: τ = O(h²)", leadingOrder(s) == 2)

# %%
summary()
