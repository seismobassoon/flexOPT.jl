# %% [markdown]
# # giacOPT 2 — the published optimally accurate operators (GT95, GT98, TG2000)
#
# With the hat test function (`hat()`, the default), 3 points per coordinate and no
# supplementary order, the general recipe of the paper must reproduce the homogeneous
# operators of
# * **GT95**: Geller & Takeuchi (1995), 1-D frequency domain $\rho\omega^2 u + \mu u''$:
#   mass $\rho\omega^2\,(1,10,1)/12$, stiffness $\mu\,(1,-2,1)$;
# * **GT98**: Geller & Takeuchi (1998), 1-D time domain $\rho\ddot u - (\mu u')'$:
#   $\rho\,(1,10,1)_x\otimes(1,-2,1)_t/12 - \mu\,(1,-2,1)_x\otimes(1,10,1)_t/12$;
# * **TG2000**: Takeuchi & Geller (2000), 2-D scalar wave $\ddot u - v^2\Delta u$.
#
# (Same fractions as in `helpers/cmame/exactDelta1/gtExactTable.jl`, which checks src.)
#
# Then we put OPT next to the two classical schemes obtained from the *same* engine with a
# different test function / reconstruction — finite differences (Dirac W, notebook 1) and
# P1 Galerkin (piecewise-linear reconstruction, notebook 3) — and compare their numerical
# dispersion: OPT is $O((kh)^4)$, FD and FEM $O((kh)^2)$ with opposite signs.

# %%
include("nbsetup.jl")
s3 = Dict(-1 => 1, 0 => 10, 1 => 1); d2 = Dict(-1 => 1, 0 => -2, 1 => 1)

# %% [markdown]
# ## 1. GT95

# %%
gt95 = buildRecipe(EQUATIONS["1DsismoFreqHomo"], RecipeOptions(points=[3]))
showStencil(gt95, title="A (GT95, hat W):"); showStencil(gt95, which=:Γ, title="Γ:")
checkRow("GT95: A = ρω²(1,10,1)/12 + μ(1,-2,1)", gt95,
    Dict(k => "rho_1*omega_1^2*$(s3[k])/12 + mu_1*$(d2[k])" for k in -1:1))
checkRow("GT95: Γ = (1,10,1)/12 (source spread with the test function)", gt95,
    Dict(k => "$(s3[k])/12" for k in -1:1); which=:Γ)

# %% [markdown]
# ## 2. GT98 (space–time, offsets $(x, t)$)

# %%
gt98 = buildRecipe(EQUATIONS["1DsismoTimeHomo"], RecipeOptions(points=[3, 3]))
showStencil(gt98, title="A (GT98):")
checkRow("GT98: A = ρ s3(x) d2(t)/12 − μ d2(x) s3(t)/12", gt98,
    Dict((x, t) => "rho_1_1*$(s3[x]*d2[t])/12 - mu_1_1*$(d2[x]*s3[t])/12" for x in -1:1, t in -1:1))

# %% [markdown]
# ## 3. TG2000 (offsets $(x, z, t)$, 27 coefficients)

# %%
tg = buildRecipe(EQUATIONS["2DacousticHomoTime"], RecipeOptions(points=[3, 3, 3]))
expected = Dict((x, z, t) => "$(s3[x]*s3[z]*d2[t])/144 - v_1_1_1^2*$((d2[x]*s3[z] + s3[x]*d2[z])*s3[t])/144"
                for x in -1:1, z in -1:1, t in -1:1)
checkRow("TG2000: all 27 coefficients", tg, expected)
showStencil(tg, title="TG2000, the 27 coefficients (offsets (x, z, t)):")

# %% [markdown]
# ## 4. FD, Galerkin and OPT from the same engine
#
# Only the test function / reconstruction changes:
#
# | scheme | test function | reconstruction |
# |---|---|---|
# | FD | Dirac | quadratic on the 3 nodes |
# | P1 Galerkin | hat | linear on each element (`Segment1D`) |
# | OPT (GT95) | hat | quadratic on the 3 nodes |
#
# **The equation must be in flux form** (paper eq. 37): written in strong form, $\mu u''$
# tested with W, a piecewise-linear reconstruction has $u'' = 0$ on each element and the
# stiffness vanishes — this is why Galerkin needs the weak form. Shown first:

# %%
P1 = [[Segment1D(-1, 0, [-1, 0]), Segment1D(0, 1, [0, 1])]]
strongP1 = buildRecipe(EQUATIONS["1DsismoFreqHomo"], RecipeOptions(points=[3], segments=P1))
showStencil(strongP1, title="strong form μu'' + ρω²u, P1 reconstruction (no stiffness left):")
check("strong form + P1 reconstruction loses the stiffness", all(!occursin("mu", v) for v in values(rowDict(strongP1))))

# %% [markdown]
# Flux form $\Phi = \mu u'$, $R = \rho\omega^2 u$ for the three schemes. They share the
# stiffness $\mu(1,-2,1)$; their mass rows are $(0,1,0)$, $(1,4,1)/6$ and $(1,10,1)/12$ —
# the OPT mass is exactly the average of the FD (lumped) and Galerkin (consistent) masses,
# the classical way GT95 was explained.

# %%
eq = FluxPDE(coords=["x"], fields=["u"], materials=["rho" => String[], "mu" => String[], "omega" => String[]],
    flux=[["mu*diff(u(x),x)"]], rem=["rho*omega^2*u(x)"], sources=["f"], force=["f(x)"])
schemes = [("FD (Dirac)", buildRecipe(eq, RecipeOptions(points=[3], testFunctions=[dirac()]))),
           ("P1 Galerkin", buildRecipe(eq, RecipeOptions(points=[3], segments=P1))),
           ("OPT (GT95)", buildRecipe(eq, RecipeOptions(points=[3])))]
massOf(r) = Dict(k => string(gsubst(giac_eval("diff($e, rho_1)"), Dict("omega_1" => 1))) for (k, e) in rowDict(r))
stiffOf(r) = Dict(k => string(giac_eval("diff($e, mu_1)")) for (k, e) in rowDict(r))
for (name, r) in schemes
    println(rpad(name, 14), " mass ", [get(massOf(r), k, "0") for k in -1:1], "   stiffness ", [get(stiffOf(r), k, "0") for k in -1:1])
end
mFD, mFE, mOPT = massOf.(last.(schemes))
check("flux-form OPT row = GT95 (strong-form) row", all(gequal(rowDict(schemes[3][2])[k], rowDict(gt95)[k]) for k in -1:1))
check("stiffness identical for the three schemes", all(stiffOf(r) == stiffOf(gt95) for (_, r) in schemes))
check("OPT mass = (FD mass + Galerkin mass)/2",
    all(gequal(get(mOPT, k, "0"), "($(get(mFD, k, "0")) + $(get(mFE, k, "0")))/2") for k in -1:1))

# %% [markdown]
# ## 5. Numerical dispersion
#
# For $u = e^{ikx}$ on the grid ($\theta = kh$), a row with mass symbol $m(\theta)$ and
# stiffness symbol $s(\theta)$ gives $\rho\omega_h^2 h^2 m(\theta) + \mu\,s(\theta) = 0$, so
# $\omega_h^2/\omega^2 = -s(\theta)/(\theta^2 m(\theta))$ (and $c_h/c$ is its square root).
# Giac expands $\omega_h^2/\omega^2 - 1$ in $\theta$.

# %%
symbolOf(row) = join(("($(row[k]))*cos($k*theta)" for k in keys(row)), "+")
errs = Dict{String,GiacExpr}()
for (name, r) in schemes
    m = symbolOf(massOf(r)); s = symbolOf(stiffOf(r))
    errs[name] = giac_eval("series(-($s)/(theta^2*($m)) - 1, theta=0, 8)")
    println(rpad(name, 14), "ω_h²/ω² - 1 = ", errs[name])
end
coefθ(s, p) = giac_eval("normal(coeff(convert($(s),polynom),theta,$p))")
lead(name) = first(p for p in 1:8 if string(coefθ(errs[name], p)) != "0")
check("FD and Galerkin: dispersion error O(θ²), opposite signs",
    lead("FD (Dirac)") == 2 && lead("P1 Galerkin") == 2 &&
    gequal(coefθ(errs["FD (Dirac)"], 2), "-($(coefθ(errs["P1 Galerkin"], 2)))"))
check("OPT: dispersion error O(θ⁴)", lead("OPT (GT95)") == 4)

# %%
G = 10 .^ range(log10(3), log10(100), length=60)          # grid points per wavelength
fig = Figure(size=(620, 400))
ax = Axis(fig[1, 1], xscale=log10, yscale=log10, xlabel="grid points per wavelength  2π/(kh)",
          ylabel="|c_h / c − 1|", title="1-D numerical dispersion, ρω²u + μu''")
for (name, r) in schemes
    m = symbolOf(massOf(r)); s = symbolOf(stiffOf(r))
    vals = [abs(parse(Float64, string(giac_eval("evalf(subst(sqrt(-($s)/($m))/theta - 1, theta, $(2π/g)))")))) for g in G]
    # FD and Galerkin have the same |error| (opposite signs): dashed so both stay visible
    lines!(ax, G, vals, label=name == "P1 Galerkin" ? "P1 Galerkin (= |FD|, opposite sign)" : name,
           linestyle=name == "P1 Galerkin" ? :dash : :solid, linewidth=name == "P1 Galerkin" ? 3 : 2)
end
axislegend(ax, position=:lb); fig

# %% [markdown]
# ## 6. Space–time dispersion (GT98 vs leapfrog)
#
# For $u = e^{i(kx-\omega t)}$, $\theta = kh$ and Courant number $r = c\,\Delta t/h$, a
# space–time recipe gives the relation $D(\theta_t)/M(\theta_t) = r^2\,D(\theta)/M(\theta)$.
# Inserting the exact $\theta_t = r\theta$, the residual (normalised by $\theta^2$) is
# $O(\theta^2)$ for leapfrog and $O(\theta^4)$ for GT98, for any $r$.

# %%
function spaceTimeResidual(r)
    row = rowDict(r)
    # factorised operators ρ mass(x)⊗d2(t) − μ d2(x)⊗mass(t): read mass(x) from the
    # t = +1 row (∂/∂ρ) and mass(t) from the x = +1 row (−∂/∂μ, since d2(±1) = 1)
    massX = join(("($(giac_eval("diff($(get(row, (x, 1), "0")), rho_1_1)")))*cos($x*X)" for x in -1:1), "+")
    stiffT = join(("($(giac_eval("-diff($(get(row, (1, t), "0")), mu_1_1)")))*cos($t*X)" for t in -1:1), "+")
    d = "(2*cos(X)-2)"
    lhs = "subst(($d)/($stiffT), X, r*theta)"       # D/M in time  (massT ∝ stiffT row)
    rhs = "r^2*subst(($d)/($massX), X, theta)"
    return giac_eval("series((($lhs) - ($rhs))/theta^2, theta=0, 6)")
end
lf = buildRecipe(EQUATIONS["1DsismoTimeHomo"], RecipeOptions(points=[3, 3], testFunctions=[dirac(), dirac()]))
for (name, r) in (("leapfrog (Dirac × Dirac)", lf), ("GT98 (hat × hat)", gt98))
    println(rpad(name, 26), spaceTimeResidual(r))
end
resLF = spaceTimeResidual(lf); resGT = spaceTimeResidual(gt98)
coef(s, p) = giac_eval("normal(coeff(convert($(s),polynom),theta,$p))")
check("leapfrog: residual O(θ²), coefficient ∝ (r² − 1)", string(coef(resLF, 2)) != "0" &&
    string(giac_eval("normal(subst($(coef(resLF, 2)), r, 1))")) == "0")
check("GT98: residual O(θ⁴) for any r", string(coef(resGT, 2)) == "0" && string(coef(resGT, 4)) != "0")

# %%
summary()
