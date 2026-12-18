# %% [markdown]
# # giacOPT 5 — the recipe as a function of the mixture weight $w$
#
# Paper Sec. 3: on a 5-point stencil the mixed test function
# $W = \tfrac{4}{15}h_1 + \tfrac{11}{15}h_2$ ($h_a$: hat of half-width $a\Delta$, normalised to
# unit integral) makes the operator sixth-order accurate for any κ, against fourth order
# with the hat alone. In src this weight comes from the moment theory of
# `src/motorsOPT/testFunctionMoments.jl`.
#
# Here the recipe is built **once, symbolically in $w$**, with
# $W(w) = (1-w)\,h_1 + w\,h_2$, and Giac derives the weight directly from the truncation
# error of the operator:
# 1. $A(w)$, $\Gamma(w)$ for $\partial_x(\kappa\,\partial_x T) = f$;
# 2. truncation error for *generic* κ and T (symbolic Taylor coefficients): the $h^4$ term
#    is $(11-15w)(k_1t_5-k_5t_1)/720$, so $w = 11/15$ for every κ and T; then the error is $O(h^6)$;
# 3. same for 7 points ($w = 191/231$, i.e. $\tfrac{40}{231}h_1 + \tfrac{191}{231}h_2$);
# 4. cross-check with the independent moment theory of src;
# 5. numerical convergence on a periodic problem: order 4 (hat) vs order 6 (mixture).

# %%
include("nbsetup.jl")
po = EQUATIONS["1DpoissonHetero"]
Wsym = mixture(["1-w", "w"], [hat(1), hat(2)])
println("W(w) = Σ cᵢ(w) · componentᵢ, cᵢ = ", Wsym.coeffs, "   (h₂ has ∫ = 2, hence w/2)")

# %%
fig = Figure(size=(620, 300))
ax = Axis(fig[1, 1], xlabel="y / Δ", ylabel="W", title="W(w) = (1-w) h₁ + w h₂")
ys = range(-2, 2, length=161)
for wv in (0, 1 // 2, 11 // 15, 1)
    lines!(ax, ys, [evaluateTestFunction(Wsym, y; params=Dict("w" => wv)) for y in ys], label="w = $wv")
end
axislegend(ax); fig

# %% [markdown]
# ## 1. The recipe $A(w)$, $\Gamma(w)$ (OPT5, built once)

# %%
t = @elapsed r5 = buildRecipe(po, RecipeOptions(points=[5], testFunctions=[Wsym]))
println("built in $(round(t, digits=3)) s")
showStencil(r5, title="A(w):"); showStencil(r5, which=:Γ, title="Γ(w):")
r5hat = buildRecipe(po, RecipeOptions(points=[5], testFunctions=[hat(1)]))
check("A(w = 0) = recipe built with the plain hat",
    all(gequal(gsubst(e, Dict("w" => 0)), get(rowDict(r5hat), k[1], "0")) for (k, e) in stencil(r5, r5.A)))

# %% [markdown]
# ## 2. Truncation error for generic κ and T
#
# κ and T are polynomials with symbolic Taylor coefficients $k_i$, $t_i$ (degrees 6 and 8,
# enough for the orders shown), $f = (\kappa T')'$ exactly, $\hat\kappa = \kappa/h^2$.

# %%
κgen = join(("k$i*x^$i/$(factorial(i))" for i in 0:6), "+")
Tgen = join(("t$i*x^$i/$(factorial(i))" for i in 0:8), "+")
fgen = "diff(($κgen)*diff($Tgen,x),x)"
t = @elapsed τ = truncation1D(r5, Dict("kappa" => "($κgen)/h^2"), Tgen, fgen; order=7)
println("series computed in $(round(t, digits=2)) s")
for p in 0:3
    check("h^$p coefficient is zero for every w, κ, T", string(seriesCoeff(τ, p)) == "0")
end
c4 = seriesCoeff(τ, 4)
println("h⁴ coefficient, factorised:\n  ", giac_eval("factor($c4)"))
println("solve(h⁴ coefficient = 0, w): ", giac_eval("solve($c4 = 0, w)"))
check("h⁴ coefficient = (11 − 15w)(k₁t₅ − k₅t₁)/720: vanishes for all κ, T iff w = 11/15",
    gequal(c4, "(11-15*w)*(k1*t5-k5*t1)/720"))
c6 = giac_eval("normal(subst($(seriesCoeff(τ, 6)), w, 11/15))")
check("at w = 11/15: τ = O(h⁶) (the h⁶ coefficient does not vanish)", string(c6) != "0")
check("odd orders vanish (h⁵)", string(seriesCoeff(τ, 5)) == "0")

# %% [markdown]
# ## 3. Seven points

# %%
t = @elapsed r7 = buildRecipe(po, RecipeOptions(points=[7], testFunctions=[Wsym]))
κ7 = "exp(x/3)"; T7 = "cos(x)+exp(x/2)"
τ7 = truncation1D(r7, Dict("kappa" => "($κ7)/h^2"), T7, "diff(($κ7)*diff($T7,x),x)"; order=9)
c6_7 = seriesCoeff(τ7, 6)
println("OPT7 ($(round(t, digits=2)) s): leading coefficient h⁶ = ", c6_7, "   →   w = ", giac_eval("solve($c6_7=0, w)"))
check("OPT7: w = 191/231 cancels the h⁶ term", string(giac_eval("normal(subst($c6_7, w, 191/231))")) == "0")
check("OPT7, w = 191/231: τ = O(h⁸)",
    string(giac_eval("normal(subst($(seriesCoeff(τ7, 8)), w, 191/231))")) != "0")

# %% [markdown]
# ## 4. Cross-check: moment theory of src (independent derivation, exact)

# %%
include(joinpath(REPO, "src", "motorsOPT", "testFunctionMoments.jl"))   # standalone module, read only
using .TestFunctionMoments
for (P, wexp) in ((5, 11 // 15), (7, 191 // 231))
    res = optimalTestFunctionWeights(defaultStencilNodes(P), [hatTestFunction(1), hatTestFunction(2)])
    println("P = $P: testFunctionMoments weights = ", res.weights, ", order ", res.order)
    check("P = $P: src moment theory gives (1 − w, w) with w = $wexp", res.weights == [1 - wexp, wexp])
end

# %% [markdown]
# ## 5. Numerical convergence (periodic, Float64)
#
# $-(\kappa T')' + T = f$ on $[0, 2\pi)$, κ = 2 + sin x, T = exp(sin x), recipe evaluated at
# w = 0 (hat) and w = 11/15, assembled periodically and solved.

# %%
eqp = FluxPDE(coords=["x"], fields=["T"], materials=["kappa" => ["x"]],
    flux=[["-kappa*diff(T(x),x)"]], rem=["T(x)"], sources=["f"], force=["f(x)"])
rp = buildRecipe(eqp, RecipeOptions(points=[5], testFunctions=[Wsym]))
atw(r, wv) = (A=[[[gsubst(e, Dict("w" => wv)) for e in r.A[1][1]]]], Γ=[[[gsubst(e, Dict("w" => wv)) for e in r.Γ[1][1]]]],
              nodes=r.nodes, ν=r.ν, pde=r.pde)
κp(x) = 2 + sin(x); Tp(x) = exp(sin(x))
dTp(x) = cos(x) * Tp(x); d2Tp(x) = (cos(x)^2 - sin(x)) * Tp(x)
fp(x) = -(cos(x) * dTp(x) + κp(x) * d2Tp(x)) + Tp(x)
Ns = [16, 32, 64, 128, 256]
errs = Dict{String,Vector{Float64}}()
for (label, wv) in (("hat (w = 0)", 0), ("mixture (w = 11/15)", 11 // 15))
    rw = atw(rp, wv); fA = rowForm(rw); fΓ = rowForm(rw; which=:Γ)
    errs[label] = map(Ns) do N
        h = 2π / N; x = h .* (0:N-1)
        A = assemble1D(N, g -> fA, [κp.(x) ./ h^2]; periodic=true)
        Γ = assemble1D(N, g -> fΓ, [κp.(x)]; periodic=true)
        maximum(abs.(A \ (Γ * fp.(x)) .- Tp.(x)))
    end
    rates = log2.(errs[label][1:end-1] ./ errs[label][2:end])
    @printf("%-22s errors %s\n%-22s rates  %s\n", label, join((@sprintf("%.2e", e) for e in errs[label]), " "),
            "", join((@sprintf("%.2f", r) for r in rates), "  "))
end
r4 = log2(errs["hat (w = 0)"][end-1] / errs["hat (w = 0)"][end])
r6 = log2(errs["mixture (w = 11/15)"][end-2] / errs["mixture (w = 11/15)"][end-1])
check("hat: order 4 observed", abs(r4 - 4) < 0.2)
check("w = 11/15: order 6 observed", abs(r6 - 6) < 0.3)

fig = Figure(size=(620, 400))
ax = Axis(fig[1, 1], xscale=log10, yscale=log10, xlabel="N", ylabel="max nodal error",
          title="OPT5, -(κT')' + T = f, periodic")
for (label, e) in errs; scatterlines!(ax, Ns, e, label=label); end
lines!(ax, Ns, errs["hat (w = 0)"][1] .* (Ns[1] ./ Ns) .^ 4, color=:gray, linestyle=:dash, label="h⁴")
lines!(ax, Ns, errs["mixture (w = 11/15)"][1] .* (Ns[1] ./ Ns) .^ 6, color=:black, linestyle=:dot, label="h⁶")
axislegend(ax, position=:lb); fig

# %%
summary()
