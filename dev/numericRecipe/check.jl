# dev/numericRecipe/check.jl (Claude, 17 Dec 2026): affine recipe vs symbolic recipe, entry by entry.
using flexOPT, Symbolics, Printf
include(joinpath(@__DIR__, "cases.jl"))
asdict(r::F.AffineCoefficientRecipe) = (d = Dict{Any,Float64}(); for (v, w) in zip(r.vars, r.weights); d[v] = get(d, v, 0.0) + w; end; (d, r.constant))
asdict(r::F.CoefficientRecipe) = (isempty(r.vars) || error("non-affine symbolic coefficient"); (Dict{Any,Float64}(), Float64(r.constant)))
function compare(A, S)
    size(A) == size(S) || error("sizes differ: $(size(A)) vs $(size(S))")
    worst = 0.0; scale = 0.0
    for i in eachindex(A)
        (da, ca) = asdict(F._compile_coefficient_recipe(A[i]))
        (ds, cs) = asdict(F._compile_coefficient_recipe(S[i]))
        worst = max(worst, abs(ca - cs)); scale = max(scale, abs(cs))
        for k in union(keys(da), keys(ds))
            a = get(da, k, 0.0); s = get(ds, k, 0.0)
            worst = max(worst, abs(a - s)); scale = max(scale, abs(s))
        end
    end
    return worst, scale
end
get(ENV, "CHECK_CONTRACTION", "0") == "1" || for name in (isempty(ARGS) ? ["elastic2D_OPT3", "elastic2D_OPT5"] : ARGS)
    p = cases[name]
    pa = copy(p); pa["recipeForm"] = :affine
    ps = copy(p); ps["recipeForm"] = :symbolic
    ta = @elapsed ra = F.makeOPTsemiSymbolic(pa)["recette"]
    ts = @elapsed rs = F.makeOPTsemiSymbolic(ps)["recette"]
    wl, sl = compare(ra.lhs.Ajiννᶜ, rs.lhs.Ajiννᶜ)
    wr, sr = compare(ra.rhs.Γjiννᶜ, rs.rhs.Γjiννᶜ)
    @printf("RESULT %s: affine %.1f s, symbolic %.1f s; max |Δ| lhs %.2e (scale %.2e), rhs %.2e (scale %.2e)\n", name, ta, ts, wl, sl, wr, sr)
end

# BLAS contraction vs the historical kernel (both affine): CHECK_CONTRACTION=1
if get(ENV, "CHECK_CONTRACTION", "0") == "1"
    for name in (isempty(ARGS) ? ["elastic2D_OPT3", "elastic2D_OPT5"] : ARGS)
        pa = copy(cases[name]); pa["recipeForm"] = :affine
        ENV["FLEXOPT_CONTRACTION"] = "blas";   tb = @elapsed rb = F.makeOPTsemiSymbolic(pa)["recette"]
        ENV["FLEXOPT_CONTRACTION"] = "kernel"; tk = @elapsed rk = F.makeOPTsemiSymbolic(pa)["recette"]
        wl, sl = compare(rb.lhs.Ajiννᶜ, rk.lhs.Ajiννᶜ); wr, sr = compare(rb.rhs.Γjiννᶜ, rk.rhs.Γjiννᶜ)
        @printf("CONTRACTION %s: blas %.1f s, kernel %.1f s; max |Δ| lhs %.2e (scale %.2e), rhs %.2e (scale %.2e)\n", name, tb, tk, wl, sl, wr, sr)
    end
    exit()
end
