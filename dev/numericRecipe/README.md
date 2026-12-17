# dev/numericRecipe — affine (numerical) OPT recipes, Symbolics as an option

Owner's decision (17 Dec 2026): Taylor and everything in the recipe are done numerically with
Δ = 1 (dimensionless everywhere); Symbolics is only a "portal" (nice to read), kept as an option
for those who want to benchmark against "analytic" solutions.

* `makeOPTsemiSymbolic(params)`: `params["recipeForm"] = :affine` (default) builds each coefficient
  of `Ajiννᶜ`/`Γjiννᶜ` as an `AffineCoefficientRecipe` directly from the numerical contraction;
  `:symbolic` keeps the historical `Num` expressions (forced by `exactRational=true`).
  `flexOPT.affineToSymbolic(r)` turns an affine coefficient back into a `Num`.
* Why: the symbolic loop (substitute + `+=` on `Num`, 125 × 125 per α in 3-D OPT5) took hours,
  and its result was turned back into numbers by `_compile_coefficient_recipe` anyway.
* `check.jl`: affine vs symbolic recipes, coefficient by coefficient.

Run: `julia --project=. -t 8 dev/numericRecipe/check.jl [elastic2D_OPT3|elastic2D_OPT5|elastic3D_OPT3 ...]`
