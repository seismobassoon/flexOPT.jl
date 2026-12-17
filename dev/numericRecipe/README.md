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

## Status (17 Dec 2026, afternoon)
* The slow part was the moment contraction (`windowContraction!`, P²·L² loops per α on the CPU),
  not Symbolics: affine and symbolic took the same time (3-D OPT3: 375 s each). On the CPU it is
  now two matrix products per α (`_windowContractionBLAS!`), equal to the kernel to 2.5e-15
  (`CHECK_CONTRACTION=1 julia ... check.jl`); `FLEXOPT_CONTRACTION=kernel` restores the loop.
* 3-D OPT5 recipe: 4 min (peek.jl: 308 s on 2 threads), 29 MB (symbolic: 188 MB, > 6 h;
  kept in data/semiSymbolic/symbolic_backup_20261217/).
* 3-D OPT5 --tiny: selfCheck 7e-14; implicit (BiCGStab) stable, 13 it/step; lumped
  predictor-corrector (k = 2) blows up at step 92 even at CFL 0.06 (open question).
  Memory 15 GB for the tiny case: 500 m flat3D likely > 64 GB.
* Explicit march, 3-D OPT5 (owner's idea, 17 Dec): the centre-lumped predictor diverges
  (ρ(I - QA) = 1.23: residual ×16 per step, blow-up at step 92). Moving every entry of a row to
  the nearest of the 27 points around the node (row sums kept, "near27") gives ρ = 0.13 with the
  exact inverse, 0.40 with 2 block-Jacobi sweeps (`predictor.jl` on the dumped A_r of --tiny;
  plain truncation to 27 points with the rest at the centre: ρ = 119). In run3D.jl:
  `FLEXOPT_PREDICTOR=near27 FLEXOPT_P27_SWEEPS=2`. --tiny, 2 corrections: stable, residual 5e-6,
  traces = BiCGStab(1e-10) to 0.9 % (L2), march 1.5 s vs 4.1 s.
