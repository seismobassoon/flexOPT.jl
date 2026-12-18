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

## 18 Dec 2026 — 9-point predictor for OPT5 in 2-D (owner's question)
`FLEXOPT_PREDICTOR=near` in dev/stencilKernel/lumpedMarch.jl (near9 in 2-D, as near27 in run3D.jl);
`FLEXOPT_DUMP_AR` dumps A_r. tilt0, OPT5, Δx = 500 m (errors deep/shallow vs SPECFEM2D):
* ρ(I − QA), CFL 0.6: centre 0.69, near9 + 1 sweep 0.34, + 2 sweeps 0.20 (CFL 0.9: 0.61 / 0.25 / 0.15).
* centre k=2: 0.93/0.69 % (CFL 0.6), stable up to CFL 0.9 (1.42/0.81 %).
* near9 k=2: 2.15/0.82 %; near9 k=1: 17.4/7.9 % (1 sweep), 4.0/1.5 % (2 sweeps); near9 k=2 blows up at CFL 0.9.
* LU (exact scheme): 2.5/0.7 % at every CFL ≤ 0.6 (also 2.48 % at CFL 0.07), grows at 0.75, blows up at 0.9.
  lumped4/8 converge to it (2.5 %).
So in 2-D the better predictor only converges faster to the exact OPT5 scheme, which is less accurate on
the deep line and less stable than the centre k=2 march; the gap does not close as Δt → 0 (CFL 0.07:
lumped2 0.62 % vs LU 2.48 %), i.e. it is a spatial effect: k=2 with the centre lumping acts like a partly
lumped mass operator. Open: why the exact OPT5 scheme is worse on the deep line (mass/stiffness balance?).
Outputs: helpers/cmame/outputs/cost/near9_study/ (kept out of the cost table).
