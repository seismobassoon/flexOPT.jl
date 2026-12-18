# timeW — the test function W in time (18 Dec 2026)

Owner (18 Dec, 01:43): show with an equation containing a first time derivative (advection 2D +
time, or velocity and acceleration together) that the hat is not always the right W in time, and
that W is free in flexOPT. No src/ change: the equations are added by method extension.

* `timeW_equations.jl` — `1DadvectionTime`, `2DadvectionTime`, `1DtelegraphTime`;
  `timeW_recipe(eq, n; Wspace, Wtime)` (strong form, 3 points per dimension, orderB −1 = box,
  1 = hat, exact fractions).
* `timeW_study.jl` — periodic marches (mode by mode = implicit 3-level march by FFT) against the
  exact solution of every Fourier mode; dispersion of the telegraph. Output `recipes.log`,
  `timeW_results.csv`, `timeW_traces.csv`, `timeW_telegraph_beta.csv`,
  `timeW_telegraph_dispersion.csv`, `timeW_study.log` (≈ 3 min).
* `timeW_figure.jl` — `../paper_figures/fig_timeW.{pdf,png}`.

## Results
* Recipes: box in time = Simpson (1,4,1)/6 mass ⊗ central difference; hat = (1,10,1)/12.
* 1-D advection (ν = 0.5, 6 λ): box/box order 4 (2.7e-5 at 64 ppw); hat/hat, box-x/hat-t,
  hat-x/box-t all order 2 (8e-3 … 3e-2 at 64 ppw).
* 2-D advection 30° (3 λ): box 9.4e-2 / hat 0.84 at 6 ppw; 3.0e-4 / 4.8e-2 at 24 ppw.
* Theory: on 3 points ∫W ũ' − ∫W u' = (1/6 − M₂/2) u''' → box (M₂ = 1/3) for first derivatives,
  hat (M₂ = 1/6) for second derivatives.
* Telegraph ü + γu̇ = c²u'' (space hat, time W = (1−β) hat + β box, M₂ = (1+β)/6): leading
  residual s³/12 [γ − β(s+γ)], smallest at β = 2ζ² (ζ = γ/2ck); gain √(1−ζ²) only when
  underdamped; overdamped slow mode: box, factor ≈ 2. Dispersion confirms (best β 0.18 / 0.5 /
  0.98 for ζ = 0.3 / 0.5 / 0.7). Marches with ζ ≥ 1 are dominated by the stiff fast mode
  (sΔt ~ −1 … −8, not resolved by any 3-level scheme), hence only the dispersion in the paper.
