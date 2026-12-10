# dev/inverseLab_jan2027 — operators of the M2 "Problème inverse" lab (flexOPT Lab)

Claude-authored. `src/` is not touched.

## Plan

1. **Lab PDEs** (`helpers/labEquations.jl`): 7 PDEs × 3 forms = 21 entries, added as new methods of
   `flexOPT.famousEquation` (dispatch on `Val`), so `famousEquations("lab2D_SH_div")` works without
   editing `src/motorsOPT/famousEquations.jl`.
   PDEs: SH/acoustic, GPR (Maxwell TE), diffusion, advection–diffusion, Helmholtz (frequency),
   elastostatics (InSAR), P-SV elastic.
   Forms, so that students see what the derivatives of the material variables do:
   * `div` — ∇·(μ∇u): outer divergence integrated by parts in the weak form;
   * `expanded` — μ∇²u + ∇μ·∇u: same physics, ∇μ through the Taylor expansion of μ;
   * `frozen` — μ∇²u: the playground form. Different physics when μ varies (wrong reflection
     coefficients); symmetric only for the 1/μ-weighted inner product, so G(A,B)/G(B,A) = μ(B)/μ(A).
2. **famousOperators** (`helpers/famousOperators.jl`): a small committed library of recipes that
   are used all the time, stored in `helpers/famousOperators/<name>.jld2` plus a readable
   `manifest.toml` (parameters, date, Julia version, git commit, engine hash, size, value hash,
   last verification).
   * Every load compares the engine hash (motorsOPT, compactSymbolicFunctions, batchSymbolics)
     with the current sources and **warns** if it changed. Nothing is rebuilt silently.
   * `verifyFamousOperators()` rebuilds and compares every coefficient numerically (same
     pseudo-random value for each node symbol); `replace=true` overwrites after you have looked.
   * Budget: warning above 5 MB per entry (git space is limited).
3. **JSON export** (`helpers/exportRecipeJSON.jl`): each recipe → monomials in the node material
   values, for the browser lab (`application/Playground/web/operators/`).
4. **Web lab**: generic predictor–corrector time march (time equations) and banded LU
   (frequency / static) in JS, reading the JSON; PDE × form menu; reciprocity, Born vs adjoint;
   downloads. Comes after steps 1–3 are validated.

## Running (from the repository root)

```sh
julia --project=. dev/inverseLab_jan2027/run.jl equations
julia --project=. dev/inverseLab_jan2027/run.jl operators        # builds 21 recipes once (CPU, Float64)
julia --project=. dev/inverseLab_jan2027/run.jl status
julia --project=. dev/inverseLab_jan2027/run.jl export
julia --project=. dev/inverseLab_jan2027/run.jl check
julia --project=. dev/inverseLab_jan2027/run.jl verify           # from time to time
FLEXOPT_LAB_ONLY=SH,helmholtz julia --project=. dev/inverseLab_jan2027/run.jl operators
```

`check` uses the exported Helmholtz stencils (ω = 0, so ∇·(μ∇u)):
* u = x with μ = 1 + 0.1x must give 0.1 for `div` and `expanded`, and 0 for `frozen`;
* the assembled operator must be symmetric for `div` (and, to discretisation error, `expanded`), and not
  for `frozen` (only after weighting by 1/μ).

## Status

* 2026-12-09: code written in the cloud **without running Julia** (none available there). First run
  on the Mac expected to surface small API mismatches; report the first error.

## Open questions

* Δ = (1, 1, 0.5) in grid units for every time recipe (CFL handled in the browser by scaling the
  material). Enough for the lab, or one Δt per PDE?
* Does `PDECoefFinder` accept ∂xμ·∂xu written explicitly (`expanded`)? The 1-D hetero gallery entry
  produces the same term after expansion, so it should.
* Elastic `expanded` uses `Symbolics.expand_derivatives` on the traction: check that it keeps
  ∂x(λ), ∂z(μ) as material derivatives and does not try to differentiate the fields' arrays.
* Static / Helmholtz recipes use `pointsInTime = 1`, `orderBtime = 1` (as `application/Outputs_1D`).
