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
* 2026-12-30: Julia 1.13.4 installed in the cloud (conda-forge). flexOPT loads on 1.13 after updating
  DIVAnd 2.7.12 → 2.7.14 in `Manifest-v1.13.toml`, since replaced by `Manifest.toml` (2.7.12 defines a function named `include`, which
  1.13 refuses) and `SHA = "0.7.0, 1"` in the compat of `Project.toml` (SHA is 1.0 in 1.13). Symbolics
  stays at 6.58.0, so recipes are unchanged; `Manifest-v1.12.toml` was not touched.
  The Pluto lab is now one notebook per task (`application/InverseLab/pluto/00_…` to `10_MonEquation.jl`);
  each was run on 1.13 twice: as a script (mock `@bind`, every « Lancer » on) and in Pluto itself
  (default values), with no error. Checks: adjoint/finite differences = 1.0000000027 (SH div, q = (40, 25));
  6 iterations J/J₀ = 0.43 (Gauss-Newton, 172 simulations), 0.61 (L-BFGS, 48), 0.72 (gradient, 102);
  SeLFiE logistic classifier 86 % on the test set (120 models).
  `helpers/exportRecipeJSON.jl` now reads `AffineCoefficientRecipe` coefficients (what the current engine
  builds for a new equation, as in `10_MonEquation.jl`); stored recipes are unchanged.
  `test/runtests.jl` (quick level) on Julia 1.13.4 with the new manifest: 54/54 passed, RESULT: PASSED
  (only the optional extension IJuliaPythonCallExt failed to precompile in the cloud: no Python there).
* 2026-12-30 (later): 08_Mars.jl extended (sliders with the CMB depth, 1-D Fréchet kernels, regularised Gauss-Newton with
  posterior σ / resolution / L-curve, full SH + P-SV waveforms) on `MarsCore.jl`, a port of the web lab's Mars core and of its
  new polar finite-difference code. Checked on 1.13.4: same arrival times, mass, C/MR² and neutrino counts as the JavaScript
  (to the printed digits); ∫K = finite differences for P, S, PP, ScS; FD peak times within 6–12 s of the ray times (pulse
  shape and 2-D phase), move-outs equal; normal quality (Δr 12 km) 6 s on 2 cloud cores. Script run (every « Lancer » on) and
  Pluto run: no error; neutrinos + geodesy alone resolve the CMB depth (R = 1.0) and not the velocities (R = 0) without picks.

## Open questions

* Δ = (1, 1, 0.5) in grid units for every time recipe (CFL handled in the browser by scaling the
  material). Enough for the lab, or one Δt per PDE?
* Does `PDECoefFinder` accept ∂xμ·∂xu written explicitly (`expanded`)? The 1-D hetero gallery entry
  produces the same term after expansion, so it should.
* Elastic `expanded` uses `Symbolics.expand_derivatives` on the traction: check that it keeps
  ∂x(λ), ∂z(μ) as material derivatives and does not try to differentiate the fields' arrays.
* Static / Helmholtz recipes use `pointsInTime = 1`, `orderBtime = 1` (as `application/Outputs_1D`).

## mars1D — reference waveforms of the lab's 1-D Mars (2026-12-30, N. Fuji's choice: « 2 »)

`mars1D/marsDSM.jl`: the lab's Mars (`application/InverseLab/pluto/MarsCore.jl`, layers linear in radius) → planet1D model
(one zone per layer, a + bξ), then the DSM-type solver of `dev/spherical1Delastic/lib` (OPT3, sparse LU per (ω, l), P-SV with
the fluid core in q = P/ω, SH in the solid shell) and the pole disk of `dev/spherical1DelasticKernel/lib`
(`computeSGTDisk(...; family = :moment | :force)`) at the exact source radius, on a θ grid holding every station exactly, as
the reference of `dev/moonRSGT` (moonCheck). `mars1D/env.jl` loads it (each src/ module only if not loaded yet, so it works
after the Pluto lab's LabSetup.jl); the helpers moonSystems / moonLmaxOf / moonTimeSeries of `dev/moonRSGT/lib` are reused.
Quakes: double couple; impacts: vertical force at the surface. Notebook: `application/InverseLab/pluto/08b_MarsFlexOPT.jl`.

Checks (`mars1D/check.jl`, Julia 1.13.4, cloud, 1 thread; start model, S1222a → InSight, Δ = 37.02°, f ≤ 1/30 Hz, tlen 3276.8 s):
* h = 10 km: 110 frequencies, l ≤ 415, 513 P-SV / 164 SH radial unknowns, 47 s; h = 5 km: 60 s;
  relative L2 h 10 vs 5: Z 3.3e-2, R 3.7e-2, T 2.1e-3 (raw velocity traces);
* onsets (30 % of the window maximum, Gaussian source time function centred on t = 0, half-duration 15 s): P on Z 266 s for a
  ray time of 275.8 s, S on T 478 s for 489.2 s, i.e. the half-pulse lead expected;
* impact S1094b (vertical force): |vT|/|vZ| = 3.5e-16;
* the 2-D slice of the playground (MarsCore.fdRun) has numerically slow surface waves: peak of Z at 37° (S1222a) 1126 s at
  Δr = 12 km, 945 s at 6 km, against ≈ 830 s here; its body waves are on time.
* first build of the OPT3 spherical recipes ≈ 2 min, then read from data/semiSymbolic (systems 25 s with compilation).

Note: `dev/moonRSGT/env.jl` does not include `dev/spherical1Delastic/lib/stiffnessMass1D.jl` (nor `bandedSolve1D.jl`), which
`elasticGlobalSystem` now needs (`stiffnessMassSets` undefined); not changed here (N. Fuji's sub-project), `mars1D/env.jl` has them.

Open questions: compute the hidden Mars data with this solver (then a real waveform inversion on them); attenuation (Q) of the
lab's Mars; a vertical force or an explosion for impacts.
