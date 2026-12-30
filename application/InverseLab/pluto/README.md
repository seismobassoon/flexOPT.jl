# flexOPT Lab — version Pluto (application/InverseLab/pluto)

Claude-authored, Dec. 2026. Nothing in `src/` is touched. One notebook per task of the web lab
(https://seismobassoon.github.io/lab/), same numbering, plus one to write your own equation.

| notebook | content | needs flexOPT |
|---|---|---|
| `00_Bayes.jl` | 0a speed camera (Doppler, posterior, marginal), 0b rejection and Metropolis–Hastings, 0c conditional realisations (the « film »), 0d genetic algorithm for the Christmas train ticket (with the true optimum by exhaustive search), 0e all Gaussian → least squares and Gauss–Newton linearisation, L2 / L1 / L∞ against the law of the noise (1000 repeated experiments), waveform / travel-time / envelope misfits of a pulse radar (cycle skipping, travel time then waveform) | no |
| `01_TomographieRais.jl` | straight-ray tomography on a picture: G (exact Siddon lengths), damped least squares, eigenvalues of GᵀG, TSVD, resolution matrix, checkerboard, L-curve | no |
| `02_Simulation.jl` | the seven lab PDEs × three forms with the stored OPT3 recipes, stencil weights, boundary conditions edge by edge | yes |
| `03_Reciprocite.jl` | G(A, B) against G(B, A) for div / expanded / frozen | yes |
| `04_NoyauFrechet.jl` | adjoint gradient against finite differences, kernel map | yes |
| `05_ProblemeInverse.jl` | small SH waveform inversion (data with the div form, inversion with the chosen form, noise) | yes |
| `06_Validation.jl` | checkerboard test with the same inversion | yes |
| `07_Optimiseurs.jl` | gradient descent, L-BFGS and Gauss-Newton (full Jacobian) on μ blocks: cost in simulations, Hessian | yes |
| `08_Mars.jl` | the hidden Mars: raw waveforms, neutrino counts, mass and moment of inertia (`mars_pluto_data.zip`); model sliders (CMB depth included); 1-D Fréchet kernels (times, neutrinos, mass, inertia) with checks; regularised Gauss-Newton with posterior σ, resolution, correlations, L-curve; full SH and P-SV waveforms in a polar slice (`MarsCore.jl`; source Mrr, explosion or Mrr − Mθθ; P/S split snapshots) | no |
| `08b_MarsFlexOPT.jl` | reference waveforms of the same 1-D Mars with flexOPT's 1-D spherical solver (`dev/inverseLab_jan2027/mars1D/marsDSM.jl`: OPT3, LU per (ω, l), P-SV + fluid core and SH, point source, real event → InSight geometry): record sections along the great circle, traces at InSight, comparison with the 2-D slice, finite-difference waveform Fréchet derivative for the CMB depth | yes |
| `09_SeLFiE.jl` | SeLFiE: families of models, data attributes, logistic classifier, Bayes factor and in/out-of-cloud check for a mystery model; FWI image beside it | yes |
| `10_MonEquation.jl` | write your own PDE as a `flexOPT.famousEquation` method in a cell, build its OPT recipe (`makeOPTsemiSymbolic`), simulate it | yes |

Shared files: `MarsCore.jl` (the 1-D Mars of 08: rays, neutrinos, mass and inertia, kernels, polar finite differences; a port of the web lab's lab-mars-core.js and lab-mars-fd.js), `LabSetup.jl` (preamble of the flexOPT notebooks: environments, flexOPT, lab equations,
stored recipes, `labRecipe(pde, form)`), `InverseLabCore.jl` (assembly of the OPT recipes as sparse
matrices, 3-level time march, exact discrete adjoint, gradient).

## Run
```sh
cd <flexOPT>                                  # the repository root
julia +1.13 -e 'using Pkg; Pkg.add("Pluto")'  # once, in your default environment
julia +1.13 -e 'using Pluto; Pluto.run()'     # then open application/InverseLab/pluto/<notebook>.jl
```
* Notebooks 00, 01 and 08 are self-contained: Pluto's own package manager installs PlutoUI and Plots.
* The others include `LabSetup.jl`, which activates flexOPT's environment (Manifest-v1.13.toml on
  Julia 1.13, Manifest-v1.12.toml on 1.12) and stacks `plotenv/` (PlutoUI + Plots) next to the notebooks.
  If the notebook is not inside the repository, set `ENV["FLEXOPT_DIR"]`.
* The recipes are read from `helpers/famousOperators/` (`famousOperator(name)` builds and stores a
  missing one once).

## Status
See the commit message and `dev/inverseLab_jan2027/README.md` for what was run where.
