# flexOPT Lab — version Pluto (application/InverseLab/pluto)

Claude-authored, Dec. 2026. Nothing in `src/` is touched.

* `InverseLab.jl` — the Pluto notebook (6 parts: look at the OPT weights, forward simulation,
  reciprocity for the three forms, Fréchet kernel adjoint vs finite differences, small SH waveform inversion,
  and « Mars, bon courage ! »: raw data of a hidden Mars to invert by oneself).
* `InverseLabCore.jl` — ~300 lines: assembles the real OPT recipes (`helpers/famousOperators.jl`,
  via `recipeToDict` of `helpers/exportRecipeJSON.jl`) as sparse matrices, 3-level time march
  `A₊uⁿ⁺¹ + A₀uⁿ + A₋uⁿ⁻¹ = sⁿ` (A₊ factorised once, so implicit OPT time slices are fine),
  exact discrete adjoint (transpose of the space-time system), gradient from the recipe monomials.
  Frequency / static: `K u = s` with `\`.

## Run
```sh
cd <flexOPT>                       # the repository root
julia -e 'using Pkg; Pkg.add("Pluto")'      # once, in your default environment
julia -e 'using Pluto; Pluto.run()'         # then open application/InverseLab/pluto/InverseLab.jl
```
The first open creates `application/InverseLab/pluto/plotenv` (PlutoUI + Plots) and stacks it on the
flexOPT project; the recipes are read from `helpers/famousOperators/` (run
`julia --project=. dev/inverseLab_jan2027/run.jl operators` once if they are not there).
If the notebook is not inside the repository, set `ENV["FLEXOPT_DIR"]`.

## Status
* Written in the cloud **without running Julia**. The adjoint algebra (index shifts, transposes,
  gradient from the monomials) was checked with a line-by-line numpy port on hand-made div/frozen
  stencils: adjoint = finite differences to 1e-8, reciprocity 5e-15 (div) and ratio μ(B)/μ(A) (frozen).
* Not yet checked: the stability of each OPT recipe with its Δt = 0.5 (the time march stops with a
  clear message if it blows up — first-order equations (diffusion, advdiff) with 3 time levels are
  the suspects), and the material ranges in `LAB_DEFAULTS`.
* Boundary conditions edge by edge (29 Dec 2026): `LabGrid(nx, nz, pad, (top=…, bottom=…, left=…, right=…))`
  with `:fixed` (u = 0), `:free` (∂u/∂n = 0 by an even ghost node: the stencil is mirrored across the edge;
  one-field equations only — elastic/static free surfaces need `src/cutCells/ghostBoundaries.jl`) and `:absorbing`
  (sponge frozen from the homogeneous model). Default as before: top u = 0, the three others absorbing.
  The mirror was checked in Python on a 5-point stencil: identical to the image-source solution (1e-15),
  constant vector in the kernel with four free edges. Not yet run in Julia.
* Part 6 reads `mars_pluto_data.zip` (next to the notebook, or from `MARS_DATA_URL`); the data and the answer key
  are produced by `lab-mars-core.js` of the web lab (hidden seed). The answer key is not in the repository.
