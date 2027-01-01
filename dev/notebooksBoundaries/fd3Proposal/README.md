# Correction of FD3 (`src/elasticWave2D.jl`)

**Applied to `src/` on 31 Dec 2026 with the OK of N. Fuji.** Below, "src" is the version before.

* `elasticWave2D_before.jl`: the version before the correction, kept for the comparison.
* `check.jl`: old and new side by side, about 1 min 30 s, without loading flexOPT.

## Change

Same three-point, three-level explicit scheme and same calls. Only the discretisation of div(σ) changes.

* Before: strains and divergence by differences over 2 Δx, so the void (u = 0) enters the strains at the surface and
  neighbouring nodes do not talk to each other.
* Now: the strain energy is summed cell by cell with compact differences, and the forces are its derivatives. A cell
  works only if its four corners are material. Inside, it is the conventional three-point scheme, with the mean of the two
  nodes for the materials. At the surface σ·n = 0 follows from the missing cells, and the nodal mass is halved.
* `add_ricker_source!(...; source_kind=:force)` uses that nodal mass: a force on a surface node gives twice the
  acceleration it gave before.
* One more array in the state (`σzx`), a node attached to no complete cell stays at rest.

The free surface passes through the outermost material nodes. A relief is still made of stair steps: the ghosts stay the
standard, FD3 only becomes a correct conventional reference. FD3 is modified in the full space as well: its curves in the
existing benchmarks will change.

## Results of `check.jl`

Exact Rayleigh packet after 3 wavelengths, raw difference (points per wavelength):

| | 12 | 24 | 48 |
|---|---|---|---|
| src, flat | 54.7 % | 61.4 % | 64.3 % |
| corrected, flat | 20.6 % | 7.0 % | 1.9 % |
| corrected, 45° stair steps | 15.7 % | 5.6 % | 2.2 % |
| corrected, 20° stair steps | 23.0 % | 12.1 % | 6.3 % |
| src, 20° stair steps | - | 276 % | - |

For comparison at 24 points, flat: convFD3 with ghosts 4.1 %, OPT3 with ghosts 2.2 % (`../rayleigh2D.jl`).

* Operator on a small random medium (velocity contrasts, a fluid patch, rough surface): symmetric to 6e-17 and all ω² real
  positive, (ω dt)² at most 0.26 for a limit of 4. In `src/` the asymmetry is 27 % and some ω² are complex.
* 20 000 steps in a closed box with a rough surface: `src/` blows up (1e10 after 5000 steps), the proposal stays bounded
  (0.98 / 0.15 / 0.14 / 0.14 by quarter).
* Force on one node: in `src/` all the energy stays on one node out of four, with a peak 4.2 times that of the proposal,
  which shares it equally.
* Cost: about twice the time per step (49 ms instead of 26 ms for 1000 x 1000 nodes on 4 threads).

Not done: runs of the notebooks and dev/ scripts with the corrected file (except those listed in `../README.md`), comparison with SPECFEM2D.
