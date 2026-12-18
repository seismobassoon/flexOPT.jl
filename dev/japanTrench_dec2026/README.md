# dev/japanTrench_dec2026 — water as a real fluid (started 2026-12-17)

Follow-up of `dev/japanTrench_nov2026` (where the ocean was air or a load). Goal: a fluid ocean
coupled to the solid Earth in the OPT3 frequency-domain elastic operator, validated against the
exact layered solution before any 3-D Japan Trench run, and written as reusable pieces that could
later move into `src/` (only with Nobuaki's OK, see "API proposal").

    julia --project=. -t auto dev/japanTrench_dec2026/run.jl column

## Stage `column` (stages/column.jl)

Ocean column: 4 km of water over a layered crust (interfaces 15.5 and 24.5 km), plane P wave of
horizontal slowness p = 0.06 s/km from a source sheet at 45 km. 3-D OPT3 operator
(`3DsismoFreqIsoHetero`) on a 4 × 4 column with Bloch-periodic sides (u(x + L) = u(x) e^{−iωpL}),
which for a laterally homogeneous stack is the exact 3-D plane-wave problem. Bottom sponge
60 → 560 km. 38 frequencies (1/256 … 38/256 Hz). Exact reference: Knopoff global matrix (port of
`dev/japanTrench_nov2026/obs1d.py`). Ratios ocean / no ocean at the sea floor remove the source.

Three ways to put the ocean in:
* `water`  — water as μ = 0 in the same operator (displacement formulation), no special treatment
  at the sea floor;
* `waterI` — two operators (solid below, water above), each row taken from its own region, and
  explicit sea-floor rows: σxz = σyz = 0, σzz(solid) = λw ∇·u(water), one-sided 2nd order on each
  side (tangential slip free);
* `load`   — no water, σzz = ω² ρw h uz at the rock top.

Results (v5, rows from helpers/flatSurfaceRows.jl; identical to the inline v4 to the printed digits, max over frequencies of | |ratio OPT3| − |ratio exact| | / max |ratio|):

| case | dx = 1 km | dx = 0.5 km |
|---|---|---|
| water, μ = 0 in one operator, uz / ux | 74 % / 28 % | 54 % / 16 % |
| water + explicit sea-floor rows, uz / ux | 9.2 % / 4.2 % | 2.9 % / 2.9 % |
| load, uz / ux | 0.3 % / 0.4 % | 0.6 % / 0.6 % |

* The water reverberation (dip of the sea-floor uz at c/4h = 0.094 Hz, ratio down to 0.05) is
  reproduced with the explicit interface; with μ = 0 in one operator the resonance is shifted and
  does not converge at a useful rate: the OPT3 stencil across the μ jump does not impose zero
  shear traction and free slip. This is the expected limitation noted in the paper ("do not claim
  a general coupled cut-cell solver until demonstrated"): the sea floor needs its own rows.
* Load approximation: good to 1 % of its own exact solution, but its ratio stays within
  0.92–1.05 while the fluid ratio drops to 0.05 at c/4h (no water resonance): valid at low frequency only,
  consistent with Fernando et al. (2020) (load fine above ~20 s period).
* Run time: ~2 min per case at dx = 0.5 km (54 000 unknowns, 38 frequencies, one LU each).

Bugs found on the way: v1 sponge 40 km reflected at low frequency (now 500 km); v2 sign of the
load term (z up: σzz − ω² m uz = 0 in the row's convention).

## Reusable pieces: `helpers/flatSurfaceRows.jl` (module FlatSurfaceRows)

* `topSurfaceRows(shape, :solid | :fluid, λ, μ; ω, mload, interior)` — free surface (σ·ẑ = 0), load
  surface, or fluid surface with p = 0.
* `fluidSolidInterfaceRows(shape, kI, λs, μs, λw; interior)` — flat sea floor at level kI.
* `regionRows(shape, below, above, kI)` — rows from two operators.
* `replaceRows(A, S, rows)`, `blochFold(shape; phaseX, phaseY)`.
`dev/geodynamica_dec2026/stages/insar.jl` still has its own `tractionTopRows` (same maths, real
arithmetic): to switch to the helper at its next rerun.

## Stage `up` (stages/up_tests.jl) — pressure in the fluid, displacement in the solid (2026-12-18)

Module **`src/fluidSolid/fluidSolidUP.jl` (FluidSolidUP)**, 2-D and 3-D (installed in src on 18 Dec with
Nobuaki's OK, decision card "Installer le couplage fluide-solide u + P dans src ?"; stand-alone module like
src/sonification.jl, NOT included by flexOPT.jl -- `include("src/fluidSolid/fluidSolidUP.jl"); using
.FluidSolidUP`). The 2-D prototype `helpers/fluidSolidUP2D.jl` now only forwards to it. Built from the
OPT3 recipes `2DsismoFreqIsoHetero` / `3DsismoFreqIsoHetero` only: with λ = −a, μ = a the (ux, ux) block is the scalar Laplacian −a∇², so the
Helmholtz operator for p comes from the same recipe (`scalarBlocks`); the solid uses `elasticBlocks`.
Unknowns block layout (p, u…) on every node, z the last axis; rows (CartesianIndex arguments): `:pDir`,
`:pNeu`, `:pCopy`, `:uPin`, `:free` (+ normal spring), `:iface` (σxz = σyz = 0, σzz + p = 0,
∂z p − ρ ω² uz = 0), `:ifaceRigid`. `upOperator` drops the stored zeros of dead rows (`dropzeros!`);
`UPSolver` / `upSolve!` = identity rows removed, row + column equilibration, METIS LU, symbolic reuse.

| test | result |
|---|---|
| closed air channel 10 cm, rigid walls | peaks 1720, 3430 Hz (expected 1715, 3430), no spurious peak (displacement fluid: a dozen) |
| ocean column, 2-D Bloch, u + P vs exact | uz 8.7 % (dx 1 km) → 2.0 % (0.5 km); ux 3.7 → 2.8 % |
| ocean column, 3-D Bloch (6 × 6 × Nz), u + P vs exact | identical: uz 8.7 → 2.0 %, ux 3.7 → 2.8 % (displacement water with interface rows, stage column waterI: 9.2 → 2.9 %) |
| flute (dev/geodynamica_dec2026 flute v6) | harmonic series 284.5/569.1/852.8/1140.7 Hz, no spurious mode; silver wall ≤ 0.5 % |

v2 (src module, 2-D + 3-D): the 2-D numbers are those of v1 to all printed digits. Run time: 4 min for
the whole stage (3-D: 25–50 s per case and resolution, 38 frequencies). Solver lesson (flute, 1.7e5 unknowns): UMFPACK's default COLAMD
ordering fills the coupled factors to 2.2e8 (60 s/frequency, and a malloc crash on the second LU);
METIS ordering (`control[UMFPACK_ORDERING+1] = UMFPACK_ORDERING_METIS`): 1.7e7, 2 s. Row + column
equilibration keeps the residual at 1e-10.

## API for src/ (u + P: DONE 18 Dec, see stage `up`; items 1–2 still open)

1. `src/fluidSolid/` (new): the helper functions above, generalised from a flat level to a cut
   sea floor (bathymetry): interface nodes from a level set, one-sided stencils along the normal.
2. A `famousEquations` entry for the coupled problem, e.g. `eq_3DsismoFreqFluidSolid`: unknowns
   (ux, uy, uz) in the solid and P in the water (or u in both, as here), with the region masks as
   material fields, so that `geoRecipe` builds both stencils once.
3. P formulation in the water: needed, not optional — now implemented and validated in 2-D
   (helpers/fluidSolidUP2D.jl, stage `up`): proposed src form below. The displacement formulation (μ = 0) passed
   here only because the Bloch column leaves no room for its spurious modes; in a 2-D air channel
   (dev/geodynamica_dec2026 flute, 18 Dec) it shows spurious slow resonances (a dozen peaks below
   the true closed-pipe mode). A 3-D Japan Trench ocean in displacements would suffer the same.

4. Concrete proposal (u + P): `src/fluidSolid/fluidSolidUP.jl` with `scalarBlocks`, `elasticBlocks`,
   `upOperator(grid, ω, …)` and a row vocabulary (Dirichlet / Neumann / interface / free / spring), 2-D
   first, then 3-D (same rows with σyz); default LU with METIS ordering + equilibration. No new
   famousEquations entry needed for 2-D (the scalar block is taken from 2DsismoFreqIsoHetero); for
   3-D, the same trick with 3DsismoFreqIsoHetero. Approved and installed 18 Dec (2-D and 3-D).

## Paper

Paragraph "A first test: the ocean column" + figure `fig:oceanColumn` in "How much physics do we need?" (2026-12-18);
u + P sentences (channel, 2-D column) added to it the same day.

## Next

Japan Trench 3-D with water as p and the bathymetry as cut cells: the interface rows of FluidSolidUP
are for a horizontal interface; a sloping sea floor needs rows along the local normal (level set),
the next extension of src/fluidSolid (to be proposed before writing).

## Open

* Bathymetry (non-flat sea floor) — the 3-D Japan Trench with real water needs it, and dx ≤ 1 km
  near the trench: at the tiny/coarse grids of japanTrench_nov2026 (dx 8–10 km) the water is less
  than one cell thick, so the 3-D run cannot resolve it there.
* p ≠ 0 tested only for one slowness; S-wave incidence not tested.
