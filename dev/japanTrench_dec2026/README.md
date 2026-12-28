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
src/sonification.jl; since 18 Dec 09:30 (decision card "Oui, les deux") included and exported by
src/flexOPT.jl: `using .flexOPT` gives FluidSolidUP, UPGrid, upOperator, UPSolver, upSolve! …). The 2-D prototype `helpers/fluidSolidUP2D.jl` now only forwards to it. Built from the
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

v3 (module loaded through flexOPT.jl): identical to v2 to all printed digits; `using flexOPT` (package
precompilation) loads it. v2 (src module, 2-D + 3-D): the 2-D numbers are those of v1 to all printed digits. Run time: 4 min for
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

## Stages `cut` and `tilt` — sea floor as a cut interface (2026-12-18, option A)

`src/cutCells/cutCellOperators.jl` now accepts static / frequency recipes (Nobu's OK, decision card 09:03
"A : cutCells en fréquence (src)"): no time coordinate, every stencil point on the one level, time factor 1;
time-marching recipes untouched -- cut rows of the 2-D elastic time recipe on a tilted plane are bit-identical
to the previous version (64 rows, max difference 0), freeEnd1D self-check 5e-16. Self-check of the uncut rows
on 2DsismoFreqIsoHetero (weak form, weak_operator_optimized): 6e-16.

`helpers/fluidSolidCut.jl` (module FluidSolidCut, candidate for src/fluidSolid): cut rows on each side (solid −,
water +, the scalar block from the elastic recipe as in FluidSolidUP), interface terms (1/dx)∫_Γ w p n (solid rows)
and (ω²/dx)∫_Γ w u·n (water rows, after /ρf), Γ = zero set of φ on the Kuhn simplices (the cut-moment geometry),
multilinear trial values (extended corners from sliverAggregation), slivers aggregated on both sides, optional
sponges in both media. 2-D tested; the 3-D Γ quadrature (triangles, degree-5 rule) is written, not yet run.

* `cut` (stages/cut_tests.jl): the 2-D Bloch ocean column with the sea floor η cells below a grid line, vs the
  exact solution for that depth (the "none" reference uses the cut free surface at the same depth):

| | η = 0 | η = 0.3 | η = 0.6 |
|---|---|---|---|
| dx 1 km, uz / ux | 2.1 / 1.1 % | 2.0 / 1.1 % | 3.4 / 1.5 % |
| dx 0.5 km, uz / ux | 1.8 / 2.3 % | 1.9 / 2.1 % | 1.8 / 1.8 % |

  (strong :iface rows on a grid line: 8.7 / 3.7 % at 1 km, 2.0 / 2.8 % at 0.5 km.) The ~2 % at 0.5 km is the
  same level as the strong rows: a floor common to both (sponge / Bloch column), not the interface.
* `tilt` (stages/tilt_tests.jl): water over rock, interface through the centre of a ±60 km box, point force 15 km
  below, the whole configuration rotated by 10° and 20°, compared with θ = 0 (complex frequency ω − 0.15i so the
  unrotated box edges are not seen); rock-only and water-only boxes give the anisotropy of the volume operators.
  Max over 11 receivers, per frequency 0.1 / 0.2 / 0.3 Hz:

| | dx 1 km | dx 0.5 km |
|---|---|---|
| u (2 km below the floor), 20° | 1.0–2.7 / 7.2 % (un 0.3 Hz) | 0.8–1.7 % |
| rock only, 20° | 1.2–6.0 % | 0.6–1.8 % |
| p (2 km above), 20° | 2.0 / 8.4 / 25.9 % | 0.9 / 1.7 / 3.8 % |
| water only, 20° | 1.4 / 5.4 / 13.8 % | 0.3 / 1.1 / 2.6 % |

  The interface adds nothing measurable to u beyond the rock's own anisotropy, and about 1.3–1.5× the water's own
  anisotropy to p; both converge (p at 0.3 Hz, 5 → 10 points per water wavelength: 26 → 3.8 %).

## Stage `trench` — Japan Trench section with a real ocean (2026-12-18)

stages/trench.jl: E-W profile at 38.3°N, 142.2–144.32°E (GMT earth_relief 15″, cached grid of data/topoViaGMT, mean of
its 6 rows; water 0.7 → 7.3 km), sea floor as the cut interface of helpers/fluidSolidCut.jl, rock = the 1-D layers of
COL by depth below sea level (no slab, no sediments: a demonstration of the water, not a trench model), plane P wave
from below (p = 0.06 s/km, sheet at 45 km, tapered inside 25 km lateral sponges), complex frequency ω − i ln100/256,
31 frequencies 0.031–0.148 Hz, sea-floor u along the profile every 5 km. Figure `outputs/trench_section.png`
(raw traces, water vs no water, 2-D dx 0.5 km).
* 3-D strip (4 cells periodic in y) vs 2-D at dx 1 km: max |Δ| / max = 1.3e-8 (uz), 1.8e-8 (ux): the 3-D cut rows and
  the triangle quadrature of Γ on a real bathymetry give the plane-strain result.
* 2-D dx 1 km vs 0.5 km (water): 8.0 % (uz), 5.3 % (ux).
* The ocean changes little over the shallow forearc (< 2 km of water) and adds the water reverberations east of
  ~100 km, where the water is 3–7 km deep (4h/c = 8–19 s).
* Cost: 2-D 0.5 km 16 min (water), 3-D strip 1 km 39–75 min for 31 frequencies (680 000 unknowns, METIS + LU, 19 GB):
  a full 3-D box at ≤ 1 km needs an iterative or domain-decomposed solver.

**18 Dec, 12:15 (Nobu's OK):** `helpers/fluidSolidCut.jl` moved to `src/fluidSolid/fluidSolidCut.jl`, loaded by
src/flexOPT.jl after FluidSolidUP (exports FluidSolidCut, CutUPParts, cutUPParts, cutUPOperator, interfaceMatrix);
helpers/ keeps a one-line forwarder. Re-run through src (cut v2, tilt v4, trench v2 with JTD_TR_CASES=2:1000,3:1000
JTD_TR_KF=8,22,38): every number identical to the helper version (max relative difference 0.0).

## Next

**Proposal (18 Dec, not written yet): sloping sea floor for FluidSolidUP.** Level set φ (sea floor φ = 0, fluid
φ > 0) on the grid, normal n = ∇φ/|∇φ|. Rows:
* solid nodes with a fluid neighbour: traction σ·n = −p n, i.e. two tangential rows (σ·n)·t₁,₂ = 0 and one
  normal row n·σ·n + p = 0; ∂u from a one-sided least-squares quadratic fit over solid nodes only, p
  extrapolated from fluid nodes to the projection of the node on φ = 0;
* fluid nodes with a solid neighbour: ∂ₙp − ρf ω² u·n = 0, ∂ₙp from fluid nodes only, u·n from solid nodes;
* a new row tag `(:ifaceLS, I, n, d)` (normal, signed distance) in upOperator; the flat `:iface` is its
  special case n = ẑ, d = 0 (regression test: the stage `up` numbers must not change).
**18 Dec, check of src/cutCells for this (coordinator: prefer the cut-cell machinery):** `CutCellScheme` on the
frequency recipe 2DsismoFreqIsoHetero (weak form, weak_operator_optimized; recipe 34 s) stops with
"cut-cell rows are implemented for time-marching recipes" (cutCellOperators.jl:116, `numbers.timeMarching`):
the time axis is built into the blocks (timeIntegral, stencilTime, timePointsUsedForOneStep). Options:
(A) extend src/cutCells to static/frequency recipes (pointsInTime = 1: no time integral, one level) -- src change;
(B) strong-form least-squares rows along the normal in helpers/ (no src change, but not the cut-cell weak form).
With (A) the sea floor would be: solid rows = cut rows (side −, natural σ·n = 0) + the surface term ∫_Γ w p n dΓ/dx;
fluid rows = cut rows of the scalar block (side +) + a ρω² ∫_Γ w u·n dΓ; slivers by sliverAggregation.
Waiting for Nobu's choice. Script: scratchpad cut_feas (not kept).
Validation before Japan Trench: 2-D rotation test -- the ocean column tilted by 10°/20° in a box (sponges)
vs the flat-floor result rotated back; then the 3-D trench with dx ≤ 1 km near the trench.

Japan Trench 3-D with water as p and the bathymetry as cut cells: the interface rows of FluidSolidUP
are for a horizontal interface; a sloping sea floor needs rows along the local normal (level set),
the next extension of src/fluidSolid (to be proposed before writing).

## Open

* Bathymetry (non-flat sea floor) — the 3-D Japan Trench with real water needs it, and dx ≤ 1 km
  near the trench: at the tiny/coarse grids of japanTrench_nov2026 (dx 8–10 km) the water is less
  than one cell thick, so the 3-D run cannot resolve it there.
* p ≠ 0 tested only for one slowness; S-wave incidence not tested.

## 20 Dec 2026 — sea floor through ghosts (FluidSolidCut boundary = :ghost; Nobu: "fluidSolidCut aux fantômes")
* After the merge of main (sliver aggregation archived in src/cutCells/legacy), src/fluidSolid/fluidSolidCut.jl
  gets `boundary = :ghost` (default) next to `boundary = :legacy` (flexOPT.legacyCutCells().sliverAggregation, the
  results of 18 Dec): u extended with σ·n = 0 ghosts, p with ∂p/∂n = 0 ghosts (exact normals from the level set,
  GhostFit band 5), the true condition (σ·n = −p n, ∂ₙp = ρf ω² u·n) carried by the Γ integrals on the extended
  fields, every block reduced on the test side (Eᵀ D X E); stored back in the full (D+1)Np layout (ghost rows =
  extension constraints), so the stages are unchanged. 3-D with water: no 3-D scalar ghost map yet → legacy.
* Code versions: cut v3 / tilt v5 / trench v3 (-ghost); the legacy caches and figures stay.
* Bloch column: the test-side reduction must not send the residuals of the edge columns (Bloch copies, discarded
  rows) into the interior → `rowMask` (cut_tests passes the real columns). First try without it: translation not
  in the kernel of the reduced operator near Γ, ratio errors 17 / 33 % (legacy 2.0 / 1.1 %).
* Results with rowMask: pending (runs paused for the CMAME timings).
