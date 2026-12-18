# dev/asama_dec2026 — Asama volcano, a step-by-step 3-D flexOPT example

Teaching example (lesson of Friday 11 Dec 2026): how to go from public data to a 3-D
wave simulation with a true-topography free surface in flexOPT, how it compares with
SPECFEM3D, and where the frequency domain / waveform inversion stands.
Claude-authored. `src/` was changed once, with Nobu's OK: the velocity sponge (see below).
Student handoff: `HANDOFF.md` and the PDF guide `guide/asama_flexOPT_guide.pdf`.

## How to run

From the repository root (`FLEXOPT_CPU_RECIPE=1`: Float64 recipes on the CPU, as the
dev/cutCells validation; do NOT load Metal in these runs, the recipes would be Float32):

```sh
julia --project=. -t auto dev/asama_dec2026/run.jl model tiny
julia --project=. -t auto dev/asama_dec2026/run.jl stations tiny
FLEXOPT_CPU_RECIPE=1 julia --project=. -t auto dev/asama_dec2026/run.jl cutcells tiny
FLEXOPT_CPU_RECIPE=1 julia --project=. -t auto dev/asama_dec2026/run.jl wave tiny
julia --project=. -t auto dev/asama_dec2026/run.jl specfem tiny
FLEXOPT_CPU_RECIPE=1 julia --project=. -t auto dev/asama_dec2026/run.jl compare tiny
FLEXOPT_CPU_RECIPE=1 julia --project=. -t 2 dev/asama_dec2026/run.jl freq tiny
```

or, faster for the lesson, one REPL: `include("dev/asama_dec2026/run.jl")`, then
`asama("stations", "tiny")`, `asama("cutcells", "tiny")`, …

Every expensive stage is cached (`data/dev/asama_dec2026/`, `data/operators/`,
`data/semiSymbolic/`, `data/specfem3d_benchmarks/asama_*`), so in class every step
re-runs in seconds to a minute and redraws its figures in `outputs/<step>_<case>/`.
`--redo=<stage>` recomputes one stage. **Run everything once before the lesson**: the
first run of `cutcells` takes ~45 min (OPT5 moments), `wave` ~1–2 h, `freq` ~15 min.

Cases: `tiny` (box ±25 km, dx = 1 km, 15 km below sea level, Ricker 6 s, 4 Hi-net
stations) — the one prepared; `fine` (±12 km, dx = 500 m, Ricker 3 s) is configured
but not run.

## The steps (what each one shows)

### 1. `model` — a 3-D model from public data (stages/box.jl, surface.jl, crust1.jl, model.jl)

* Local Cartesian box around the summit (`GeoPoints.constructLocalBox`): x east,
  y north, z the radial direction at the summit; origin at sea level.
* True surface: GMT `@earth_relief_03s` (90 m) turned into the box frame, h(x, y).
* Three models on the same grid, each one adding information:
  **A** iasp91 (`getParamsAndTopo`, `planet1D` switched to `:iasp`);
  **B** + CRUST1.0 (downloaded once into `data/crust1.0`, bilinear between the 1° cells);
  **C** + NIED 3-D Vp, Vs (confidence ≤ 0.8), ρ and Q kept from B.
* Decision: CRUST1.0 layers are **hung from the true surface** (shift = h_true − CRUST top),
  otherwise CRUST1.0's 1° top (0.93 km) puts sediments at the 2.5 km summit.
* Waves use model C with Vs ≥ 1.5 km/s and Vp ≥ 1.6 Vs (78 nodes clamped).
* Figures: `model_map`, `model_sections`, `model_slices`, `model_profiles`.
  NIED covers 97 % of the solid nodes; Moho 28–31 km.

### 2. `stations` — Hi-net normals and ZNE (stages/stations.jl)

* Public Hi-net list (`seismicStations.fetch_nied_stations`): 757 active stations.
* Normal of the topography at **every** station from the DEM gradient (15 s DEM for all
  of Japan, `hinet_normals_all.csv`) and, inside the box, at 90 / 500 / 1000 / 2000 m
  baselines: the tilt depends strongly on the scale (SMNH 21° at 90 m, 2.4° at 1 km).
* Rotation box → ZNE per station: `R_ZNE = [U'; N'; E'] · boxR` with U the ellipsoid
  normal (`GeoPoints.enuBasis`). Z differs from the box z by 0.1–0.3° (Earth curvature);
  the topographic normal is NOT the Z of the seismometer (sensors are levelled).
* Sensors are placed at their borehole depth.

### 3. `cutcells` — OPT3 / OPT5 cut-cell construction (stages/cutcells.jl)

* Level set φ = z − h(x, y) on the nodes, `CutCellGeometry` (cut moments up to degree
  9 for OPT3, 13 for OPT5), cut nodes, sliver aggregation (OPT3: reach 1, linear
  extension; OPT5: reach 2, cubic extension), compared with the zigzag staircase.
* tiny: 2987 cut cells (smallest solid fraction 6e-10 → slivers must be merged);
  OPT3 3075 merged + 2961 extended void nodes, OPT5 3075 + 5871.
* Level-set normal vs DEM normal at the stations (0.4–10°, the 1 km grid smooths the
  topography).
* Figures: `cutcells_section` (node classes along the E-W line + fraction histogram +
  counts), `cutcells_map`, `cutcells_3d`.

### 4. `wave` — elastic P and S plane waves with OPT3 cut cells (stages/wave.jl, planewave_sheet.jl)

* helpers/cutCellElastic3D.jl (the chain validated against SPECFEM3D in dev/cutCells and
  used by dev/rawil_dec2026): weak-form OPT3 recipe, volume operator + Cerjan layer
  (4 sides + bottom), cut-cell rows on the true surface, condensed system, BiCGStab march.
* Plane waves from below by a sheet of body forces at 11 km depth (as dev/japanTrench):
  P (f = −∇m), SV (f = ∇m × a), incidence 15°, azimuth 90° (coming from the west).
* Figures: `wave_<P|S>_lines` (raw wiggles on E-W/N-S lines), `wave_hinet` (ZNE at the
  4 Hi-net sensors), `wave_<P|S>_surface`, `wave_<P|S>_section`.

### 5. `specfem` / 6. `compare` — SPECFEM3D on exactly the same problem

* Same nodal model (tomography file), same h(x, y) as the top interface, same sheet
  forces (one FORCESOLUTION per node and term, delays baked into external STF files),
  same receivers, Stacey outside a 10 km margin.
* `compare`: raw displacement wiggles, SPECFEM black / OPT red, one scale, no
  normalisation; misfit table `compare_misfit.csv`.

### 7. `freq` — visco-elastic frequency domain and a first FWI step (stages/freq.jl)

* **Visco-elastic time marching is still in progress in flexOPT.** For a small box the
  frequency domain gives it directly: A(ω) = K0 + c(ω) K1 − ω² M + iω Mg; here
  Qμ = 80, Qκ = 1000 with c(ω) = (2/π) ln(ω/ω_ref) + i (one choice of the frequency dependence, not a
  restriction: another law only changes how K0, K1 are combined per ω); OPT3 recipe of dev/japanTrench.
  Nobu (10 Dec): also a good way to handle the low frequencies, where the incoming wavefronts of many
  phases are simple (few injection parameters, far from cycle skipping).
* Buried cube ±3.5 km around 8 km depth (dx 500 m, model C), 6 sponge cells on all faces;
  two anomalies (−15 % Vs "melt?", +8 % Vs); 9 vertical point forces on the top face,
  64 + 64 receivers on the top and bottom faces; 0.5, 0.75, 1 Hz.
* One LU per frequency, reused for all 9 sources and for the adjoint (A^H λ = residual).
  Gradient for ln Vs from finite-difference strains of u and λ, then a line search
  along −g with exact misfits.
* Result (tiny): misfit 100 % → 30 % → **16 %** → 73 % for steps of 5, 10, 15 % in
  max |δlnVs|; the gradient recovers the low-Vs body with the right sign and place, the
  +8 % one is weaker. Figure `freq_fwi`.
* **The LU must be improved**: 59 k unknowns → 168 M fill entries (38 × nnz(A)),
  ~25 s and 16 GB; the first try at ±5 km + 10 sponge cells (0.21 M unknowns) did not
  finish ONE factorisation in 30 min at > 21 GB (log kept as
  `outputs/freq_tiny_bigcube_killed.log`). UMFPACK's generic ordering: nested
  dissection / block low-rank (MUMPS, STRUMPACK) or an iterative solver with a good
  preconditioner are the next steps.

## Results of the tiny run (9 Dec 2026)

* `wave`: whole grid 81 × 81 × 38, 14939 cut rows, self-check 1e-14, 1774 steps of
  0.017 s, BiCGStab 6–10 iterations; ~2.5 h on the loaded Mac (operator + rows), peak 32 GB.
* `specfem`: 36 × 36 × 15 elements of 2 km, ~22 000 point forces, ~2 min per plane wave.
* `compare` (`outputs/compare_tiny/`), **velocity sponge** (default since 9 Dec, evening): whole-trace
  relative misfit vs SPECFEM3D, raw traces, medians: **P 0.38–0.45, S 0.24–0.26** (lines and Hi-net).
  Remaining: a small slow tail after the P coda.
* First run with the Cerjan weights in the operator (`ASAMA_SPONGE=cerjan`, figures kept in
  `outputs/compare_tiny_cerjan/`, log `wave_tiny_cerjan.log`): direct waves fine, but the box kept
  ringing (max|u| ≈ 2–3 cm up to 30 s, coherent on all receivers) → misfit 1.3–2.1. The Cerjan
  weights act on past DISPLACEMENTS: at 6 s period (λP ≈ 36 km > the 15 km layer) the layer absorbs
  what enters it but reflects like a wall (same diagnosis and fix as dev/rawil_dec2026, 9 Dec).
  Velocity sponge: operator without Cerjan weights; after each step u ← u_prev + G (u − u_prev) on the
  padding nodes, G = exp(−d·dist²) (helpers/cutCellElastic3D.jl `cutCell3DMarch(...; sponge)`).
  Nobu (9 Dec): make the velocity sponge the default in src/ too.

### The velocity sponge in src/ (done 10 Dec 2026, OK'd by Nobu on 9 Dec)

* `CerjanBoundarySpec(lower, upper; damping, kind=:velocity)` (src/motorsOPT/famousBoundaryConditions.jl).
  `kind = :velocity` (new default): the operator is built with no Cerjan weights
  (`operator_cerjan_damping(spec) = 0`, used by makeCostFunctions.jl), and the prepared system carries
  `sponge = velocitySponge(spec, wholeShape)` = (padding nodes, G). `kind = :displacement` = the old
  behaviour (weights inside the operator, `sponge = nothing`).
* `propagateLinearSystem`, `timeMarchingSchemeLinear` (linearSolution.jl) and `timeMarchingSchemePrepared`
  (timeMarchingSchemes.jl) apply `applyVelocitySponge!` after every step (keyword `sponge` to override).
* Operator cache (operatorCache.jl): the key holds the kind (old keys unchanged for `:displacement`) and
  the packed volume stores the sponge. helpers/cutCellElastic3D.jl: `cutCell3DSystem` keeps
  `volume.sponge`, `cutCell3DMarch(...; sponge=:auto)` uses it. Pass `cerjanDamping =
  operator_cerjan_damping(spec)` to `cutCell3DSystem`.
* Existing dev projects built with `CerjanBoundarySpec(...)` now get the velocity sponge on their next
  operator build (new cache key); add `kind=:displacement` to reproduce an old run.
* Check: `sponge_check.jl` (+ `sponge_check_plot.jl` → `outputs/sponge_check.png`): 8 km OPT3 box, point
  force, 8-cell layer on all faces. Identical direct wave; afterwards the velocity sponge leaves ~1.5 % of
  the peak, the old displacement Cerjan ~45 % (worse than no absorber at all, ~25 %). Cache round trip OK.
  The Asama `wave` stage needs a new operator build (new key) before rerunning; its results above already
  used the same sponge formula through the helper.

## Validation status (say it honestly in class)

* OPT3 cut cells: validated vs SPECFEM2D/3D on tilted planes (dev/cutCells, 3–5 %).
* Real topography (dev/rawil_dec2026): OPT3 vs SPECFEM3D misfit still ~1 on the real
  sub-box — open question; this Asama comparison is a second real-topography test.
* OPT5 3-D cut-cell propagation: geometry shown, propagation not run (the OPT5 3-D
  recipe build did not finish in 4 h on the Mac).

## Open questions / notes

* src bug, not fixed (src/ untouched): `GeoPoints.GMTprecision` maps to `05s`, `10s`,
  `02s` earth_relief resolutions that do not exist (valid: 01s 03s 15s 30s 01m 02m …);
  this example asks for 0.1 km (→ 03s) and 1 km (→ 15s) only.
* On this Mac, saving a PNG into the Documents folder sometimes fails with
  `SystemError: close: Operation timed out` (file sync); rerunning the step fixes it
  (everything before the figure is cached).

## Injection prediction from 4 Hi-net stations (`injection`, 10–11 Dec 2026)

Data: model C (with NIED), true bent incoming wave θ = (A 1.4, ts 0.6 s, px 0.035, py −0.040 s/km, a 0.45, b −0.25 s).
Fit in the smooth model B, window t ≤ 17.8 s at the 4 Hi-net sensors (3 components), Gauss–Newton, plane
wave (ts, px, py): after 4 iterations A 1.42, ts 0.59 s, p (0.028, −0.042) s/km; window misfit 0.60 → 0.046.
Whole-trace misfit vs true data: Hi-net 0.77 → 0.30, **40 line receivers not used in the fit 0.75 → 0.35**.
px is the least constrained (trade-off with the bend). The residual is the bend (≤ 0.4 s at the box edge) and
the NIED coda, which is what the local inversion should explain. Decisions: the bent fit (5 delays) was dropped
(the analytic test showed 4 stations cannot constrain it) and the model-C predictions were skipped for time
(`ASAMA_INJ_VARIANTS=plane ASAMA_INJ_SKIPC=1`); marches took 5–40 min each on the loaded Mac, 2.4 h for the plane fit.
Figures in `outputs/injection_tiny/`; see §9–11 of the guide.
