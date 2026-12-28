# Free-surface topography benchmarks (tilted planes, Gaussian hill)

A self-contained description of the 2-D elastic topography benchmarks used to test the
cut-cell free surface of flexOPT (`src/cutCells/`). It is written so that anyone can
reproduce the cases with **another code** without reading flexOPT: every number needed is
here, and `geometryCases.jl` (plain Julia, no packages) gives the same definitions in
code. Please read §1–§5 before running anything; §6 says how to hand results back.

Status: 25 Nov 2026. Reference traces are being regenerated (see §8).

---------------------------------------------------------------------------------------

## 1. Physical problem (common to every case)

| quantity | value |
|---|---|
| dimension | 2-D plane strain (P-SV), coordinates (x, z), **z positive upward** |
| medium | homogeneous, isotropic, perfectly elastic (no attenuation) |
| P velocity vp | 6000 m/s |
| S velocity vs | 3464 m/s |
| density ρ | 2700 kg/m³ |
| free surface | traction-free, shape depends on the case (§2); **vacuum above** |
| other boundaries | must not influence the recorded window (absorb, or make the domain big enough) |
| output | **displacement** u (m), not velocity |
| duration | 9 s, t = 0 is the start of the source time function (below) |
| reference grid spacing | Δx = Δz = 500 m (flexOPT, SeismicWavePC); SPECFEM2D uses 2 km elements with 5 GLL points |

### Source

* **Force**, not a moment tensor. 2-D line force: total force per unit length
  F = 1.0 × 10¹⁰ N/m, in the direction of the unit vector **f** given per case (§2).
* **Spatially distributed** over the nodes of the 500 m grid with Gaussian weights, so that
  every code sees the same smooth source (a true point force is only acceptable if the
  code cannot do otherwise; say so when you report):

  w_i = exp(−|r_i − r_s|² / (2σ²)) for |r_i − r_s| ≤ 2σ, σ = 500 m, then normalised so that
  Σ w_i = 1. Node i receives the force F w_i **f** s(t).
  The nodes are those of the grid x = k·500 m, z = m·500 m (k, m integers). The case source
  r_s is generally NOT on a node for θ ≠ 0, which is why 12–14 nodes carry weight.
  `caseSourceWeights(case, x, z)` returns the list `(i, k, w)`.
* **Source time function**, a Ricker wavelet with delay:

  s(t) = (1 − 2a²) exp(−a²), a = π f₀ (t − t₀),
  f₀ = 1.5 · vs / (16 · 500 m) = 0.649500 Hz, t₀ = 1.5 / f₀ = 2.309469 s.

  It is dimensionless with peak value 1 at t = t₀. Codes with their own Ricker convention
  (e.g. defined by a rise time, or centred at a different time) must either use this formula
  as an external source file or state their convention exactly.

### Recorded quantities

Displacement at 10 receivers per case: 5 on a **deep** line and 5 on a **shallow** line
(coordinates in §2). For the tilted planes the components are reported in the rotated frame:

u_t = u · **t**, u_n = u · **n**, with **t** = (cos θ, sin θ), **n** = (−sin θ, cos θ),

i.e. tangential and normal to the free surface (`caseRotate`). For the hill, θ = 0, so
u_t = u_x and u_n = u_z.

---------------------------------------------------------------------------------------

## 2. The cases

### 2.1 Tilted planes: tilt0, tilt10, tilt20, tilt30 (θ = 0°, 10°, 20°, 30°)

This is the flat point-force benchmark (free surface z = 0, source 20 km deep, receivers 10 km
and 1 km deep) **rigidly rotated by θ about the origin**: surface, source, force direction and
receivers all rotate together, while the computational grid stays Cartesian. So the free
surface z = x tan θ cuts the grid obliquely.

* Free surface: z_s(x) = x tan θ; material where z ≤ z_s(x)
  (level set φ = **n**·r ≤ 0).
* A flat-frame point (x′, z′) maps to grid coordinates (x, z) = x′ **t** + z′ **n**.
* Source: flat-frame (−10 km, −20 km). Force **f** = **n** (normal to the surface, pointing
  out of the material).
* Receivers: flat frame x′ = −30, −20, −10, 0, 10 km at z′ = −10 km (deep) and z′ = −1 km
  (shallow). The receiver at x′ = −10 km is directly above the source along **n**.

Grid coordinates (km):

| case | source (x, z) | force **f** |
|---|---|---|
| tilt0 | (−10.000, −20.000) | (0, 1) |
| tilt10 | (−6.375, −21.433) | (−0.173648, 0.984808) |
| tilt20 | (−2.557, −22.214) | (−0.342020, 0.939693) |
| tilt30 | (1.340, −22.321) | (−0.500000, 0.866025) |

| case | deep receivers (x, z), x′ = −30 … 10 km |
|---|---|
| tilt0 | (−30, −10) (−20, −10) (−10, −10) (0, −10) (10, −10) |
| tilt10 | (−27.808, −15.058) (−17.960, −13.321) (−8.112, −11.585) (1.736, −9.848) (11.585, −8.112) |
| tilt20 | (−24.771, −19.658) (−15.374, −16.237) (−5.977, −12.817) (3.420, −9.397) (12.817, −5.977) |
| tilt30 | (−20.981, −23.660) (−12.321, −18.660) (−3.660, −13.660) (5.000, −8.660) (13.660, −3.660) |

| case | shallow receivers (x, z), x′ = −30 … 10 km |
|---|---|
| tilt0 | (−30, −1) (−20, −1) (−10, −1) (0, −1) (10, −1) |
| tilt10 | (−29.371, −6.194) (−19.523, −4.458) (−9.674, −2.721) (0.174, −0.985) (10.022, 0.752) |
| tilt20 | (−27.849, −11.200) (−18.452, −7.780) (−9.055, −4.360) (0.342, −0.940) (9.739, 2.481) |
| tilt30 | (−25.481, −15.866) (−16.821, −10.866) (−8.160, −5.866) (0.500, −0.866) (9.160, 4.134) |

**Exact answer.** Because everything rotates together, the tilted solution in (u_t, u_n) is
*identical* to the flat (tilt0) solution in (u_x, u_z) at the same receiver. The reference for
tilt10/20/30 is therefore the **flat** solution: no tilted mesh enters the reference.
The only thing the tilt changes is how the surface sits on the grid, which is exactly what is
tested. Two checks need no reference at all:
* above the source (receiver x′ = −10 km), u_t = 0 by symmetry, for every θ;
* u_n there must not depend on θ.

### 2.2 Gaussian hill: hill

* Free surface: z_s(x) = H exp(−(x − x_c)² / (2w²)), H = 3 km, w = 5 km, x_c = 0
  (w is the Gaussian σ; the hill is between the source and the right-hand receivers).
  Flat (z = 0) far from the hill. Material where z ≤ z_s(x).
* Source: (−10 km, −20 km), force **f** = (0, 1) (vertical, upward), same σ, F and s(t) as above.
* Deep receivers: x = −30, −20, −10, 0, 10 km at z = −10 km.
* Shallow receivers: same x, **1 km below the local surface**, z = z_s(x) − 1 km:
  (−30, −1.000) (−20, −0.999) (−10, −0.594) (0, 2.000) (10, −0.594) km.
* Components: u_t = u_x, u_n = u_z.
* No analytic answer. Reference: SPECFEM2D with the mesh following the hill (§4), checked
  by refining it (2 km → 1 km elements).

---------------------------------------------------------------------------------------

## 3. Comparison rules

* **Raw amplitudes.** No normalisation per trace or per station, and no amplitude or
  time-shift fit. A code with a different force or source-time-function convention is
  allowed **one** global factor and **one** global time lag, measured on tilt0 against the
  reference and applied unchanged to every other case. The values must be reported.
* **Window.** 0 to 9 s, shortened at a receiver if an artificial-boundary return can
  arrive earlier in your setup (flexOPT has no absorbing layer: its window ends at the first
  edge return, computed per receiver).
* **Metric.** Relative L2 misfit with both components together, per receiver:

  e = sqrt(Σ_t (Δu_t² + Δu_n²)) / sqrt(Σ_t (u_t,ref² + u_n,ref²)),

  with the traces resampled on a common 0.01 s axis. Report the mean and max over the 5
  receivers of each line. (Both components go in one norm because u_t vanishes by symmetry
  above the source.)
* **Figures.** Wiggle plots (traces offset by receiver position, time horizontal), one
  scale per receiver line shared by all codes, plus residuals (code − reference) ×5.

---------------------------------------------------------------------------------------

## 4. How each code sees the surface

| code | free surface | notes |
|---|---|---|
| SPECFEM2D | mesh follows the surface exactly (top interface = z_s(x), 4-node elements, 2 km) | spectral elements, the reference |
| flexOPT OPT3 / OPT5 **cut-cell** | Cartesian grid; weak form integrated over the exact material part of every cut cell (`src/cutCells`) | traction-free by the natural BC |
| flexOPT OPT3 / OPT5 **zigzag** | same operators; a cell is material only if all its 4 corners are | staircase |
| SeismicWavePC.jl | staircase: vacuum-like air above z_s(x) (vp = vs = 0, ρ = 1.2) | OpenSWPC-type staggered FD; true point force; own Ricker (rise-time convention); calibrated once on tilt0 (§3) |

At θ = 0 cut-cell and zigzag are the same computation (the surface lies on grid nodes).

---------------------------------------------------------------------------------------

## 5. Pitfalls already met (please check them in your own setup)

1. **Force direction in SPECFEM2D.** With `anglesource = a`, our SPECFEM2D setup applies the
   force (sin a, cos a), so **f** = **n** = (−sin θ, cos θ) needs `anglesource = −θ`. With +θ
   the force is 2θ off the normal. The signature: above the source u_n ∝ cos 2θ
   (0.945/0.766/0.50 of the flat value) and u_t/u_n = 0.8/1.7/3.6 at 10/20/30°. Check the
   symmetry test of §2.1 in any code.
2. **Time origin.** SPECFEM2D labels its seismograms from −1.2/f₀ even with an external
   source time function; the traces must be shifted by +1.2/f₀ to put t = 0 at the start
   of s(t).
3. **SeismicWavePC Ricker.** Its built-in Ricker peaks about 0.8 s before s(t) above; a
   calibration lag search limited to ±0.6 s silently stops at the bound. Prefer an external
   s(t) if the code allows it.
4. **Units.** SeismicWavePC/GeophysicalModelGenerator models are in km and km/s.
5. **Absorbing boundaries on tilted meshes.** The SPECFEM2D runs keep the left/right/bottom
   boundaries far away (bottom 80 km below the surface, measured along **n**) so that their
   quality does not matter within 9 s.

---------------------------------------------------------------------------------------

## 6. Handing results back

One CSV file per case and code, named `<code>_<case>.csv`, header line then one row per sample:

```
line,receiver,x_prime_km,x_km,z_km,time_s,ut_m,un_m
deep,1,-30.0,-27.808,-15.058,0.000,0.0,0.0
...
```

* `line` ∈ {deep, shallow}, `receiver` 1–5 in the order of §2, `x_prime_km` the flat-frame
  position (hill: x), (`x_km`, `z_km`) the grid position actually used.
* Raw displacement in metres, time in seconds from the start of s(t), any sampling ≤ 0.02 s.
* Add a few lines to the hand-back note: grid spacing / element size, time step, how the
  surface and the source were represented, boundary treatment, and any global factor or lag.

`compareAll.jl` reads JLD2 (`outputs/references/<code>_<case>.jld2` with `times` and
`traces["<line>_<receiver>"] = (ut=…, un=…)`). A CSV reader can be added on request, or
write the JLD2 directly with these names.

---------------------------------------------------------------------------------------

## 7. Files in this folder

| file | what it does | environment |
|---|---|---|
| `geometryCases.jl` | **the case definitions** (§1–§2): surface, level set, source and weights, force, receivers, grid, rotation | plain Julia |
| `run.jl`, `env.jl`, `tiltedPlane.jl` | flexOPT runs (`run.jl tiltedPlane tilt0 … hill`) | flexOPT |
| `specfemCases.jl` | SPECFEM2D reference runs and trace extraction | flexOPT + SPECFEM2D in `../othersPackages/specfem2d` |
| `seismicWavePCCases.jl` | SeismicWavePC runs | isolated env `dev/freeSurfacePointSource/seismicWavePCEnv` |
| `compareAll.jl` | inventory, error table (`outputs/compareAll/errors.csv`), wiggle figures | flexOPT |
| `freeEnd1D.jl`, `paper1D.jl` | the 1-D cut-cell free-end benchmark (paper figure) | flexOPT |
| `compareVariants.jl` | older self-comparison of the flexOPT variants (each against its own θ = 0) | flexOPT |

Commands (from the flexOPT root):

```bash
# flexOPT, the four variants (Float64 CPU recipes)
FLEXOPT_CPU_RECIPE=1 julia --project=. dev/cutCells/run.jl tiltedPlane tilt0 tilt10 tilt20 tilt30 hill
FLEXOPT_CPU_RECIPE=1 FLEXOPT_CUT_GEOMETRY=zigzag julia --project=. dev/cutCells/run.jl tiltedPlane tilt0 tilt10 tilt20 tilt30 hill
FLEXOPT_CPU_RECIPE=1 FLEXOPT_CUT_SCHEME=OPT5 julia --project=. dev/cutCells/run.jl tiltedPlane tilt0 tilt10 tilt20 tilt30 hill
FLEXOPT_CPU_RECIPE=1 FLEXOPT_CUT_SCHEME=OPT5 FLEXOPT_CUT_GEOMETRY=zigzag julia --project=. dev/cutCells/run.jl tiltedPlane tilt0 tilt10 tilt20 tilt30 hill
# SPECFEM2D reference (+ optional 1 km refinement)
julia --project=. dev/cutCells/specfemCases.jl
FLEXOPT_SPECFEM_ELEMENT=1000 julia --project=. dev/cutCells/specfemCases.jl tilt0 hill
# SeismicWavePC
julia --project=dev/freeSurfacePointSource/seismicWavePCEnv -t auto dev/cutCells/seismicWavePCCases.jl
# comparison
julia --project=. dev/cutCells/compareAll.jl
```

---------------------------------------------------------------------------------------

## 8. Status (25 Nov 2026)

Raw relative L2 (mean over a line) against SPECFEM2D:

| case | line | OPT3 cut | OPT3 zigzag | OPT5 cut | OPT5 zigzag |
|---|---|---|---|---|---|
| tilt0 (flat) | deep | 0.226 | = cut | 0.080 | = cut |
| tilt0 (flat) | shallow | 0.108 | = cut | 0.039 | = cut |
| hill | deep | 0.219 | 0.252 | – | – |
| hill | shallow | 0.096 | 0.271 | – | – |

* The OPT3 error at tilt0 is its own S-wave dispersion at 500 m (16 points per S wavelength
  at f₀), not the surface; OPT5 removes most of it.
* Against each variant's own flat run, OPT3 cut-cell stays at 0.09–0.18 for 10–30°, the
  same as a control run without free surface (grid anisotropy). OPT3 zigzag reaches 0.30 on
  the shallow line.
* The tilted SPECFEM2D runs made before 25 Nov 15:50 used `anglesource = +θ` (pitfall 1)
  and are being redone; tilt10/20/30 against the flat reference will follow.
* **Zigzag blow-ups are reported as results, not fixed.** OPT5 zigzag at 10° stopped at the
  first time step: the LU bug below. Any zigzag case that still blows up after the fix is
  listed as such in the tables and not tuned further. The cut-cell versions are the ones
  that must run.
* **OPT5 blow-ups fixed (25 Nov, 17:00): they were a linear-algebra bug, not an instability.**
  The equations (rows) were numbered point-major and the unknowns (columns) field-major.
  On these matrices UMFPACK's sparse LU then returns garbage (relative residual 1e13–1e15)
  although the matrix is full rank and well conditioned (sparse QR solves it to 1e-15).
  The fix is in `src/numSolvers/linearSolution.jl`: `prepareConstantMatrix` factorises
  multi-field sparse systems with the rows renumbered (`RowAlignedLU`, same equations),
  for every flexOPT user. `tiltedPlane.jl` prints the LU residual of every run (about 1e-15)
  and stops if it is not small. With the fix, OPT5 cut-cell runs at tilt20, tilt30 and the
  hill. **Results computed before this fix (including OPT5 tilt0) must be recomputed**
  (`--redo=tilt`), since a bad factorization can pollute a run without blowing it up.

---------------------------------------------------------------------------------------

## 9. 3-D cases (26 Nov 2026): oblique planes, then Gaussian hill, then Kirishima

Order agreed: linear slope (oblique planes) → 3-D Gaussian hill → Kirishima.
Definitions in `geometryCases3D.jl` (plain Julia). Same medium, Ricker (f₀ = 0.6495 Hz,
t₀ = 1.5/f₀) and 500 m grid as in 2-D; smaller box for memory.

| quantity | value |
|---|---|
| coordinates | (x, y, z), z up |
| source | flat frame (0, 0, −6 km); Gaussian on the 500 m nodes, σ = 500 m, cutoff 2σ, Σw = 1; point force F = 10¹⁰ **N** (3-D), along **n** |
| receivers (9 per line) | x′ = −5, −2.5, 0, 2.5, 5 km at y′ = 0, then y′ = −5, −2.5, 2.5, 5 km at x′ = 0 |
| lines | deep z′ = −3 km, shallow z′ = −1 km |
| components | (u₁, u₂, u_n) = Rᵀu (flat-frame components) |
| duration | 6 s |
| flexOPT box | ±8 km around the source, 8 km below it, + 10 Cerjan cells (sides, bottom), 3 void cells on top: 53 × 53 × 42–56 nodes |

Cases: `flat3D` (z = 0), `oblique10`, `oblique20`: normal **n** = (−sinθ cosφ, −sinθ sinφ, cosθ),
φ = 30°, so the plane cuts the grid along all three axes. R is the rotation about **e_z** × **n** by θ;
an oblique case is the flat one rotated by R, so the **exact reference is the flat solution**
at the same receiver (as for the 2-D tilts).

**SPECFEM3D_Cartesian** (`specfem3DCases.jl`): internal mesher, one layer between a flat bottom
and the free surface given as the top interface (2 km grid, bilinear: exact for a plane), 2 km
elements, NGLL = 5, Stacey on 5 sides, ±25 km laterally, 25 km below the source,
DT = 2.5 ms; one FORCESOLUTION entry per source node (factor F·w), external STF (SPECFEM3D's
time origin is then 0), stations and sources at their z (`USE_SOURCES_RECEIVERS_Z`).
Check on the old 10-km-offset geometry: the oblique meshes reproduce the flat run rotated to
1–2 % (rel. L2), and u₁, u₂ above the source are < 0.5 % of u_n.
Built serially: `./configure FC=gfortran CC=gcc --without-mpi && make xmeshfem3D
xgenerate_databases xspecfem3D`; `SPECFEM3D_ROOT` (default `../othersPackages/specfem3d`).

**flexOPT 3-D** (`run3D.jl`): OPT3 recipe of `3DsismoTimeIsoHeteroForce` (weak form),
operators with Cerjan padding as `dev/greenland_nov2026`; level set, cut cells and cut rows
on the whole padded grid; the Cerjan weight of past-time columns of padding points is
re-applied to the installed cut rows. Void treatment as in 2-D, with the extension search
allowed up to `reach + 3` steps (`sliverAggregation(...; maxSteps)`): in 3-D a diagonal
neighbour of a cut node can sit ~2.8 cells from the material. Time marching: the
predictor–corrector with lumped-future blocks, except at constraint points (extended and
pinned void nodes), where the block is the node's own coefficients (the lumped block of an
extrapolation row is 1 − Σw = 0). Only the receiver nodes are kept.
Self-check (cut rows of an uncut node vs the volume rows): 1e-14 in 3-D.

Cost (OPT3): volume operator ~7 min for 44 k nodes on 2 cloud cores; cut rows 0.2 s per
cut node after the 26 Nov speed-up of `_cutCellBlockCoefficients` (a function barrier
around the loop that fills S: it was 2 s per node, same arithmetic); about 15 kB per node
for A, L and R, plus copies while rows are installed.

Commands (flexOPT root):

```bash
julia --project=. dev/cutCells/specfem3DCases.jl                       # flat3D oblique10 oblique20
FLEXOPT_CPU_RECIPE=1 julia --project=. -t auto dev/cutCells/run3D.jl   # OPT3 cut-cell, three cases
FLEXOPT_CPU_RECIPE=1 FLEXOPT_CUT_GEOMETRY=zigzag julia --project=. -t auto dev/cutCells/run3D.jl
julia --project=. dev/cutCells/compare3D.jl                            # errors.csv + wiggles3D_<case>.png
```
`run3D.jl --small` runs a 5 km box for 2 s (pipeline test); `--redo` recomputes.

The volume operator (A, L, R) of each case is cached in `data/operators/` (it does not
depend on cut vs zigzag, so the zigzag run reuses the one of the cut-cell run). The key
covers recipe, models, grid, Cerjan and the content of `src/` (except `src/cutCells/`), so
any edit there rebuilds it. `FLEXOPT_OPERATOR_CACHE=0` disables the cache, `=redo` rebuilds
it. `bash dev/cutCells/checkOperatorCache.sh flat3D` checks that the traces with and
without the cache are bit-identical (see `src/numSolvers/operatorCache.jl`).

## Cut-cell rows once per configuration (17 Dec 2026, owner's idea)

The rows of a cut node depend only on how the surface cuts the cells of its support (the cell
moments) and on the material at its stencil points; rows and columns are written relative to the
node. `cutRowsDedup.jl` groups the cut nodes by (moments of the support cells, material, mask of the
stencil points inside the grid), computes the rows of one node per group with the src functions
unchanged, and translates them to the others. `FLEXOPT_ROWS_DEDUP=1` (default) in run3D.jl;
`FLEXOPT_ROWS_CHECK=1` compares with the cached node-by-node rows.
* --tiny OPT5: 450 nodes → 210 configurations, rows identical (max |Δ| = 0).
* flat3D OPT5 500 m, first version (edge nodes not grouped): 5618 → 818 configurations, rows
  identical (max |Δ| = 0), 461 s instead of 3161 s; with the edge nodes grouped (in-grid mask in the
  key): 5618 → 50 configurations, rows identical (max |Δ| = 0), **53 s instead of 3161 s** (60×).
  (The check run itself holds three copies of the rows and was stopped at 64 GB after the check.)
* Next (owner): a "quasi-symbolic" cut-cell recipe — the rows are linear in the cell moments, and
  the moments are polynomials of the intersections of the surface with the cell edges; the map
  moments → coefficients can be precomputed once (geometry-independent) and shipped with the recipe.


## 19 Dec 2026: long-time stability of the OPT5 surface (diskEigen.jl, barEigen1D.jl)

Exact eigenvalues of the one-step amplification matrix (small grids, LU), and of the semi-discrete
pair K = A + L₁ + L₂, M = (A + L₁)/2 condensed on the material nodes.

* OPT5 cut-cell free surface in 2-D grows: disk R = 8 cells 0.23 vs/Δx (cubic extension), flat
  grid-aligned plane at η = 0.37 0.078 vs/Δx, zigzag too; pinned void stable. Rate independent of Δt
  (CFL 0.3/0.1/0.03): K has complex ω². K is symmetric to 1e-13 inside, 3 % (constant extension) to
  80 % (cubic) skew near the surface. Rate vs extension: cubic 0.24, quadratic 0.07, linear 0.014,
  constant 0.0014 (disk). Not cured by: test side = transpose of the extension, least squares
  extension (÷2.5), lower degree for the second void ring, symmetrising K, M (indefinite), surface-band
  hyperviscosity.
* 1-D OPT5 free end with cubic extension: |λ| = 1 to 1e-14 (η = 0, 0.37, 0.75) → the 2-D cross terms.
* Accuracy test: analytic modes of a free homogeneous disk (plane strain). R = 8 cells, cubic: first
  modes to ~1e-3, 40 modes ≤ 4e-2; constant: 3–80 % off.
* The plain OPT5 VOLUME operator is unstable with a sharp μ contrast (box, pinned rim, circular
  inclusion R = 6): μ = 0 → real growing mode (ω² < 0); μ × 0.1 → 1.3e-3 vs/Δx; homogeneous → stable.
  Likely the 5-point material interpolation overshooting across the step (negative effective μ).
  Explains the CMB/ICB smoothing and the growing undamped air of dev/new_Paul_models.
* Benchmarks (tilted planes, 9 s at Δx = 500 m ≈ 60 Δx/vs) are too short to see 0.08 vs/Δx;
  Paul's runs (2400 s at 20 km ≈ 500 Δx/vs) are not.
Options sent to Nobu: (A) truncated / monotone material interpolation near jumps (src/motorsOPT),
(B) void extension that imposes σ·n = 0 (Ovcharenko-type ghosts), (C) u–P core (no μ = 0 in the
elastic operator). Open.

### 20 Dec 2026 (night): boundary-condition ghosts (Nobu's choice B + C)

`DISK_GHOST=q`: every void node read by the stencil gets the value of a degree-q polynomial fitted
(Gaussian-weighted LS, radius 3.5 cells) on the material nodes around its foot point x_b, constrained
to σ·n = 0 at x_b with the exact normal (∂u/∂n = 0 for the scalar equation). Cut integration kept;
best without merging the sliver rows (`DISK_AGGTEST=0`). Worst growth (vs/Δx), elastic OPT5:

| case | column extrapolation | ghosts q=2 | ghosts q=3 |
|---|---|---|---|
| plane, η = 0.37 | 0.075 | 0.0008 | 0.0011 |
| disk R = 8 | 0.235 | 0.0039 | 0.0069 |
| disk R = 14 | 0.27 | 0.0023 | 0.0055 |
| disk R = 20 | | 0.0009 | 0.0028 |

Accuracy, disk R = 14, 100 modes: q = 3 median 2.5e-3 (old cubic 3.8e-3). Did not help: symmetrised
K, band hyperviscosity, full volume rows + ghosts (0.06), σ·n = 0 at several surface points, q = 4.
Remaining skew of K near the surface ~7 %. Open: strict |λ| ≤ 1; then interfaces (u–P, solid/solid).
* Retained (20 Dec, 1 h): ghosts q = 2 + transposed test side (`DISK_GHOST=2 DISK_TEST=transpose`, row of a cut
  void node redistributed on the material nodes with the ghost weights). Growth 5–7e-4 vs/Δx (R = 8, 14, 20),
  no unstable mode below ω = 1.2 vs/Δx; accuracy R = 14, 100 modes: median 7e-4, worst 4e-2 (old cubic 3.8e-3).
  Exact LU march 1000 Δx/vs from a pulse under the surface (R = 14): max|u| 0.11–0.19, no trend; old cubic
  5e3 at 60 Δx/vs, 1e31 at 300. Next: interfaces (interfaceEigen.jl): row(I) = R_A(I) E_A + R_B(I) E_B with
  per-side cut rows and per-side ghost maps constrained by the interface conditions.

### 20 Dec 2026 (3 h): fluid–solid in u–χ (interfaceUP.jl) and solid–solid (interfaceEigen.jl)

* Fluid–solid: solid u (elastic OPT5, cut rows on the solid part, ghosts σ·n = 0), fluid displacement potential χ
  (p = −ρ_f χ̈; acoustic OPT5, cut rows on the fluid part, ghosts ∂χ/∂n = 0), coupled by the weak-form line integrals
  −ρ_f ∮ w χ̈ n ds (solid) and −c² ∮ q u·n ds (fluid), built as an exact transpose pair Hn[I,J] = ∮ hat_I hat_J n ds on
  the ghost-extended fields (independent LS interpolants per row: 10× more growth). Test side reduced with the same
  ghost maps (Eᵀ R E). Row normalisation c = 1 and stiffness time weights (1/12, 10/12, 1/12) measured from mass-only
  assemblies. Worst physical growth (vs/Δx): water R = 2/3/4/5: 4e-4/1e-4/3.6e-4/4.7e-4; air R = 3: 6e-5; two water
  inclusions 0.8 cell apart: 1.7e-3. LU march 1000 Δx/vs (R = 4): u and χ̈ bounded; the constant-χ mode grows slowly
  (7e-3 vs/Δx, ×150 in 1000 Δx/vs; no effect on u, p) → to be removed (χ mean per inclusion fixed). In u–P the same
  mode is the hydrostatic pressure mode and deforms the solid: χ preferred.
* Solid–solid (contrast 10 in μ): replacing node values by constrained ghosts breaks even the no-contrast case
  (0.019); an immersed-interface jump correction u + d[∂u/∂n] (identity without contrast) is stable without contrast
  (2.6e-6) but 3.2e-3 at contrast 10, worse than sharp node-value materials (1.2e-3). Open.
* 20 Dec 2026 (night, later): (i) fluid ghosts now on every non-fluid node within 3 cells of Γ (void nodes included): an
  inclusion 0.6 cell below the free surface was unstable (2.6e-2) because the fluid stencil read void nodes without
  ghosts (K·1 ≠ 0); now bounded over 1000 Δx/vs. (ii) one χ field per inclusion (own ghost map E_P,m, rows masked
  by the support of its own fluid, own Hn_m): two inclusions 2 cells apart shared ghost nodes and diverged; now bounded.
  (iii) free rock option (UP_DISK = R, UP_SHAPE = rock: R(1 + 0.07cos3θ… ), Newton foot point), per-inclusion c_f,
  ρ_f ("x,z,R,c_f,ρ_f"), UP_NOEIG, UP_VIDEO (exact march + CairoMakie movie). Movie for the paper outreach:
  Overleaf videos/rock_inclusions_2D.mp4 (R = 34 rock, 4 water + 2 air inclusions, Ricker, 420 Δx/vs, bounded).

### 20 Dec 2026: moved to src — `src/cutCells/ghostBoundaries.jl` (approved by N. Fuji, card of 19 Dec 19:12)
New file (included and exported by `src/cutCells/cutCells.jl`; backup `cutCells.jl.bak_20261220`; nothing else in
src changed): `GhostFit`, `ghostMapElastic` (σ·n = 0), `ghostMapScalar` (∂n = 0), `supportRowMask`, `ghostReduce`,
`ghostReducedSystem` (transposed test side), `rowWeights`, `interfaceHatMatrix`, `circleQuadrature`, `uChiSystem`,
`projectRegionMeans!`. Check `dev/cutCells/ghostSrcCheck.jl`:
* `CHK_CASE=disk` (free disk R = 14): growth 6.197e-4 vs/Δx = the prototype (diskEigen q = 2 transposed: 6.2e-4).
* `CHK_CASE=earth` (free surface R3 = 20, fluid outer core R2 = 11, solid inner core R1 = 4, c_f = 0.9, ρ_f = 1.3):
  oscillatory growth 1.8e-3 vs/Δx; LU march 1500 Δx/vs bounded (max|u| 0.10–0.13, χ̈ 0.14–0.19);
  explicit march (predictor + k Jacobi corrections, ρ(I − D⁻¹A) = 0.61): k = 2 grows (χ̈ ×20 at 1500), k = 4 bounded.
* Existing checks: `freeEnd1D` unchanged (new code is not called); the `geometry` step fails in sliverAggregation
  (maxSteps, the tilted case) with and without the new file (pre-existing).
* Solid–solid (contrast) stays a prototype (interfaceEigen.jl, open); not needed for Paul (StagYY never cut).

## 3-D benchmark v2, "hf" set (21 Dec 2026, CMAME Table 8, Figs. cost3D/cost3Dlayer/cost3Dhill)

* Asked by N. Fuji (20 Dec evening): more phases and a higher frequency in a box without absorbing-boundary trouble.
  `CMAME_3D_SET=hf` (geometryCases3D.jl): Ricker 1 Hz, σ = 375 m, source 3 km, receivers 1/2 km, box ±12 km, 4 s;
  layer 2.5 km thick. The old set stays the default. Runs: `helpers/cmame/runHF3D.sh`, `runHF3D_layer.sh`;
  table and figures: `helpers/cmame/paper_figures/make_hf3D.jl`; logs in `helpers/cmame/outputs/hf3D/`.
* Reference = SPECFEM3D 0.5 km elements (8 MPI). The 375 m elements are not used: their DT was written rounded
  (0.000469 for 0.00046875, `%.6f`) while the source function used the exact DT, a 0.4 % misfit; now `%.10f`.
* Hill in the large box: the Gaussian tail lay millimetres above the node plane z = 0 and the ghost least-squares
  fits failed (LAPACK gesdd). The tail below 1 m is cut (hf only), in flexOPT and SPECFEM3D alike.
* Results: at 1 Hz (2.8–3.7 points per shortest S wavelength at 500–375 m) OPT3 is dispersion-limited (15–21 % at
  500 m); OPT5 375 m: 2.1/2.9 % flat, 3.9/5.6 % layer (GPU march 11–14 s), 1.5/1.9 % hill (implicit, 253 s).
  OPT5 on the hill works with ghosts + implicit BiCGStab; its cost is the cut-cell rows (4583 / 7999 configurations
  at 500 / 375 m, 50 / 82 min on 8 threads, against 25 configurations on the flat surface).
* Explicit lumped OPT3 on the hf hill (500 m, 160 steps) stayed bounded and differs from the implicit march by 3 %:
  not used (convergence of the corrections not established, ρ > 1 on the small hill).

## Hybrid predictor near27 + SPAI on the hill (21 Dec 2026, asked by N. Fuji) — `spaiPredictor.jl`
Explicit march of the 3-D hill with ghosts. Inside: near27. In a band |φ| < 2 or 3 Δx: one row q per unknown, least-squares minimum of
‖q A_patch − e_i‖ over the equations of the 3³ or 5³ patch, A = complete condensed rows (ghosts and transposed void rows). Start = centre
blocks inside and q in the band; the Jacobi sweeps (near27) update the inside nodes only. ρ(I − QA), hill3D, 500 m, CFL 0.3:

| box, scheme | band, patch | 0 / 1 / 2 sweeps | time of the q |
|---|---|---|---|
| tiny, OPT3 | near27 everywhere | 1.61 / 5.74 / 5.17 | |
| | 2 Δx, 3³ · 5³ | 0.68 / 0.38 / 0.36 · 0.68 / 0.31 / 0.24 | 1.7 · 8.7 s (450 nodes) |
| | 3 Δx, 3³ · 5³ | 0.68 / 0.39 / 0.39 · 0.68 / 0.31 / 0.16 | 2.0 · 14.9 s (675 nodes) |
| tiny, OPT5 | near27 everywhere | 1.51 / 5.94 / 5.20 | |
| | 2 Δx, 3³ · 5³ | 0.76 / 0.44 / 0.36 · 0.76 / 0.44 / 0.27 | 2.3 · 11.8 s |
| | 3 Δx, 3³ · 5³ | 0.76 / 0.44 / 0.39 · 0.76 / 0.44 / 0.27 | 2.8 · 22.1 s |
| small, OPT3 | near27 everywhere | 1.11 / 3.32 / 3.00 | |
| | 2 Δx, 3³ · 5³ | 0.68 / 0.33 / 0.32 · 0.68 / 0.32 / 0.15 | 11.2 · 75 s (2178 nodes) |
| | 3 Δx, 3³ · 5³ | 0.68 / 0.32 / 0.31 · 0.68 / 0.32 / 0.15 | 16.7 · 129 s (3267 nodes) |

(3–4 threads, loaded machine.) First predictor with ρ < 1 on a curved 3-D free surface. Two Δx and 3³ are enough. No two patches are equal
on the hill (a key per configuration gains nothing there; it would on a plane).
* Explicit march k = 2 (`FLEXOPT_P27_SPAI=2,1`, CPU): small box, 4 s: 8.4e-4 from the implicit march (3 Δx, 5³: 6.1e-4), 22 s against 46 s.
* Without sponge (closed box) bounded: OPT3 small 1200 steps, OPT3 tiny 4000 steps, OPT5 tiny 1200 steps (3 Δx, 5³).
* Prototype: the condensed operator is assembled (small boxes); the GPU march does not know the SPAI rows yet (src/ change, to be decided).

## General recipe for the cut rows (21 Dec 2026, asked by N. Fuji) — `cutRowsRecipe.jl`, `FLEXOPT_ROWS_RECIPE=1`
Question: one semi-symbolic recipe for a plane anywhere in the 5³ (later 7³) cube, stored once, instead of one computation per configuration.
Answer: the row is **linear in the moments of the cells**: row = Q · t(moments). Q depends on the scheme and the material only; the geometry (n, η of a
plane, a curved surface, several planes) enters through the moments alone, so no dictionary over n and η is needed.
Uniform material over the stencil: only 2 of the 1715 material Taylor coefficients of OPT5 contribute; the general contraction of `src` sums all of them.
* Same rows as `flexOPT._cutCellRowsWithMoments`: 8e-16 (OPT3), 3e-15 (OPT5) with a different random plane in every cell.
* hill3D (set hf), OPT5, 500 m, 7190 cut nodes: 64 s (6 threads; Q 7.6 s, 499 MB) against 2971 s (8 threads); all rows equal to 5e-15.
* Falls back to the general construction when the material varies over the stencils of the cut nodes. Not in `src/` (to be decided).
* `momentRecipe/momentRecipe.jl`: explicit table T (row = T m) for OPT3 (2187 × 8000, 140 MB, 3.4 s); too large for OPT5 (about 14 GB), hence the factored form.
* Next: the same for the interface blocks (Nitsche: flux, value, test gradient), fluid–solid and fluid–fluid; OPT 7³ not tested.

## Nodes grazed by the surface — decision of N. Fuji (21 Dec 2026), not implemented yet
A real topography passes very close to some nodes. Default: a tolerance eps; a node closer than eps·Δx to Γ is put on the surface
(φ = 0, the node belongs to the solid). Option for the user: regularised least squares instead.
Plan: prototype in dev/ (snapping of the sampled level set), scan of the distance 1e-1 … 1e-8 Δx on a plane and on the hill (ρ, long march,
misfit) to choose eps, then src/ (levelSets.jl, ghostBoundaries.jl) after his OK on the exact change.
Future paper (N. Fuji, 21 Dec 2026): sliding normals, i.e. a surface continuous through the cube instead of one facet per tetrahedron. In the recipe
only the moments (and the normals used by the ghosts) change; at present the moments use the level set linear in each Kuhn tetrahedron.
Question to settle with OPT5 at 250 m (`helpers/cmame/runPh3Dfine.sh`): does the boundary lower the order (Mizutani's remark)?

**In src since 21 Dec 2026 (agreed by N. Fuji):** the general recipe is in `src/cutCells/cutCellOperators.jl` (`_cutCellRowsRecipe`), used in 3-D
for the nodes whose whole stencil sees one material (one group per material, 16 nodes or more); variable material, 2-D and small groups keep the
former construction (`_cutCellRowsGeneral`, or `recipe=false`). Checks (`testRecipeSrc.jl`, ph grid, 500 m, random cut nodes), max |Δ| relative to the row:
| | nodes | A | L | R | recipe / former (8 threads) |
|---|---|---|---|---|---|
| OPT3 flat | 2000 | 1.9e-15 | 1.2e-15 | 1.2e-15 | 1.8 / 44 s |
| OPT3 flat, variable material | 100 | 1.7e-15 | 1.2e-15 | 1.2e-15 | |
| OPT3 hill | 2000 | 7.6e-15 | 4.6e-15 | 6.7e-15 | 2.6 / 44 s |
| OPT5 flat | 250 | 3.0e-15 | 1.9e-15 | 2.2e-15 | 24 / 150 s |
| OPT5 flat, variable material | 100 | 3.0e-15 | 1.9e-15 | 2.2e-15 | |
| OPT5 hill | 250 | 8.3e-15 | 9.7e-15 | 5.3e-14 | 25 / 146 s |
The 5.3e-14 is a source row of 2e-10 times the largest entry of R (round-off); relative to the matrix, the largest difference is 5.3e-15.
