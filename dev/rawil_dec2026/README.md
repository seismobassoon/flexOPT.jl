# dev/rawil_dec2026 — Rawil (Valais) benchmark with OPT3 3-D

The Rawil scenario of [ValaisRawilWaves](https://github.com/tduretz/ValaisRawilWaves)
(`benchmark/`, prepared by Ludovic, Dec 2026): Mw 5.8 double couple near Rawil,
GeoValaisWallis3D model (topography, Quaternary fill, sediments, crust, Moho),
34 stations on the free surface, LV95 frame (flat, km), 40 s. Reference
seismograms: SeismicWavePC.jl on daint, A rectilinear and B curvilinear, at 1 Hz
and 2 Hz. Claude-authored; `src/` is not modified.

## The two environments

`benchmark/AGENTS.md` asks for two Julia environments that exchange files:
ValaisRawilWaves (Julia 1.13, NCDatasets, GeoValaisWallis3D) and flexOPT.
flexOPT has no netCDF reader, so `bridge/` holds two small scripts that run in the
**ValaisRawilWaves** environment:

* `bridge/toFlexOPT.jl <exportdir> <rawdir>`: `model.nc` → raw binary (`x y z`, `vp vs rho qp qs phase`),
  copies `source.csv stf.csv stations.csv`, and converts every `benchmark/reference/*.nc`;
* `bridge/toNetCDF.jl <tracesdir> <out.nc>`: flexOPT traces → the netCDF layout of `compare.jl`.

## Workflow

```sh
# 1. ValaisRawilWaves: export on an ISOTROPIC grid (OPT3 here needs dx = dz), then convert
cd ~/Documents/Github/ValaisRawilWaves
RAWIL_CONFIG=gh200_1hz_full_v2 julia +1.13 --project=. -t auto benchmark/export_benchmark.jl 2.0 2.0 output/export_2km
julia +1.13 --project=. ../flexOPT/dev/rawil_dec2026/bridge/toFlexOPT.jl output/export_2km output/flexopt_raw_2km
RAWIL_CONFIG=gh200_1hz_full_v2 julia +1.13 --project=. ../flexOPT/dev/rawil_dec2026/bridge/topography.jl output/flexopt_raw_2km   # true surface (0.25 km)
#    (case coarse: 1.0 1.0 output/export_1kmiso -> output/flexopt_raw_1km)

# 2. flexOPT
cd ~/Documents/Github/flexOPT
julia --project=. -t auto dev/rawil_dec2026/run.jl step1 tiny   # model / source / stations check, memory estimate
FLEXOPT_CPU_RECIPE=1 julia --project=. -t auto dev/rawil_dec2026/run.jl step2 tiny                       # cut cells (cached)
FLEXOPT_CPU_RECIPE=1 RAWIL_GEOMETRY=zigzag julia --project=. -t auto dev/rawil_dec2026/run.jl step2 tiny # zigzag (same volume operator)
julia --project=. -t auto dev/rawil_dec2026/run.jl step3 tiny          # traces + wiggles vs A and B (RAWIL_GEOMETRY as in step2)

# 3. ValaisRawilWaves: official comparison
julia +1.13 --project=. ../flexOPT/dev/rawil_dec2026/bridge/toNetCDF.jl ../flexOPT/dev/rawil_dec2026/outputs/step3_tiny/traces output/flexopt_tiny.nc
julia +1.13 --project=. benchmark/compare.jl benchmark/reference/gh200_1hz_full_v2.nc output/flexopt_tiny.nc 0.1 output/compare_flexopt_tiny_A.csv
```

Grid cases: `tiny` = dx 2 km (≈ 65 × 48 × 33 points, a few GB, compared at 0.1 Hz),
`coarse` = dx 1 km (≈ 130 × 95 × 66 points, ~45 GB of operators by the Greenland
estimate: at the limit of a 64 GB laptop; compared at 0.2 Hz). step1 prints the estimate.

## Numerics

* **Free surface: the 3-D chain of `dev/cutCells/run3D.jl`**, validated against SPECFEM3D
  (dev/cutCells README, `outputs/compare3D/errors.csv`: flat3D 3–4 %, oblique10/20 4–5 % with cut
  cells; zigzag identical on flat3D, 5–19 % on the oblique planes), packaged in
  `helpers/cutCellElastic3D.jl`: weak-form OPT3 recipe (`:weak_operator_optimized`, recipe cache
  version 9), level set φ = z − h(E, N) of the true topography (`bridge/topography.jl`) on the whole
  grid, `cutCellRows` (cut) or the stair-step level set (zigzag), void nodes extended
  (`sliverAggregation`) or pinned, condensed system, BiCGStab with the lumped blocks (1e-10).
  `RAWIL_GEOMETRY=cut | zigzag`. **No Dietrich mirror** (`apply_free_surface_3d` of
  `helpers/greenlandIceWater.jl` is a strong-form FD closure; the first run of 2 Dec 2026 used it
  and gave horizontals ×0.34).
* Volume operator cached in `data/operators/rawil_OPT3_<case>_*.jld2` (shared by cut and zigzag).
* **Absorbing layers outside the box**: Cerjan padding on the four sides and the bottom (edge
  values), the Cerjan weight re-applied on the cut rows (as run3D.jl).
* **Materials**: export values; above the export's top solid node every column keeps that node's
  values (the void is decided by φ, not by the export's phases). ≥ 3 void layers above the highest peak.
* **Source**: point moment tensor as the body force f_i = −M0 M_ij ∂_j g Mt(t), g a Gaussian of
  half-width 0.5 dx, then projected so that the discrete moments are exact: no net force and first
  moments exactly M0 M (step2 prints both). Before 8 Dec 2026 only the diagonal first moments were
  fixed: a net force of 4e-5 M0/m along x gave wrong v_x and a late long-period drift (diagnosed
  against SPECFEM3D on the same medium, `run.jl specfem` + `compare`). Mt(t) = ∫ stf, the exported (1 Hz low-passed) moment rate.
* **Stations** on the true surface h(E, N): trilinear on the full field (material + extended
  nodes), moved down by dx/8 steps only if a pinned void node would be used (step2 prints it).
  Velocity by centred differences, resampled every 0.02 s.
* Outputs: `outputs/step3_<case>_<geometry>/traces/` and `record_section_*.png` (A black, B blue
  dashed, flexOPT red; zero-phase Butterworth of `compare.jl`; raw amplitudes).

## Limits (read before comparing)

* **Elastic**: the export's Qp, Qs (Qs = 50 Vs) are not used yet. At 0.1–0.2 Hz this
  can leave several per cent of amplitude (rock Qs ≈ 135–170). The Japan Trench
  frequency-domain constant-Q route (`f_solve.jl`) is the natural next step.
* On a 1–2 km grid most of the Quaternary fill is gone (`min_fill = 0.5`), as the README
  says: the rock stations are the meaningful ones.
* At dx = 2 km the export has lost the sediments (Vs ≥ 2.7 km/s): the 1 Hz references are not
  the exact answer for this model (README of the benchmark, §4.3).

## Status and plan (8 Dec 2026)

* **SPECFEM3D_Cartesian on flexOPT's own medium** (`run.jl specfem`, stages/specfem3d.jl: tomography
  file = flexOPT's nodal model, true topography, same moment tensor and Mt(t), 2 km elements NGLL 5,
  20 km margin + Stacey, 8 MPI ranks, 12 min) agrees with SeismicWavePC A at 0.1 Hz (median misfit
  0.086 horizontal, 0.053 vertical): the 2 km medium is fine at 0.1 Hz, and SPECFEM3D is the reference
  for the numerics. flexOPT v2 (cut and zigzag alike) was off (0.84 / 0.45): a **net force of
  4e-5 M0/m along x** in the source (15-node Gaussian off the nodes) → wrong early v_x and a late
  long-period drift. **v3 fixes it** (exact discrete moments, no net force); not rerun yet.
* Labels are now `<case>[_sub<hash>]_<scheme>_<geometry>`: outputs `step3_<label>/`, `freq_<label>/`,
  `specfem3d_<case>[_sub…]_el…/`; `compare` collects every variant of the same box.
* **Sub-box** `RAWIL_SUBBOX="E0,E1,N0,N1,zbottom"` (km), e.g. `2572,2632,1106,1166,-30` (60 × 60 km,
  ~28 stations): for OPT5 (≈ 4.6 × the non-zeros of OPT3: > 100 GB at 2 km on the whole box) and the
  frequency domain (one sparse LU per frequency). SPECFEM3D is rerun on the same sub-box.
* **Frequency domain** (`run.jl freq`, helpers/cutCellElasticFreq3D.jl, NOT validated yet): src/cutCells
  takes the last coordinate as time, so the frequency equation is defined (in helpers, as a method of
  flexOPT.famousEquation, src/ untouched) with a dummy t: `3DsismoFreqIsoHeteroT`, m u − ∇·C∇u = F,
  pointsInTime = 1. K, M, Mg (sponge) each get the cut / zigzag rows, condensed as in run3D.jl;
  A(ω̃) = K − ω̃² M + iω̃ Mg, ω̃ = ω − iω_I; window 64 s, f ≤ 0.25 Hz (taper from 0.15), one LU per
  frequency; Mt(t) spectrum at complex ω̃. `RAWIL_FREQ_CHECK=1` runs the recipe + self-checks only.
* **OPT5**: `FLEXOPT_CUT_SCHEME=OPT5` (helpers/cutCellElastic3D.jl, as dev/cutCells/env.jl); the 3-D
  OPT5 recipes (time and frequency) have never been built: their symbolic generation may take long.
* Open: Q (attenuation) in both domains; `coarse` (1 km) for the whole box needs more memory than the Mac.

Order of runs (whole box first, then the sub-box matrix):

```sh
L=dev/rawil_dec2026/outputs; R="julia --project=. -t auto dev/rawil_dec2026/run.jl"
export FLEXOPT_CPU_RECIPE=1
# 1. whole box, OPT3 time, source fixed (v3)
$R step2 tiny; RAWIL_GEOMETRY=zigzag $R step2 tiny; $R step3 tiny; RAWIL_GEOMETRY=zigzag $R step3 tiny; $R compare tiny
# 2. sub-box: SPECFEM3D, then OPT3/OPT5 × time/frequency × cut/zigzag
export RAWIL_SUBBOX=2572,2632,1106,1166,-30
$R specfem tiny
RAWIL_FREQ_CHECK=1 $R freq tiny                       # minutes: frequency recipe + self-checks
for S in OPT3 OPT5; do for G in cut zigzag; do
  FLEXOPT_CUT_SCHEME=$S RAWIL_GEOMETRY=$G $R step2 tiny && FLEXOPT_CUT_SCHEME=$S RAWIL_GEOMETRY=$G $R step3 tiny
  FLEXOPT_CUT_SCHEME=$S RAWIL_GEOMETRY=$G $R freq tiny
done; done
$R compare tiny
```

### 8 Dec 2026, afternoon — first sub-box results (OPT3 time, source v3)

* Source v3 confirmed: moment error 2.8e-17, net force 6.3e-20 M0/m in the step2 log.
* Sub-box vs SPECFEM3D at 0.1 Hz, direct wave (0–6 s), medians x/y/z: cut 0.15 / 0.07 / 0.20 (peaks 0.99 / 1.04 / 0.98);
  zigzag 0.12 / 0.20 / 0.23 (peaks 1.03 / 1.16 / 0.80). The early x error of v2 is gone.
* After ~8 s the misfit explodes (1.3–1.6 over 40 s): flexOPT keeps the direct-wave amplitude to 35 s
  (rms 1e-3) while SPECFEM3D decays to 1.5e-5. The whole-box v2 runs had the same plateau (3.5e-4 vs 5e-5).
  Diagnosis: the Cerjan layer (10 cells, edge factor exp(-3) per step) is a wall at 0.1 Hz (λs ≈ 17 cells),
  not the net force. Now 20 cells, damping 0.12/P² (config.jl, ENV RAWIL_CERJAN_CELLS / RAWIL_CERJAN_DAMPING).
  Not yet tested: `bash dev/rawil_dec2026/runAll.sh test_sub`.
* freq: the WYYKK report plot crashed on the single time node (pointsInTime = 1); skipped by a narrower
  method in helpers/cutCellElasticFreq3D.jl, src/ untouched.

### 8 Dec 2026, evening — Cerjan 20 cells: direct wave better, late energy still there

* OPT3 cut, sub-box, vs SPECFEM3D at 0.1 Hz, 0–6 s: 0.13 / 0.05 / 0.07 (x / y / z), peaks 0.91 / 1.03 / 0.99.
* 25–40 s: still ~1e-3 (SPECFEM3D 1.5e-5). The late signal is 80 % common to all 28 stations, period ≈ 15 s:
  a motion of the whole box, not reflections (which would differ from station to station), and it did not
  change with 10 → 20 Cerjan cells. Diagnosis: the Mt(t) step leaves a static displacement that the Cerjan
  weights (on displacements) keep pulling to zero in the padding.
* Change: RAWIL_SOURCE_KIND = rate (default): time function stf = dMt/dt, marched field = velocity,
  no static field. `moment` keeps the previous behaviour. Not yet run.

### 9 Dec 2026 — rate source changes nothing (as it must), velocity sponge

* The run with RAWIL_SOURCE_KIND = rate gives the same traces as the moment source to 3 digits: the
  system is linear and time-invariant, so the response to dMt/dt IS the time derivative of the response
  to Mt. The rate source is kept (no differencing) but it is not a fix.
* What the data say: no drift (station-mean displacement stays at the SPECFEM3D static offset, a few mm),
  but a ~15 s oscillation around it, 70–80 % common to all stations, 2–3× weaker on the whole box (padding
  farther from the source). Remaining hypothesis: the Cerjan weights act on displacements, so on the
  static field they are a spring in the padding.
* Test: RAWIL_SPONGE = velocity (default): operator without Cerjan weights, u ← u_prev + G (u − u_prev)
  on the padding nodes after each step. `cerjan` keeps the old behaviour. Volume operator rebuilt.

### 10 Dec 2026 — velocity sponge validated on the sub-box (OPT3 cut, time)

* vs SPECFEM3D, 0.1 Hz, 40 s, medians over 28 stations: horizontal peak 0.96, misfit 0.156; vertical 0.97,
  0.138 (A vs SPECFEM3D: 0.105 / 0.112). 0–15 s: 0.13 / 0.06 / 0.07. Late rms 25–40 s ≈ 7e-5 (SPECFEM3D 4e-5).
  The ~15 s ringing came from the Cerjan weights on displacements; RAWIL_SPONGE = velocity is the default.
* zigzag sub-box and the whole box still have the old Cerjan traces: to rerun.
* freq self-check: crashed again in the WYYKK report (empty figure without Axis); fixed in the helper.
