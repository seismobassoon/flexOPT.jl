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
