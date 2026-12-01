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
#    (case coarse: 1.0 1.0 output/export_1kmiso -> output/flexopt_raw_1km)

# 2. flexOPT
cd ~/Documents/Github/flexOPT
julia --project=. -t auto dev/rawil_dec2026/run.jl step1 tiny   # model / source / stations check, memory estimate
julia --project=. -t auto dev/rawil_dec2026/run.jl step2 tiny   # OPT3 run (cached)
julia --project=. -t auto dev/rawil_dec2026/run.jl step3 tiny   # traces + wiggles vs A and B (prints the next commands)

# 3. ValaisRawilWaves: official comparison
julia +1.13 --project=. ../flexOPT/dev/rawil_dec2026/bridge/toNetCDF.jl ../flexOPT/dev/rawil_dec2026/outputs/step3_tiny/traces output/flexopt_tiny.nc
julia +1.13 --project=. benchmark/compare.jl benchmark/reference/gh200_1hz_full_v2.nc output/flexopt_tiny.nc 0.1 output/compare_flexopt_tiny_A.csv
```

Grid cases: `tiny` = dx 2 km (≈ 65 × 48 × 33 points, a few GB, compared at 0.1 Hz),
`coarse` = dx 1 km (≈ 130 × 95 × 66 points, ~45 GB of operators by the Greenland
estimate: at the limit of a 64 GB laptop; compared at 0.2 Hz). step1 prints the estimate.

## Numerics

* Recipe, operators, free surface and time marching: exactly the Japan Trench /
  Greenland chain (`famousEquations("3DsismoTimeIsoHeteroForce")`, OPT3,
  scaled Δ = 1, `numericalOperatorConstruction` + `prepareLinearSystem`,
  `apply_free_surface_3d` from `helpers/greenlandIceWater.jl`, lumped-future
  predictor–corrector). Same recipe cache (`data/semiSymbolic`).
* **Absorbing layers outside the box**, as the benchmark asks: Cerjan padding on
  the four sides and the bottom; the operator construction extends the edge
  columns, so the physical domain is the exported one.
* **Free surface**: staircase on the top solid node of each column (air = phase 0).
* **Source**: point moment tensor as the body force f_i = −M0 M_ij ∂_j g Mt(t), g a
  Gaussian of half-width 0.5 dx on the nodes, each ∂_j g rescaled so that the discrete
  force system carries exactly M0 M (step2 prints the check). Mt(t) = ∫ stf, the
  exported (1 Hz low-passed) moment rate, used as it is.
* **Stations**: bilinear combination of the four surrounding columns' top solid
  nodes; displacement stored every step, velocity by centred differences,
  resampled every 0.02 s (the references' sampling).
* Outputs: `outputs/step1_<case>/model_overview_*.png`, `outputs/step3_<case>/traces/`
  (raw traces + `run_info.txt`: grid, dt, timings, peak memory) and
  `record_section_*.png` (A black, B blue dashed, flexOPT red; same zero-phase
  Butterworth as `compare.jl`; one scale per component, raw amplitudes).

## Limits (read before comparing)

* **Elastic**: the export's Qp, Qs (Qs = 50 Vs) are not used yet. At 0.1–0.2 Hz this
  can leave several per cent of amplitude (rock Qs ≈ 135–170). The Japan Trench
  frequency-domain constant-Q route (`f_solve.jl`) is the natural next step.
* On a 1–2 km grid most of the Quaternary fill is gone (`min_fill = 0.5`), as the README
  says: the rock stations are the meaningful ones.
* The 3-D free-surface closure is a staircase that is not yet benchmarked in 3-D;
  this benchmark is a test of it.
