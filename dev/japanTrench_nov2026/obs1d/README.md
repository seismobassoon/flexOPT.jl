# obs1d — teleseismic P at OBS, exact layered (1-D) solution (2026-12-01)

Quick reference for the 3-D runs, made in ~15 min for a meeting with Lina.
Plane P wave (p = 0.06 s/km, back azimuth 160°, Ricker 20 s, unit displacement
amplitude at 150 km depth) through a stack of layers, global-matrix solution
(Aki & Richards convention), constant-Q complex velocities. Six OBS positions
along 37°N (141.6–143.6°E; water depth from the step1 GMT grid). Models:

1. PREM (isotropic, no ocean), free surface at the sea floor
2. PREM + water **load** (mass ρw h on the sea floor, vertical only)
3. PREM + **real water** (acoustic layer, pressure-free sea surface)
4. real water + the **local NIED column** under the OBS (step1 quick model,
   5 km cells, Vs ≥ 1 km/s), PREM below ~87 km — a 1-D column, not 3-D.

Checks: uniform half-space gives the exact free-surface amplification
(|uz| = 2 at p = 0; 1.7303 / 1.0369 for uz/ux at p = 0.06 s/km, = theory), and
both water treatments reduce to the free surface as h → 0.

```sh
python3 obs1d.py data/dev/japanTrench_nov2026/model_e2f9da7d.jld2 data/topoViaGMT/topoViaGMT_5b69c632.jld2 <outdir>
```
(needs numpy, h5py, matplotlib; the two caches are the step1 `quick` model and
its GMT grid, both built with the 80 km box).
