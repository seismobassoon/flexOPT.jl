# dev/japanTrench_nov2026 — Japan Trench box (towards a Vs / Qs inversion)

**Since 2026-12-01**: box down to **150 km** below sea level (mantle wedge and
slab inside), teleseismic P plane wave from the south (p = 0.06 s/km,
back azimuth 160°, sheet at 130 km), and a **frequency-domain** version
(`f2`–`f4`, `fcomp`) with constant-Q complex moduli. See "Frequency domain" below.

Region of Yamaya, Kubo, Shiomi & Takemura (2024, *JGR Solid Earth* 129,
e2024JB029944; S-net + F-net CMT with 3-D Green's functions), but a small
box first: centre **37°N 142°E**, **±200 km east and north**, down to
**80 km below sea level**. Claude-authored; `src/` is not modified.

```sh
julia --project=. -t auto dev/japanTrench_nov2026/run.jl step1            # quick, dx = 5 km
julia --project=. -t auto dev/japanTrench_nov2026/run.jl step1 standard   # dx = 2.5 km
julia --project=. -t auto dev/japanTrench_nov2026/run.jl step1 full       # dx = 1 km (model only)
julia --project=. -t auto dev/japanTrench_nov2026/run.jl step2 coarse     # plane wave, OPT3 3-D, dx = 8 km
julia --project=. -t auto dev/japanTrench_nov2026/run.jl step3 coarse     # fences + wiggle record sections
julia --project=. -t auto dev/japanTrench_nov2026/run.jl step4 coarse     # movie (~20 s)
julia --project=. -t auto dev/japanTrench_nov2026/run.jl all quick        # everything at dx = 5 km
```
Grid cases: `coarse` 8 km (Cerjan 10 cells), `quick` 5 km (12), `standard` 2.5 km (16), `full` 1 km (20).

## Model (step1)

* **Box**: `GeoPoints.constructLocalBox`, `axis_angle_deg = 90` → x east,
  y north, z up. True Cartesian frame: sea level is ~6 km below the tangent
  plane at the corners, so `altMin` is lowered by that much and every column
  has ≥ 80 km below sea level. Top = 3 km + one air cell.
* **Material**: `getParamsAndTopo(...; velocity_model=:NIED)`, exactly the
  Kirishima recipe: planet1D PREM by radius (ρ, Vp, Vs, **Qμ, Qκ**), NIED
  Vp/Vs where confidence ≤ 0.8 (otherwise PREM), GMT `earth_relief_15s`
  topography/bathymetry, sea water (1.03 g/cm³, 1.5 km/s) between sea floor
  and sea level, air above. Point sampling (no sub-cell mixing yet).
* Solid Vs raised to **1.0 km/s** as in the paper (§3); Vp kept.
* Cached: `data/dev/japanTrench_nov2026/model_<hash>.jld2` (`--redo=model`).

Figures (`outputs/step1_<case>/`): `model_map` (solid-top elevation, top Vs,
NIED coverage), `model_depth_slices` (Vp, Vs, NIED mask at 5–70 km),
`model_section_EW` / `model_section_NS` (Vp, Vs, ρ, Qμ through the centre).

## Ocean: currently AIR in step1 (src bug), used as a load in step2

`getParamsAndTopo` (src/GeoPoints/getSeismicParamTopo.jl) tests
`topography < alt → air` **before** `topography ≤ alt ≤ 0 → water`, so every
point between the sea floor and sea level is air: no water cell exists, the
step1 sections show air down to the sea floor, and the circle on `model_map`
is sea level stepping through the cells (land < 2 km is hidden at 5 km).
Fixed in src on 2026-12-17 (water tested first). step1_model.jl turns the water cells back into
air when `OCEAN_LOAD = :top_density`, so step2/3 see the same model as before.

For step2 this is what "ocean as a burden" needs: the rock top of an oceanic
column is the sea floor and carries the free surface. `ocean_load.jl` reads the
water depth h from the same GMT grid (cache `data/topoViaGMT`) and adds
ρw h / dx to ρ of the top rock cell (λ, μ unchanged). One ρ per node acts on
all three components: the horizontal inertia of the sea floor is overestimated
(an inviscid ocean loads the vertical motion only). `OCEAN_LOAD = :none` turns
it off.

## Plane wave (step2)

* OPT3 3-D, same recipe file as Greenland (`data/semiSymbolic`), Cerjan on the
  four sides and the bottom, `apply_free_surface_3d` (helpers) on the rock top
  (land surface + sea floor, staircase, not benchmarked in 3-D yet),
  lumped-future predictor–corrector.
* Source = smooth horizontal sheet at z = −65 km of moment density
  m = M w(x,y) G(z) r(t − p·x_h): f = −∇m for **P** (curl-free), f = ∇m × a for
  SV/SH (div-free). p = sin 45° / V(sheet layer), Ricker 20 s, Tukey taper
  60 km inside the box, Gaussian of half-width 1.5 dx in z. The sheet also
  sends a down-going wave into the bottom Cerjan layer. Default: P, towards
  azimuth 270° (coming from the trench side). Change in `config.jl`.
* Stored: 3 components on every rock-top node every 0.5 s; E–W (y = 0) and
  N–S (x = 0) sections every 2 s. Cache `opt_<case>_<hash>.jld2`, `--redo=opt`.
* step3: `ocean_load`, `fence_uz`, `fence_ux` (3-D fences at 6 times),
  `record_EW`, `record_NS` (wiggles, x/y/z, red = imposed p). step4:
  `planewave_<case>.mp4`.

## Frequency domain (f2, f3, f4, fcomp) — 2026-12-01

```sh
julia --project=. -t auto dev/japanTrench_nov2026/run.jl f2 tiny     # 10 km grid, Q on
julia --project=. -t auto dev/japanTrench_nov2026/run.jl f3 tiny     # fences + record sections (outputs/f3_tiny)
julia --project=. -t auto dev/japanTrench_nov2026/run.jl f4 tiny     # movie
julia --project=. -t auto dev/japanTrench_nov2026/run.jl fcomp tiny  # Q off vs the time-domain run (runs step2 if needed)
```

* Equation: new `famousEquation` **`3DsismoFreqIsoHetero`** in
  `src/motorsOPT/famousEquations.jl`: `m u − ∇·(C:∇u) = F` with m, λ, μ all
  spatial fields, OPT3 recipe in space only (`pointsInTime = 1`, as the
  validated Poisson OPT3), cached in `data/semiSymbolic/elastic3DFreq_OPT3_*`.
* Because the operator is linear in (m, λ, μ), four assemblies give it for
  every frequency (e^{iωt}):
  `A(ω̃) = −ω̃² M[ρ] + iω̃ M[ργ] + K[λ, μ] + c(ω) K[κ/Qκ − 2μ/(3Qμ), μ/Qμ]`,
  `c(ω) = (2/π) ln(ω/ω_ref) + i` (constant Q, ω_ref = 1 Hz), `ω̃ = ω − iω_I`
  (complex frequency as in DSM, ω_I = ln 50 / 256 s). Q = planet1D (PREM: Qμ 600
  in crust and lid, 80 below 80 km). Operators cached in `data/operators/`.
* Absorbing: physical box + `SPONGE_CELLS` (12/12/16/24/40) on the sides and the
  bottom, edge model extended, mass damping γ0 (d/L)². Free surface: the
  staircase closure `apply_free_surface_3d` (land + sea floor); ocean = load on
  the top rock cell, as in step2.
* Source: the same sheet as the time domain (`stages/planewave_sheet.jl`),
  Ricker spectrum × e^{−iω̃(t0+τ)}; `FREQ.sheetInSponge = true` makes it full
  amplitude over the whole box (taper inside the sponge) for science runs.
* One sparse LU per frequency (UMFPACK), 38 frequencies (Δf = 1/256 s, up to
  0.15 Hz). Spectra kept at the rock top and on the two sections; `f_series.jl`
  turns them into the same arrays as step2, so step3/step4 figures are reused.
* Sizes: tiny 10 km ≈ 0.4 M complex unknowns, coarse 8 km ≈ 0.6 M. Start with
  tiny and watch the memory of the first LU.
* `fcomp` = benchmark: frequency (Q off) vs time domain on the same box/model/
  source, raw traces, u_x and u_z, E-W and N-S lines (`outputs/fcomp_<case>`).
  Early arrivals must agree; late ones differ (Cerjan vs sponge + ω_I).

`obs1d/` (Python, 2026-12-01): exact layered plane-wave seismograms at OBS
along 37°N for PREM / water load / real water / NIED column — the 1-D
reference the 3-D runs should reproduce for flat layering.

Next (not done yet): water as a real fluid (q = P/ω, coupled on the cut-cell
sea floor), PML, 10 s on stella.

## Notes for the next steps

* Grid vs period (OPT3, ~4 points per S wavelength at Vs = 1 km/s):
  quick 5 km → ≳ 20 s (the paper's 20–50 s band), standard 2.5 km → ≳ 10 s.
* Qs starting model = PREM Qμ (600 in crust and lid; 80 below 80 km depth,
  which the bottom cells near the centre reach). NIED has no Q.
* ρ comes from PREM, not from NIED Vp (a Vp–ρ relation could be added).
* The ocean is up to ~7.5 km deep near the trench: at 5 km it is 0–2 cells
  of Vs = 0. μ = 0 cells are untested in the elastic OPT operator.
* No free surface / Cerjan / source yet; NIED offshore coverage is shown
  in `model_map` and the NIED rows of `model_depth_slices`.
