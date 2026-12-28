# dev/new_Paul_models — figures of Paul's StagYY models

```sh
julia --project=. -t auto dev/new_Paul_models/run.jl                      # all models
julia --project=. -t auto dev/new_Paul_models/run.jl figures G1m20_sb21    # one model
```

Data folder: `ENV["PAUL_MODELS_DIR"]`, default
`/Users/nobuaki/IPGP Dropbox/nobuaki fuji/PhysChemSelfConsistantModels_for_neutrino_and_seismic` (one `<model>/Output/` per model).

Output: `outputs/figures_<model>/`
* `<snap>_<field>.png` — 2-D scalar fields: full field, lateral anomaly (minus
  radial mean), radial mean/min/max. Fields spanning > 3 decades (eta, ed, str,
  vd, hpe, plast) are shown in log10.
* `<snap>_vp.png` — v_φ, v_r, |v| (cm/yr) and pressure (GPa).
* `<snap>_cs.png`, `_hf.png`, `_cr.png` — surface fields vs angle, one panel per
  stored z-layer (units assumed: m, W m⁻², m).
* `<snap>_00_overview.png` — every 2-D scalar field of the snapshot on one sheet.

Reading: all through `src/batchFiles/batchStagYY.jl`. `lib/paulStagYY.jl` adds
only what batchStagYY lacks: vector files have an extra scale-factor word after
the header and one ghost point per block (`readField(...; xyghost=1)`), and
surface files (nz ≤ 2). `stages/config.jl`: grid size, seam blending (0 = raw), skipped fields.

## Pseudo electron density

`<snap>_01_electron_density.png`: nₑ = N_A ρ Yₑ from `rho` and `bs`, with
Yₑ = Yₑ,hz + w·(Yₑ,MORB − Yₑ,hz) (w = mass fraction of basalt). End-member
compositions (mol% NCFMAS, from Paul) are in `stages/config.jl`; Yₑ is computed
from them (harzburgite 0.495573, basalt 0.495049). `bs` is a mass fraction.
Panels: Yₑ, nₑ, lateral δln nₑ and δln Yₑ (%), rms of δln ρ, δln Yₑ, δln nₑ vs depth.

## Synthetics and phase windows

```sh
julia --project=. -t auto dev/new_Paul_models/run.jl synthetics    # 6 FD3 runs (cached), sections, snapshots
julia --project=. -t auto dev/new_Paul_models/run.jl phases        # PREM τ–p windows, δt, dlnA, ray maps
```

* Models: PREM (planet1D; crust + ocean replaced by the LID) and
  PREM × (1 + δlnVp, δlnVs, δlnρ) for `G1m20_sb11` 03140 and `G1m20_sb21` 03240;
  δ = lateral anomaly of Paul's Pvel, Svel, rho (field / radial mean − 1, unit-free),
  mantle only, clipped ±10 %. The spherical average of both is PREM itself.
* FD3 on the closed curved free surface of scripts/earth2D_StagYY_neutrino_seismo.jl,
  dx = 10 km, T = 30 s, 2400 s, one dt for all runs.
* Sources: 200 km depth under the north, east, south and west points (φ = 0, 90, 180, 270°;
  `SEISMO_SOURCE_ANGLES`), 45° in-plane thrust
  (Mrr = M0, Mtt = −M0), M0 = 1e15 N m per m, smooth moment step; every source
  is the north one rotated by its angle. 2-D = line source (cylindrical spreading).
* Stations every 2° all around (φ = 0 north pole, 90 = +x, 180 south pole),
  20 km deep: u_vertical = u·e_r, u_horizontal = u·e_φ (radial SV; no SH in P-SV).
  All seismograms: `outputs/synthetics/synthetics.jld2`.
* Phase windows: PREM first arrival (dev/raytheory τ–p) −25/+45 s, ground velocity,
  cross-correlation delay model − PREM (±15 s) and ln amplitude ratio;
  hollow/faded = another phase predicted in the window. Table:
  `outputs/phases/phase_measurements.csv`. Cache: `data/dev/new_Paul_models/`
  (`--redo=fd3`, `--redo=taup`; bump `codeVersions.jl` after code changes).

Every figure is also copied to `<PAUL_MODELS_DIR>/tell_me_if_you_dont_want_these_files_that_could_take_some_space/<step>/`
(`PAUL_FIGURE_MIRROR`, empty string = off).

## OPT5 synthetics (flexOPT, replaces the FD3 engine?) — status 2026-12-19

```sh
OPENBLAS_NUM_THREADS=1 julia --project=. -t 4 dev/new_Paul_models/run.jl synthetics_opt5          # 3 models × 4 poles
PAUL_OPT5_POLES=north OPENBLAS_NUM_THREADS=1 julia --project=. -t 4 dev/new_Paul_models/run.jl synthetics_opt5   # what was run
```

Files: `stages/synthetics_opt5.jl`, `lib/paulOPT5.jl`, `SEISMO_OPT5` in `stages/config.jl`
(every field has a `PAUL_OPT5_*` ENV override, all enter the cache key), `CODE_VERSION["opt5"]`.
Diagnostic (not a stage): `opt5_stability_check.jl` (same system marched with one LU, no lumping).
Cache `data/dev/new_Paul_models/opt5_<model>_<pole>_<hash>.jld2`, same Dict keys as the FD3 runs
("time" on a 1-s axis, "uVert", "uHoriz", "snapshots", ...), so `lib/paulSeismoFigures.jl` is used unchanged.
FD3 runs to compare with are read (read only) from `PAUL_FD3_CACHE_DIRS` (this checkout, then the main checkout).

* Scheme: famousEquations "2DsismoTimeIsoHeteroSingleForce", OPT5 recipe (5 points in space,
  B-spline order 1, offset 2, 3 points in time, supplementary order 2, weak form,
  `:weak_operator_optimized`), scaled coordinates (Δ = 1; ρ' = ρ/ρ̄_mantle, λ', μ' × (dt/dx)²/ρ̄).
  Explicit march: lumped future blocks (`prepareLumpedFuturePredictor`), start u = 2uⁿ − uⁿ⁻¹,
  k = 2 defect corrections per step, threaded CSR products. Residual stays ≤ 3e-5.
* Same disk, models (PREM with LID; PREM × StagYY anomalies), sources, stations as FD3.
  Source: the moment tensor of `poleSource` as a nodal force density f_i = M_ij ∂_jℓ_n(x_s)/dx²
  on the 5 × 5 tensor Lagrange stencil around the exact source point (zero net force, exact
  first moment: the 5-point analogue of the FD3 force couples); m(t) = smooth step with the FD3
  spectrum (erf form of `momentHistory`). Receivers: the FD3 station points, 4 × 4 Lagrange on
  material nodes, rotated with the same e_r/e_φ.
* dx = 20 km, dt = 0.30 dx/(√2 vp_max(1+clip)) = 0.281 s, 8536 steps for 2400 s.
  Points per S wavelength at T = 30 s: 5.5 (upper mantle 3.69 km/s), 4.7 (inner core) — FD3 has 11.1 / 9.5.
  dx = 10 km would cost ≈ 8× (≈ 1.5–2 h a run on 4 threads with the other jobs running): not done.
* Cost (4 threads, machine shared with two other Julia jobs): recipe 8 s (cached), operator
  assembly 45–65 s + 7–20 s prepare per model (grid 663², 440 k material nodes, nnz A 43.8 M,
  L 87.6 M), march 0.064–0.078 s/step → 550–665 s per run; RSS ≈ 7.5 GB.

### What was needed to make it stable (evidence: logs `paul_*.log` in the session scratchpad)
1. **Fluid outer core (μ = 0, displacement formulation, as FD3)**: exponential growth just below
   the CMB (r ≈ 3412–3446 km) from ≈ 800 s, ×3 (dx 40) / ×4 (dx 20) per 120 s, identical at
   cfl 0.30 and 0.45 → a semi-discrete (operator) mode, not a time-step one. Fixes tried: vs floor
   1 km/s in the core (stable; changes the physics), **Gaussian smoothing of μ across the CMB with
   σ = dx, vp kept** (chosen: `cmbTaper = 1`). The same mode then appeared at the ICB (r = 1280 km,
   from ≈ 1600 s) → the ICB step is smoothed the same way. Both change the model within ±2σ = ±40 km
   of the CMB/ICB. A proper fix is a u–P formulation for the core (src/fluidSolid, frequency domain only).
2. **Free surface**: the template `:pinned_void` (pin the void nodes) is stable but is *not* a free
   surface: surface-wave and near-surface energy missing (vert rel. L2 1.23, dlnA +0.25 at dx 20,
   1300 s). Cut cells on the exact circle (`src/cutCells`, `surface = :cut`) and the zigzag variant
   grow from 600–900 s (dx 40 and dx 20, cfl 0.30 and 0.45, k = 2 and 4); the LU march
   (`opt5_stability_check.jl`, cut, dx 40) grows the same way (×14 per 100 s from 500 s, r ≈ 6530 km)
   → an operator mode of the cut-cell rows on this curved surface, not the lumping.
   **Chosen: `surface = :air`** — 12 cells of "air" around the planet: the LID values times
   w(r) = ε^clamp((r − R)/L, 0, 1), ε = 1e-2, L = 2 dx (same velocities, impedance ratio 1e-2:
   reflection coefficient −0.98). Undamped, an air mode grows at r ≈ R + 1–3 dx from ≈ 800 s
   (dx 40); a velocity damping γ = 0.2 s⁻¹ on the air nodes (`airDamping`, all air nodes,
   `airDampPower = 0`) removes it (dx 20, 2400 s, residual 5e-6). Weaker damping
   (γ = 0.05 s⁻¹ × (1 − w)²) is stable at dx 40 but grows at dx 20 from ≈ 1100 s.
   Cost of the damping: at dx 40 the rms of 300–780 s ground velocity at 10–40° is ≈ 1.5–2× lower with
   γ = 0.2 (weighted (1 − w)) than with γ = 0.05 (1 − w)²; part of that is surface/near-surface
   energy taken out by the damped air. Not a clean free surface; open.

### Comparison with FD3 (north source, 3 models; `outputs/synthetics_opt5/`)
* `opt5_vs_fd3_<model>_north_{vert,horiz}.png|pdf`: raw wiggles FD3 (black) vs OPT5 (red), one scale
  per panel, rel. L2 per station on the right. `opt5_vs_fd3_traces_<model>_north.png|pdf`: single
  traces at 16, 30, 44, 60, 76°. Table `opt5_vs_fd3_misfit.csv`.
* rel. L2 of ground velocity over 0–2400 s, Δ ≥ 10°: median 1.01 (vert) / 1.01–1.02 (horiz), all models.
  First arrival (own onset, −20/+40 s, 10–90°): cc median 0.75–0.79 (vert, P) / 0.56–0.58 (horiz),
  δt(OPT5 − FD3) median +2 s (1-s sampling), ln(A_OPT5/A_FD3) median −0.5 (vert) / −0.75 (horiz).
  The τ–p windows (−25/+45 s, ±15 s lag) give δt −1.6 to −1.9 s (P) / −0.1 to +0.7 s (S) with
  many lags at the ±15 s bound and dlnA +0.4 (P) / +0.9 (S): the two window choices disagree,
  i.e. these numbers are not robust.
* What the single traces show: onset times, shapes and amplitudes of the first P and S pulses agree
  (e.g. P and S at 76°); FD3 then carries a long train of 20–25-s oscillations after every arrival
  that OPT5 does not have, and that is what dominates rel. L2. OPT5 dx 40 has more such trailing
  oscillations than OPT5 dx 20 (smaller with refinement), which points to numerical dispersion
  (FD3: 2nd order, staircase free surface); part of the difference may also be surface /
  near-surface energy removed by the damped air (above). Not settled: the decisive check (OPT5 at
  dx 15 or 10 km, or FD3 at dx 5 km) was not run.
* Correction (19 Dec, on reading opt5_vs_fd3_traces_PREM_north): the big FD3 trains are mostly
  Rayleigh waves, not dispersion. They arrive at about 4 km/s (16° ≈ 450 s, 44° ≈ 1220 s, 60° ≈ 1400 s,
  76° ≈ 1350–1500 s), are largest on the vertical, and grow with distance relative to the body waves.
  The OPT5 run lacks them because the damped "air" layer is not a free surface. The blocker for
  replacing FD3 is therefore the free surface of the curved disk (cut cells unstable from 600–900 s, see
  above), not resolution.
* Gallery from OPT5 (new names, FD3 ones kept): `opt5_section_overlay_north_{vert,horiz}.png|pdf`
  (the paper gallery uses the FD3 `synthetics/section_overlay_north_vert`), `opt5_section_north_*.png`,
  `opt5_snapshots_north.png`. Only the north source has been run.
* Verdict (2026-12-19): stable and cheap, but not yet a validated replacement for FD3 — the
  free surface is an approximation with damping, the CMB/ICB are smoothed, and dx is twice FD3's.

### Open
* A stable OPT5 free surface on the curved boundary (cut cells grow, air needs damping).
* Fluid core without smoothing (u–P in the time domain).
* Convergence check (dx 15 / 10 km) to say which of FD3 / OPT5 is right in the coda.
* East, south, west sources (`run.jl synthetics_opt5` with the default poles, ≈ 10 min a run).

## Features: which measurement separates sb11 from sb21?

```sh
julia --project=. -t auto dev/new_Paul_models/run.jl features
```

Windows: the PREM phase windows (−25/+45 s) and fixed 200-s windows over the record.
Features of the ground-velocity segment: ln rms (variance), ln peak, spectral centroid
and bandwidth (mHz), energy duration t90−t10, energy-centroid time, kurtosis,
cross-correlation delay and decorrelation against noise-free PREM, ln H/V.
Coda after each phase window (150 s): number of distinct later arrivals (envelope maxima
> 20 % of the phase peak, ≥ 15 s apart), ln(coda / phase energy), envelope decay rate.
Phase pairs at the same station (`FEATURES.pairs`, e.g. ScS/S, PcP/P, SKS/S, SS/S):
ln amplitude ratio and differential cross-correlation delay (source and site cancel).
Each model trace gets 20 realisations of band-limited Gaussian noise (5 % of the
median PREM trace rms, one level per source and component); per station z = Δ(mean)/sqrt(var₁ + var₂); score = number of
stations with |z| > 2. Outputs `outputs/features/`: `feature_scores.csv` (ranked),
`features_scores_<pole>.png` (feature × window map), `features_00_ranking.png`,
`features_01_top.png` (best 12 vs φ), `feature_values.jld2`. Settings: `FEATURES` in
`stages/config.jl`.

## Neutrinos: 4 surface detectors

```sh
julia --project=. -t auto dev/new_Paul_models/run.jl neutrinos
```

Detectors 2.5 km deep at the source angles (north, east, south, west), atmospheric
νe/νμ/ν̄ (Daemonflux, CC cross sections, perfect detector 20 Mt × 1 yr), both sides
of each detector (rays towards decreasing / increasing φ). nₑ = ρ Yₑ: PREM (Z/A 0.466
core, 0.4955 mantle) and PREM × (1 + δlnρ)(1 + δlnYₑ) for sb11/sb21, δlnYₑ from bs with
Paul's end-members. creationPaths shoots only from the north pole, so the nₑ field is
rotated / mirrored for each detector side (src/ untouched). Outputs `outputs/neutrinos/`:
`nu_00_maps` (δln nₑ, detectors, rays), `nu_01_bars_e|mu` (rms δN/N vs PREM and
√Δχ²(sb11 vs sb21) per detector, per zenith class × energy band), `nu_02_<det>_e|mu`
(δN(E, cosθ) maps), `neutrino_table.csv`. Cache: `nu_*` in data/dev/new_Paul_models.

Sparse bins (as the ANR figure: Δlog₁₀E = 0.1, Δcosθ = 0.05, 20 × 20) at `NU.coarse.exposureMtYr`
(1 Mt·yr): post-processing of the cached runs, `nu_03_bars_sparse_e|mu` (δN/N and √Δχ² per detector
on the sparse bins) and `nu_04_sparse_<det>_e|mu` (δN maps with N_PREM contours, core lines, and
(sb11 − sb21)/√N in σ per bin), `neutrino_table_sparse.csv`.

### 20 Dec 2026: `PAUL_OPT5_SURFACE=ghost` — surface, CMB and ICB cut on their circles, outer core in u–χ
`lib/paulOPT5UChi.jl` (uses src/cutCells/ghostBoundaries.jl). No air, no μ smoothing, no damping. PREM north,
dx 20 km, k = 4 Jacobi corrections: 554 k unknowns, nnz A 28 M, 0.032 s/step, 2400 s in 270 s, **stable**
(residual ≤ 6e-4). Versus FD3 (dx 10): vert rel. L2 median 1.30, horiz 1.33; first-arrival δt +16/+17 s
("own onset", cc 0.66/0.57), τ–p P window +10 s. The traces show a large late train on the vertical at
16–44° at Rayleigh times (≈ 3.7 km/s), which the air runs lacked, but OPT5 is visibly longer-period than FD3
and early phases are shifted. Not clean enough to replace FD3 yet: open = why the onsets are late (source/receiver
reduction near the ghosts? dx 20 dispersion? to check with dx 10) and the bandwidth difference.
Cached as `opt5_PREM_north_<hash>` with "surface" => "ghost" in the key; figures in outputs/synthetics_opt5/.

### 20 Dec 2026 (night) — the ghost delay was the corrector, not the boundaries

Nobu: FD3 is no longer the reference; check the OPT5 arrival times against PREM ray theory
(`opt5_theory_times.jl`: τ–p times of dev/raytheory, onset picker = first |u| above 5 % of the window maximum,
minus the same pick on the analytic 2-D pulse, moment rate ⊛ t^(−1/2), placed at the PREM time).

* The ghost run (dx 20 km, k = 4) was late by a delay that grows with distance (P +27 s at 70°, S +40 s against
  the :air run, ≈ 4 % slow). Cause: its corrector used plain Jacobi (1/diag A). Jacobi damps the smooth
  (long-wavelength) part of the error slowest, which is exactly the seismic signal: after 4 corrections the
  acceleration keeps ~10 % of its error and the effective wave speed drops by a few %. The :air runs use the
  lumped-future predictor (row sums), exact on constant modes.
* Fix (lib/paulOPT5UChi.jl): dinv = 1 / (row sum of A over the columns of the same field); falls back to the
  diagonal on rows whose row sum is not of the sign of the diagonal or below 0.3 |diag| (0 rows on PREM).
  `PAUL_OPT5_PRECOND=jacobi` restores the old one; the run cache key now carries it ("uchi" => ("v2", …)).
* dx 40 km, 800 s: ghost (lumped) − air cross-correlation lag 0 s at 20–90° (cc 0.97–1.00), was +16…+26 s.
* P onset − PREM (median over 10–90°): ghost lumped dx 40 −1.2 s; air dx 20 −1.3 s; air dx 40 −2…−3.5 s;
  old ghost Jacobi dx 20 +4.8 s; FD3 dx 10 −2.1 s. S (peak picker, 50–90°, where it is clear of the P coda):
  air dx 20 −2…−7 s. PcP and ScS are not separable with these pickers at a 30 s period (they ride on P/S codas).
* dx 10 km (2.2 M unknowns, 16 min march on 8 CPU threads): P onset − PREM median −0.3 s, S peak −4 s; dx 20 km:
  −0.5 s / −6 s: converged; the remaining S offset is the peak picker (P coda, S pulse shape), the same for both.

### 20 Dec 2026 — the FD3 engine is removed; synthetics = OPT5 ghost

* Removed: runSeismoFD3 and its stepper / nodal moment couples / momentHistory (lib/paulSeismo.jl keeps the disk,
  PREM, StagYY, source and receiver geometry), the elasticWave2D include of stages/seismo_env.jl, the FD3
  comparison of stages/synthetics_opt5.jl, PAUL_FD3_CACHE_DIRS. Copy of the whole sub-project before removal,
  FD3 outputs included: /tmp/new_Paul_models_backup_20261220_beforeFDremoval (tracked files: git history).
* stages/synthetics.jl includes stages/synthetics_opt5.jl (PAUL_OPT5_AS_MAIN) and exposes its results under the
  old names (seismoResults, seismoModels, seismoDiskGrid = the OPT5 disk, prem, …) for phases / features /
  neutrinos; figures under the usual names (section_*, snapshots_*, models). Defaults: surface = ghost, k = 4.

### 20 Dec 2026 — StagYY discontinuities with true normals (lib/paulInterfaces.jl, interfaces_check.jl)

Nobu: the StagYY surface is sometimes vague (void cells); read StagYY so as to get true normals, stored only on
the discontinuities. Since the OPT5 runs, no boundary comes from void cells any more: the surface, CMB and ICB are
the PREM circles, and the StagYY anomaly is resampled onto [R_cmb, R] (getCartesianField, clamp_to_surface).
New: the surface and the CMB as the curves r = R + h(φ), h = StagYY's dynamic topography (`cs` file: row 1 CMB,
row 2 surface), periodic C¹ cubic Hermite; foot point, outward normal and signed distance by Newton projection;
`interfaceTable` keeps them only for the nodes within a band of the curve (dx 20 km, band 1.5 dx: 6009 surface
and 3279 CMB nodes of 414 736). Checks (G1m20_sb11 03140): h = 0 gives the circles to 3e-9 m; foot + d n = p and
n ⟂ curve to 2e-7 m. Topography −10.1 … +3.8 km at the surface (normals up to 12° off radial), −2.3 … +3.7 km at
the CMB (1.1°). Not yet used by buildUChiSystem (its feet are the circles); plugging it in = passing these foot
functions and φ = signed distance instead of |x| − R.

### 20 Dec 2026 — surface and CMB cut on the StagYY topography (PAUL_STAGYY_IFACE=1)

`buildUChiSystem(…; surfaceCurve, cmbCurve)` (lib/paulInterfaces.jl curves, metres): level sets, ghost feet and
normals from r = R + h(φ) (cs file: surface −10.1 … +3.8 km, CMB −2.3 … +3.7 km for G1m20_sb11_03140), the CMB
line integrals on the curve (midpoint rule in φ, |T| dφ weights, normal out of the mantle). The materials are
extended from nodes that are solid (fluid) both in the cut geometry and in the model (the model stays on the PREM
circles). PREM keeps the circles (same cache). stages/synthetics_opt5.jl: the StagYY models get the curves when
PAUL_STAGYY_IFACE=1 (separate cache key "stagyyIface"); figures under opt5_*. Smoke test dx 40, 300 s: stable.
* First comparison (G1m20_sb11_03140, north, dx 20, `iface_compare.jl`, figure
  outputs/synthetics/iface_vs_circle_sb11_north.png): |u_topo − u_circle| / |u_circle| = 2.8 % over the section,
  3.7–7.0 % per station (10–170°); other poles: east 2.2 %, south 2.2 %, west 3.2 % (figures iface_vs_circle_sb11_<pole>.png). The difference is a short-period ripple (~20 s) riding on the surface waves
  and the S coda, no time shift of the main phases. Open: physical scattering by the 10 km topography or a grid
  effect of the curved cut at dx 20 — to be decided with dx 10 on one pole.
* Nitsche-type welded cuts are NOT used here (2.5-D tests: no gain over the joint fit yet).

### dx 10 check of the StagYY-topography ripple (20 Dec 2026)
sb11 north, OPT5, dx 10 km (2.2 M unknowns, 17071 steps, ~2100–2500 s march each): topography vs circles
2.95 % over the section (dx 20: 2.8 %), 4.4–6.5 % per station; the difference (iface_vs_circle_sb11_north_dx10.png)
is the same short-period ripple on the surface waves and S coda as at dx 20. It does not shrink when dx is halved:
it is real scattering by the topography of the surface/CMB, not a grid effect. Caveat: both runs use the default
ghost band (3 cells, flexOPT.GhostFit), which the 2.5-D exact test shows is too narrow for OPT5 rows in 2-D.

Note (20 Dec 2026, Nobu): OPT3/OPT5 are benchmarked; no more comparisons with the old FD3 engine. The OPT5 log line
no longer prints the FD3 dx/dt. (The FD3 sections above are kept as history.)

## 20 Dec 2026 — Paul in 2.5-D with a time march (`paul25D_anomaly.jl`, `paul25D.jl`)
* Nobu: 2.5-D instead of the 2-D Cartesian disk, "juste le côté droit": the right half (x ≥ 0) of each StagYY
  section (polar table r × θ, 2 km × 0.1°, δvp/δvs/δρ clipped ±0.10 as the 2-D runs, + cs topography) turned about
  the source axis (north pole); one source, stations on the half-plane, θ = 0…180° every 2°, surface u_r and u_θ.
* Operators of dev/spherical25D_dec2026 (OPT5, surface/CMB/ICB cut with ghosts, band 5, outer core u–χ), isotropic
  PREM as the 2-D runs (Vpv, Vsv, LID above the Moho) × (1 + δ) (`build25D(...; anomaly)`); central differences,
  mass LU once, dt from the power iteration (1.10 s for m = 0, 0.70 s for m = 2 at dx 25).
* Source (Nobu: "Oui pour trois calculs"): the full 45° thrust of the 2-D runs at the pole, 50 km depth: Mzz = M0,
  Mxx = −M0 (x = θ̂ on φ = 0) → m = 0 (Mss = Mφφ = −M0/2, Mzz = M0) + m = 2 (D = −M0/2, cos 2φ); no m = 1 part.
  Summed on φ = 0. `momentRHS25D` (lib of spherical25D) handles m = 0, 1, 2. Checked against the 1-D DSM on
  PREM TI (dev/spherical25D_dec2026/mt_vs_1D.jl, source at 590 km): phases and polarities of u_r, u_θ right.
* dx 25: outputs/paul25D/paul25D_{ur,uθ}_dx25.0.png — P and early body waves identical for the 3 models; sb11 and
  sb21 separate in the S coda and surface waves (40–90°). dx 12.5 running. To do: phases/features on the half-plane
  stations; StagYY topography for the cut surface/CMB (PAUL25_STAGYY_IFACE, not yet: circles kept).

### 20 Dec 2026 — scope (N. Fuji, 17:06Z)
Phase picking and features on the half-plane stations of the 2.5-D runs: wanted, but for a separate paper with Paul
and Isa, not the geodynamica paper. Keep the 2.5-D synthetics (dx 25, dx 12.5) as material for it.
