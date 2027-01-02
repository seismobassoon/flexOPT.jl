# dev/ — script versions of the notebook sub-projects

Notebooks stay the place to *look* at each step; `dev/<sub_project>/` is the
place to *iterate*: plain `.jl` scripts, run from a terminal or a REPL, with
every expensive stage cached explicitly by `myProduceOrLoad`
(src/batchFiles/batchDrWatson.jl). Claude-authored; `src/` and the
notebooks are not touched.

| sub-project | from notebook | steps |
|---|---|---|
| `kirishima_oct2026/` | `notebooks/Elastic2DtopoBenchmark_oct2026.ipynb` | `step1`, `step2`, `step3` flat free surface (cases `homog`, `heter`; vs SPECFEM2D) |
| `spherical1Delastic/` | `notebooks/SphericalTI_SH_oct2026.ipynb`, `notebooks/SphericalTI_PSV_oct2026.ipynb` | SH: `step1`, `step2`, `step3a`, `step3a1`, `step3a2`, `step3b`; P-SV: `p1`, `p2`, `p5`; sources + classic DSM benchmark: `p6` |
| `spherical1DelasticKernel/` | (none; logic of Zhao & Chevrot 2011 and old DSM-Kernel SGTsh/SGTpsv, on `spherical1Delastic/lib`) | `k1` checks, `k2` PREM SGT disks, `k3` Born vs brute force |
| `raytheory/` | (none; new) | `check` (all tests, no plots), `s1` Cartesian 2-D/3-D, `s2` 1-D spherical (cases PREM ak135 iasp DWThot TAYAKr vprem), `s3` anisotropy; core in `raytheory/lib/` uses only the stdlib |
| `greenland_nov2026/` | (none; new) | 3-D OPT3 elastic, Greenland box (PREM + ETOPO 2022 ice/ocean), 16 GLISN stations, single force near Nuuk: `step1` model, `step2` recipe + operators + propagation, `step3` traces; grid cases `quick` `standard` `full` |
| `freeSurfacePlaneWave/` | (none; new) | normal-incidence plane P wave on a flat free surface, homogeneous medium, exact closed-form image-source analytical reference (no SPECFEM, no periodic BC needed -- source/model are x-uniform by construction): `normal` (FD3, OPT3, OPT5, `:direct` marching) |
| `new_Paul_models/` | (none; new) | `figures`: every field of every snapshot of Paul's StagYY 2-D annulus models (`ForNobu/<model>/Output`), read with `src/batchFiles/batchStagYY.jl`; one PNG per field (disk, lateral anomaly, radial profile) + one overview sheet per snapshot; cases = model folders (`G1m20_sb11`, `G1m20_sb21`, ...); `synthetics`: FD3 whole-Earth P-SV, PREM and PREM×(1+δ) of sb11/03140, sb21/03240, 200-km sources at N, E, S, W, stations every 2°; `phases`: PREM τ–p windows, δt, dlnA, ray maps |
| `japanTrench_nov2026/` | (none; new) | Japan Trench box (Yamaya et al. 2024 region, towards a Vs/Qs inversion): centre 37°N 142°E, ±200 km E/N, 80 km below sea level, NIED + PREM (ρ, Qμ) + earth_relief via `getParamsAndTopo`: `step1` model + figures; `step2` OPT3 3-D plane wave (45°, Ricker 20 s, sheet source f = -∇m), Cerjan sides+bottom, free surface on the rock top, ocean as a load; `step3` 3-D fences + wiggle record sections; `step4` movie; grid cases `coarse` (8 km) `quick` (5 km) `standard` (2.5 km) `full` (1 km) |
| `japanTrench_dec2026/` | (none; new) | Water as a real fluid: `column` ocean column (Bloch-periodic 3-D OPT3 column, plane P wave) vs exact layered solution — load 0.6 %, μ = 0 in one operator 54–74 %, explicit sea-floor rows 2.9 %; reusable rows in `helpers/flatSurfaceRows.jl`; src API proposal in its README |
| `moonRSGT/` | (none; new) | receiver-side SGT catalogue of 1000 confidential 1-D Moon models (`.nd`, read from scratch, never in git): `prepare`, `check` (vs exact source-side synthetics), `build` (Slurm array), `info`; student reader `lib/moonSynthetics.jl` (any station / source depth / mechanism, 0-0.05 Hz) |
| `cutCells/` | (none; new, uses `src/cutCells/`) | `geometry`: stage-1 checks of the cut-cell geometry (simplex rules, cut moments vs closed forms 1-D/2-D/3-D, circle/sphere convergence, tilted plane, points+normals level set, sliver aggregation) + figures; `freeEnd1D` (cases `eta0` `eta025` `eta05` `eta075`): OPT3 cut-cell rows on a 1-D bar with the free end between nodes vs the exact solution; `tiltedPlane` (cases `tilt0` reference, `tilt10` `tilt20` `tilt30`, optional `tilt45`): the validated flat point-force benchmark rotated on the same grid, cut-cell free surface vs the rotated flat solution (+ tilt0 vs cached SPECFEM2D) |
| `rawil_dec2026/` | (none; new) | ValaisRawilWaves Rawil benchmark (Mw 5.8 double couple, Valais, 34 stations, LV95 box 130 × 95 km, 40 s) vs SeismicWavePC A (rectilinear) / B (curvilinear): `bridge/` scripts run in the VRW environment (netCDF ↔ raw); `step1` model/source/stations check, `step2` OPT3 3-D (Cerjan outside the box, staircase free surface, moment-tensor body force), `step3` traces for `compare.jl` + wiggles vs A/B; grid cases `tiny` (2 km) `coarse` (1 km); elastic (Q not used yet) |
| `VsQsCMBglobal/` | (none; new) | global Vs/Qs above the CMB from the Taiwan S/ScS/SHdiff/Pdiff dataset (on stella): `inspect_event.sh` (read-only event listing), `cc_event.jl` (data vs AxiSEM cross-correlation, stdlib only); kernels next, on `spherical1DelasticKernel/lib` |
| `forWenche/` | w0 plan, w1 SGTs, w2 A, w3 test; `invert_and_filter.jl` | Vp/Vs tomography for Wenche: SGTs from the filter, voxel-integrated A on the fly, LSQR inversion and tomographic filtering; memos in zh-TW and French |
| `labRock_dec2026/` | (none; new) | Lai et al. (2021) Aji granite sample (Ø 20 × 40 mm, two flats, silicone jacket, MHz transducers): `sizing` (grids/memory for the data band), `geometry` (rock + jacket level sets with src/cutCells, volumes vs closed forms, cells cut by both interfaces; cases `d050` `d025` `d0125`); plan for OPT3/OPT5 cut cells, stage-3 interfaces, lumped time domain, frequency domain, Q — see its README |
| `asama_dec2026/` | (none; new, teaching example) | Asama volcano, step by step: `model` (local box, iasp91 → + CRUST1.0 → + NIED), `stations` (DEM normals of all Hi-net stations, R_ZNE), `cutcells` (OPT3 / OPT5 / zigzag cut-cell geometry + figures), `wave` (OPT3 cut cells, P and SV plane waves from below), `specfem` (SPECFEM3D on the same problem), `compare` (raw wiggles, misfit table), `freq` (visco-elastic frequency domain in a buried cube with two anomalies, first FWI gradient + line search); cases `tiny` (1 km) `fine` (500 m) — see its README |
| `giacOPT/` | (none; new, own environment `dev/giacOPT/Project.toml`) | OPT recipe engine with Giac.jl instead of Symbolics.jl (flux-form PDE, exact Taylor inverse, exact moments, A/Γ in nodal material symbols): `run.jl` (Giac recipes, exact check vs src), `reference.jl` (src exactRational reference, root env) — see its README |
| `geodynamica_dec2026/` | (none; new) | figure gallery of the Geodynamica flexOPT.jl paper: `check` (the 5 gallery entries of famousEquations: ERT 3-D / 2.5-D, radar TM time / frequency, static elasticity), `ert` (2.5-D dipole–dipole pseudosection), `radar` (GPR zero-offset radargram, frequency domain), `insar` (Mogi: OPT3 full space vs exact, half space free-surface issue), `insardem` (Asama DEM interferogram, multilook + coherence), `gallery` (copies the figures of other sub-projects) — see its README |
| `crossTermOPT3/` | (none; new) | fourth-order cross terms (u_x–u_z) for the elastic OPT3 operator, 2-D P-SV and 3-D, isotropic: `test` (orders, Vp/Vs up to 6, stability), `march` (2-D traces at Vp/Vs = 4.33), `growth` (long marches), `surface` (exact Rayleigh, elastic and viscoelastic), `hill3D` (SPECFEM3D), `interfaceCells` and `contacts` (solid-solid, solid-water) — see its README |
| `notebooksBoundaries/` | the older 2-D elastic notebooks, `propagateInside_run`, `SimuKirishima`, `SimuAso` | their boundary conditions replaced by the σ·n = 0 ghosts (`helpers/ghostFreeSurface.jl`): `check2D` (tilted / off-node surface, long march) — see its README |

`spherical1Delastic/lib/` is the single source of the 1-D spherical elastic code (SH, P-SV, fluid in Q = P/ω, recipes, conventional DSM, global systems, synthetics); `helpers/sphericalTI_*.jl` only forward to it.

## Running

From the repository root:

```sh
julia --project=. dev/kirishima_oct2026/run.jl step2 heter
julia --project=. dev/kirishima_oct2026/run.jl step2 --redo=opt          # recompute the OPT family only
julia --project=. dev/spherical1Delastic/run.jl step3b --redo=spectra
julia --project=. dev/spherical1Delastic/run.jl p5                        # P-SV + SH, 3 components
julia --project=. dev/spherical1Delastic/run.jl p6                        # moment tensors, Γ, attenuation, vs classic DSM (tmp/classicDSM_out)
julia --project=. dev/raytheory/run.jl check                            # ray theory: 96 checks
julia --project=. dev/spherical1Delastic/run.jl all 2>&1 | tee dev/spherical1Delastic/outputs/all.log
```

Fastest for back-and-forth: one REPL **per sub-project** (packages, `src/`
modules and loaded results stay in memory between runs):

```julia
julia> include("dev/kirishima_oct2026/run.jl")        # first run (default step)
julia> kirishima("step2", "heter", "--redo=fd")        # afterwards
julia> spherical("step3a2")                            # (in the spherical REPL)
```

The stage files are re-read on every call, so edits there need nothing.
After editing `helpers/`, add `--reload`; after editing `src/`, restart
Julia (re-including the src/ modules in a live session makes their exported
names ambiguous). All variables of the last run stay available in the REPL
(`uzOPT`, `stationErrorMetrics`, `eigL10p`, `seisTraces`, ...).

Options: `<step>|all`, optional cases, `--redo=<stage>[,<stage>]|all`,
`--full` (Kirishima: `quickRun = false`), `--reload`.

### flexOPT as a precompiled package (Dec 2026)

The repository is also a Julia package (`name = "flexOPT"` in Project.toml), so
`using flexOPT` loads a precompiled flexOPT (with its own `flexOPT.commonBatchs`)
instead of `include("src/flexOPT.jl")`. Load `src/batchFiles/batchGPU.jl` first if
you want a GPU backend: flexOPT reads `Main.backend` when it is loaded.

* `dev/cutCells/env.jl` (cut cells, cost runs, 3-D) uses it with `FLEXOPT_PKG=1`:

      FLEXOPT_PKG=1 FLEXOPT_MARCH=lumped CMAME_CFL=0.9 julia --project=. -t 8 helpers/cmame/costFlexOPT.jl tilt0

  OPT3 tilt0 at 500 m (lumped, CFL 0.9): 104 s -> 33 s in total (loading 27 -> 12 s,
  `CutCellScheme` 23.6 -> 2.7 s, operator setup 14 -> 6 s); traces equal to 1e-15.
* The precompilation workload (end of src/flexOPT.jl: recipe, volume operator,
  cut-cell rows of the 2-D elastic OPT3 scheme on a 12 x 12 grid, with the disk cache
  off) makes the precompilation itself take ~2.5 min, redone after every edit of
  `src/`. While iterating on `src/`, keep the include mode (`FLEXOPT_PKG=0`, the
  default), or switch the workload off with a `LocalPreferences.toml` next to
  Project.toml containing `[flexOPT]` and `precompile_workload = false`.
* Every other script still `include`s src/ exactly as before (results unchanged, bit
  for bit).

## Caching rules

* Every cached stage is written as
  ```julia
  params = Dict{String,Any}("stage" => ..., "codeVersion" => CODE_VERSION[...], <every parameter>...)
  devRedo!("<stage>", params, CACHE_DIR, prefix)      # only acts with --redo=<stage>
  result = myProduceOrLoad(params, CACHE_DIR, prefix) do cfg ... end
  ```
  so the call site shows what is cached, where and under which parameters.
* Files: `data/dev/<sub_project>/<prefix>_<hash>.jld2` (DrWatson `datadir()`,
  git-ignored). Changing any parameter gives a new hash, i.e. a new file
  (old ones are kept; delete them by hand when you want).
* Changing *code* is not seen by the hash: bump that stage's string in
  `<sub_project>/codeVersions.jl`, or use `--redo=<stage>` once.
* Already-established caches are reused as they are: OPT recipes in
  `data/semiSymbolic` (myProduceOrLoad inside the stages / `shRecipe`), the
  Kirishima velocity models in `notebooks/tmp` (lazyProduceOrLoad, same
  names as the notebook), SPECFEM2D cases in `data/specfem2d_benchmarks`.

## Outputs

Figures (PNG) and small result files go to `dev/<sub_project>/outputs/<step>[_<case>]/`
(git-ignored by `dev/.gitignore`; remove that line to version them).
