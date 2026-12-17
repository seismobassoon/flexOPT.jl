# CMAME paper figures (Claude-authored, Dec 2026)

Regenerate everything (reads saved outputs only, ~1 min):

```sh
julia --project=. helpers/cmame/paper_figures/make.jl
```

Inputs: `helpers/cmame/outputs/bench1D_conv.csv` (+ `bench1D_conv_ppw.csv`, n = 10, 20, 40 for
5, 10, 20 points per wavelength), `bench1D_dispersion.csv`, `bench1D_orders.csv`,
`orders_floor_1D.csv`, `bench2D_conv.csv`, `cost/cost_table.csv`, and two copied files in
`data/` (`spherical_p8.log` from `dev/spherical1Delastic/outputs/p8.log`, `paper1D_table.csv`
from `dev/cutCells/outputs/paper1D/`). To recompute the inputs see `helpers/cmame/outputs/SUMMARY.md`.

Style: widths 8.5 cm (single column) and 17.5 cm (double column), 8 pt fonts, no titles,
panel letters; one colour/line style per scheme in all figures (Okabe–Ito): FD3 grey dashed,
FD5 black dashed, OPT3 green, OPT4 pink dotted, OPT5 blue, OPT5 mixed vermilion, OPT7 sky blue,
OPT7 mixed orange. PDF (vector) + PNG (600 dpi).
"Points per wavelength" G: 1-D, field wave k = 2 on [0, 2π), G = n/2; 2-D, field wave (2, 1),
G = n/√5. Material "λ/3": material wave three times shorter than the field wave.

## Figures (draft captions)

* `fig_conv1D` (double column) — Absolute errors of the 1-D periodic manufactured problems vs
  points per wavelength: truncation residual RMS[(A u − Γ f)/Σ|Γ|] and relative L2 solution
  error, Poisson (rows a–f) and SH frequency domain (g–l), homogeneous, material with the same
  wavelength as the field and material three times shorter; dotted guides of slopes 2, 4, 6, 8.
  OPT3 and OPT4 coincide for constant coefficients.
* `fig_errorratio1D` (double column) — Ratio of the solution errors of conventional FD and OPT
  operators of the same stencil width (hence the same cost, same nonzeros per row and the
  same measured apply time) vs points per wavelength: even where both are O(Δx²) the error
  constants differ by orders of magnitude (FD3/OPT3 in the homogeneous case: ×10 at 5 points
  per wavelength, ×10⁴ at 128).
* `fig_dispersion` (single column) — |phase-velocity error| of the 1-D SH operators vs points per
  wavelength (homogeneous). FD5 (box-car test function) has no propagating root between 2.75
  and 5.75 points per wavelength.
* `fig_conv2D` (double column) — 2-D residuals vs points per wavelength: Poisson, acoustic and
  isotropic elastic (time domain, 3 levels, CFL 0.18), FD3, OPT3, OPT5 and OPT5 mixed (tensor).
* `fig_cost` (double column) — Cost vs accuracy for the flat free-surface benchmark
  (`dev/cutCells` tilt0): mean relative L2 error of raw traces (deep and shallow lines) vs
  SPECFEM2D with 0.5 km elements, against time-marching wall time, total wall time and
  degrees of freedom; SPECFEM2D one core, flexOPT 8 threads (Apple M1 Max, CPU); LU implicit
  march (CFL 0.07–0.6) and lumped explicit march (2 corrections, CFL up to 0.9); dotted line:
  SPECFEM2D reference cost. Runs that grow without blowing up are dropped.
* `fig_freeEnd1D` (double column) — 1-D free end at η Δx beyond the last node, OPT3/OPT5,
  zigzag vs cut cell: (a) reflection lag, (b) relative L2 error vs η at 16 points per
  wavelength, (c) convergence at η = 0.37 (panel (a) of the original figure, the waveforms,
  is not re-exported: it needs a rerun of `dev/cutCells/paper1D.jl`).
* `fig_spherical1D` (double column; in this paper after all, owner 13 Dec 2026) — PREM, moment tensor at
  500 km, f ≤ 0.05 Hz: misfit vs radial spacing (a, b) and vs one-core CPU time (c, d), our
  operators vs tipsv/tish and DSM-TI; references tipsv re = 1e-5 (P-SV) and OPT5 h = 2.5 km
  (SH, tish does not converge).

## Tables

* `table_orders_1D.tex` — observed orders of the solution error (median of the last three
  grid pairs above round-off, `summarize.jl`), constant and variable (λ/3) coefficients, with
  the predictions of the moment theory.
* `table_abs_errors_1D.tex` / `.csv` — absolute relative L2 solution errors at G = 5, 10, 20
  (the CSV also has the residuals), homogeneous and λ/3. Needs `\usepackage{booktabs}`.

## Illustration and cost-split figures (13 Dec 2026, second batch)

Scripts (repository root):

```sh
# reads existing outputs only (seconds):
julia --project=. helpers/cmame/paper_figures/sphericalData.jl        # -> data/spherical/spherical_traces.jld2
julia --project=. helpers/cmame/paper_figures/costSplit.jl            # -> table_cost_split.{csv,tex}
julia --project=. helpers/cmame/paper_figures/make_illustrations.jl   # -> the three figures below
# the only rerun (~5 min, 8 threads): Gaussian hill OPT5 cut cell, lumped explicit k = 2, to keep the wavefield
FLEXOPT_CUT_SCHEME=OPT5 FLEXOPT_MARCH=lumped julia --project=. --threads=8 helpers/cmame/paper_figures/hillField.jl
```

Inputs not in git (`data/` is ignored): `data/hill/hill_field.jld2` (hillField.jl), `data/hill/specfem_hill*.jld2`
(copied from `dev/cutCells/outputs/references/`), `data/spherical/spherical_traces.jld2` (sphericalData.jl, from
the p8 caches in `data/dev/spherical1Delastic/` and `tmp/classicDSM_out/` of the main checkout),
`data/cost/*_solver.log` (SPECFEM2D solver logs of `data/specfem2d_benchmarks/cutcells_*`) and
`../outputs/cost/flex_*.jld2` (timing tuples of costFlexOPT.jl).

* `fig_elastic2D_illustration` (double column) — 2-D elastic free-surface benchmark with topography
  (Gaussian hill H = 3 km, σ = 5 km; homogeneous vₚ = 6000 m/s, vₛ = 3464 m/s, ρ = 2700 kg/m³; vertical
  Gaussian force at (−10, −20) km, Ricker 0.65 Hz). (a) Model, source (star), deep (black) and shallow (white)
  receivers; dashed box: area of (b). (b) Cartesian grid (Δx = 500 m) near the hill: interior nodes, nodes of
  cut cells on the material and void sides, void nodes extended from the material (cubic extension, OPT5)
  and pinned void nodes; the surface is the exact level set, not a staircase. (c–e) Vertical displacement at
  t = 4.5, 6.5, 8.5 s (OPT5 cut cell, lumped explicit march k = 2, CFL 0.07), one symmetric colour scale clipped
  at half the largest value: direct P and S, reflections and conversions at the free surface, scattering and
  surface waves on the hill. (f–i) Wiggles of raw displacement (u_x, u_z) on the deep (z = −10 km) and shallow
  (1 km below the local surface) lines, one scale per line for every code: SPECFEM2D with 0.5 km elements on
  the hill mesh (reference, thick black), OPT5 cut cell (blue) and OPT5 zigzag (staircase surface, dashed
  vermilion; LU march, dev/cutCells cache). The zigzag error is concentrated on the shallow line near the hill.
* `fig_spherical1D_illustration` (double column) — 1-D spherical Earth (PREM, elastic, isotropic part),
  moment tensor at 500 km depth, f ≤ 0.05 Hz (IPGP–ERI workshop runs, nothing recomputed).
  (a) PREM vₚ, vₛ, ρ; dotted: discontinuities (every one is a grid node). (b) Radial spacing of the flexOPT
  grids (each zone split into equal intervals, at least 12 per zone, hence the finer crust) and the mean
  spacing of tipsv at re = 10⁻³. (c) Zero frequency: tipsv + tish at 10° (source 590 km), Z and R, as
  distributed (the ω = 0 term skipped, `if (i.ne.0)`) and with it; with the complex-frequency method the ω = 0
  term is the response at ω = −iω_I, and dropping it leaves an exponentially growing trend after the final
  e^{ω_I t} (here ≈ 2 % (Z) and 4 % (R) of the trace maximum at 1500–2000 s). DSM-TI (dsmti-3.1.8) skips it too;
  all classic runs of the paper are made with ω = 0 added (patches in `tmp/classicDSM_out/patches/`).
  (d–f) Record sections Z, R, T, 10°–170°: tipsv + tish re = 10⁻³ (black) and flexOPT OPT5, h = 10 km (blue);
  raw amplitudes, one gain per component for both codes (traces clipped at ±0.9 station spacing).
* `fig_cost_split` (double column) — Wall time of the flat free-surface benchmark split into construction
  (grey: flexOPT recipe load + scheme + JIT compilation; SPECFEM2D mesher, databases and solver set-up;
  orange: flexOPT operator assembly, cut-cell rows, LU factorisation or lumped condensation) and time marching
  (blue); error vs SPECFEM2D 0.5 km (deep / shallow) at the end of each bar; flexOPT 8 threads, SPECFEM2D 1 core.
* `table_cost_split.tex` / `.csv` — the same split for every timed run (flat and hill): DOF, steps,
  construction (s), time per step (ms), marching (s), errors; the CSV also gives each part (recipe_s, rows_s,
  assembly_s, mesher_s, prepare_s) and a break-even column (below). The uncached symbolic recipe costs another
  6.2 s (OPT3) / 9.9 s (OPT5) once per scheme (not in the table: it is cached on disk). SPECFEM2D totals come
  from whole seconds (`specfem_el*.log`), so its construction is known to ±0.5 s.

### Cost: what the split says (draft for the text)

* flexOPT's cost is construction, not marching: OPT5 Δx = 500 m spends 226–267 s building the operator
  (≈ 60 s recipe + JIT, ≈ 190 s `numericalOperatorConstruction`, cut rows 4 s, LU 2.7 s) and 3–81 s marching;
  SPECFEM2D builds its mesh in 0.2–7 s. The set-up profile (SUMMARY §9) puts ~50 % of the assembly in
  symbolic-keyed dictionary look-ups of `_evaluate_recipe` and ~40 % in per-point index vectors: these are
  implementation costs (src/ changes, not done), not properties of the method.
* Construction depends on the model (and the grid), not on the source: for many sources on one model it is
  paid once. In FWI the operator must be rebuilt when the model changes, but the recipe (symbolic part) is
  reused, and every source of an iteration shares the operator.
* Break-even against the cheapest SPECFEM2D run that is at least as accurate (both constructions paid once,
  same model): N* = (C_flex − C_sem)/(M_sem − M_flex). On this benchmark SPECFEM2D with 2 km elements
  (0.22 % / 0.12 %, 3.8 s on one core) is already more accurate than every flexOPT run at Δx = 500 m, and
  its time per step (2.5 ms, 1 core) is below flexOPT's (8–17 ms lumped, 18–53 ms LU, 8 threads). Only the
  lumped runs at large CFL march faster in total (fewer steps): N* ≈ 35–126 forward runs for OPT3
  (CFL 0.3–0.9) and 132–292 for OPT5 (CFL 0.6–0.9) against SPECFEM2D 2 km — but at a larger error (OPT5 0.9–1.4 % vs 0.2 %), so this is not an
  equal-accuracy break-even. At equal accuracy there is no break-even yet: honest statement for the paper.

### Spherical 1-D: why tipsv/tish are cheaper (13 Dec 2026)

Both sides were timed on ONE core (`p8t` with `-t 1`, Fortran single-threaded), so it is not a threading
effect. Per (ω, l) the classic codes spend ≈ 0.1–0.2 ms (tish: 101 410 (ω, l) pairs, 2033 radial layers,
16 s), flexOPT ≈ 2.4 ms for P-SV + SH at h = 5 km (106 557 pairs, 2145 + 600 unknowns, 264 s) — about 50×
more per unknown. The number of l is the same (tish stops at l ≈ 900 at 0.05 Hz, ours lmax = ωR/2.5 + 250).
The differences are in the frequency loop (`dev/spherical1Delastic/lib/sources1D.jl`, not in src/):
1. a new sparse matrix is assembled for every (ω, l) (`T, H0, Hk, HΛ` combined with allocation: the p8t run
   allocated 5.4 TiB, 29 % GC time) and factorised by UMFPACK (general sparse LU, symbolic analysis and
   pivoting each time); tipsv/tish write into a preallocated band and use a band LDLᵀ without pivoting
   (`dcsymbdl`, `dclisb`), factorised once per l and reused for all m;
2. tipsv/tish cut the depth range for large l (`calcutd`, ratc: rows below the turning depth are dropped),
   and back-substitute only from the source row (`dcsbdlv` with `ns`);
3. the classic grid follows the local wavelength (re criterion), ours is uniform per zone.
A synthetic test (`bandSolverBench.jl`, random band, n = 2145, half band 9, one core) gives 9.8 ms per
(ω, l) for sparse assembly + UMFPACK and 0.89 ms for an in-place band LU: ≈ 11× from point 1 alone. With
1 + 2 the OPT5 loop should reach the classic cost at equal accuracy while keeping 2–7× fewer radial points
(estimate, not measured). With 8 threads the frequency loop is ~8× faster in wall time (frequencies are
independent), which is fair to mention but not a like-for-like comparison.

## Appendix A: Geller–Takeuchi coefficients reproduced by makeOPTsemiSymbolic (13 Dec 2026)

Where it was done: `scripts/compareTakeuchiGellerRecette.jl` (commit 6612406, 27 Jul 2026, "takeuchi - ok") and
the choice of `famousEquationType` in `notebooks/optMakerExample.ipynb` ("1DsismoFreqHomo" = GT95,
"1DsismoTimeHomo" = GT98). The script builds the local recipe with makeOPTsemiSymbolic (3 points in space and
time, hat test functions; supplementary order 0 for GT98 and TG2000 — the function default is 2, see
the exact-fraction note below), substitutes constant ρ, μ and compares every interior
coefficient with the published operator, ρ part and μ part separately, then combined: Geller & Takeuchi (1998)
Eq. (18) (1-D SH, time domain) and Takeuchi & Geller (2000) Eqs. (23)–(25) (2-D scalar). Rerun today in quick
mode (`FLEXOPT_RECETTE_QUICK=1`, a few minutes, log `appendixA_TakeuchiGeller_quick.log`): all PASS, max
|Δc| ≤ 2e-15; the full mode also uses ρ = 2.7, μ = 31 and Δ = 0.1.
Not done: P-SV. The Eq. (54) comparison (four-point mixed derivative of the off-diagonal blocks) is written
(`validate_2000_psv`) but not enabled, because the paper mixes supports (three points on the diagonal blocks,
four on the off-diagonal ones) while a flexOPT recipe has one spatial support per system. After Wednesday.

Draft sentence for the text: the published coefficients for heterogeneous media (GT95, GT98, TG2000) are not a
consequence of the error analysis — the material is put in by ad hoc averaging of the homogeneous operator —
so we compare with them only for constant ρ, μ (λ); for variable coefficients flexOPT derives the operator
from the same weak form (Taylor-expanded material inside the element), which the published schemes do not do.

### Exact fractions (16 Dec 2026)
`makeOPTsemiSymbolic` now has an opt-in `exactRational=true` mode on the dimensionless grid Δ = 1
(src/ change approved by the owner). `helpers/cmame/exactDelta1/gtExactTable.jl` rebuilds the GT95,
GT98 and TG2000 recipes in exact arithmetic: `table_GT_exact.tex` puts the coefficients as fractions next
to the published ones. All identical with supplementaryOrder = 0; GT98 is **not** reproduced with
supplementaryOrder = 2 (GT95 is, either way). Details: `helpers/cmame/exactDelta1/README.md`.
