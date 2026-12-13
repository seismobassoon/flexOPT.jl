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
* `fig_spherical1D` (double column; for the geodynamics paper) — PREM, moment tensor at
  500 km, f ≤ 0.05 Hz: misfit vs radial spacing (a, b) and vs one-core CPU time (c, d), our
  operators vs tipsv/tish and DSM-TI; references tipsv re = 1e-5 (P-SV) and OPT5 h = 2.5 km
  (SH, tish does not converge).

## Tables

* `table_orders_1D.tex` — observed orders of the solution error (median of the last three
  grid pairs above round-off, `summarize.jl`), constant and variable (λ/3) coefficients, with
  the predictions of the moment theory.
* `table_abs_errors_1D.tex` / `.csv` — absolute relative L2 solution errors at G = 5, 10, 20
  (the CSV also has the residuals), homogeneous and λ/3. Needs `\usepackage{booktabs}`.
