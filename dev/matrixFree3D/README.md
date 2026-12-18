# dev/matrixFree3D — matrix-free 3-D operators (Claude, 18 Dec 2026; owner's OK)

**Plan.** OPT5 in 3-D at Δx = 375 m needed ~80 GB because the volume operator (A, L, R and
their copies in the prepared system: 52 bytes per non-zero, ~25 GB at 500 m) was assembled.
`mfOperator.jl` never assembles it:
* uncut rows = rows of the cut-cell scheme with full cells (identical to the volume rows), one per
  distinct z level (5 for flat3D), stored as dense stencils (125 points × 3 × 3 × time levels);
* cut rows and aggregation (row(target) += row(sliver)) stay sparse; the void constraints are
  condensed with E as before; predictors (centre, near27) are built from the condensed rows.

**Use.** `FLEXOPT_MATRIX_FREE=1` in dev/cutCells/run3D.jl (lumped march);
`FLEXOPT_MF_CHECK=1` = usual assembled path + comparison of every matrix-free product.

**Status (18 Dec 2026).**
* OPT5 tiny: A_r, L_r, source, centre and near27 predictors equal to the assembled ones to 1e-13;
  traces identical (3e-14 relative).
* flat3D OPT5 500 m, CFL 0.3, near27: traces identical to the assembled run (3e-13);
  peak memory footprint 75 → 14.6 GB, march 29 s (25 s assembled; shared machine).
* flat3D OPT5 375 m (impossible before): peak 17.2 GB, march 42 s, total 16 min of which geometry
  ~470 s (now the bottleneck), cut rows 83 s (50 configurations). Errors vs SPECFEM3D 0.5 km:
  0.37 / 0.25 % with tricubic receivers (`FLEXOPT_REC_INTERP=cubic`); 1.09 / 0.78 % with the
  trilinear receivers, which are off the nodes at 375 m (on the nodes at 500 m).

**Finding to check (src/, not changed).** The assembled 3-D volume operator carries no Cerjan
weight on its past-level columns (measured with FLEXOPT_MF_CHECK: assembled/unweighted = 1 in the
padding); only the cut rows are weighted (run3D.jl). The matrix-free operator reproduces this;
`FLEXOPT_MF_CERJAN_VOLUME=1` weights the volume too. The comparison windows end before the
first return from the model box faces, so the published errors are not affected.

**Open.** Geometry (CutCellGeometry) time; the predictor products (near27, sparse) now cost as
much as the A_r products; a GPU version of the stencil loop.
