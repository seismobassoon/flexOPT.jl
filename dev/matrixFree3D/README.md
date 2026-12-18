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

## Device march (mfDevice.jl, 18 Dec 2026 night)
`FLEXOPT_GPU = cpu | metal | cuda` (with `FLEXOPT_MATRIX_FREE=1`, lumped march, extrapolated
start), `FLEXOPT_GPU_FLOAT = 32 | 64` (Metal: 32 only). The whole march runs on the device:
stencil kernel (A_r, L_r: one thread per material node, 125 points × 3 × 3 per level), CSR kernel
(E, cut/aggregated rows, near27, source, receivers), 3×3 block kernel (predictors). Per step only
the source values go up and the 54 receiver values come back.
* tiny OPT5: KA CPU backend Float64 = threaded CPU march to 2e-15; Metal Float32: 3e-6.
* flat3D OPT5 500 m: Metal Float32 march 12.6 s (CPU 8 threads 29 s), traces 2.4e-5 from Float64.

**For CSCS (GH200, CUDA).** Add CUDA.jl to the environment there (`] add CUDA`; not in this
Project.toml, untested here), run with `FLEXOPT_GPU=cuda FLEXOPT_GPU_FLOAT=64`. Indices are Int32
(fine up to ~3.5e8 grid points). Still on the host: geometry, cut rows, stencils, predictors
set-up (construction); one GPU, no MPI. Next: near27 as a 27-point stencil (it is CSR now),
shared-memory tiling of the stencil kernel, domain decomposition for several GPUs.

**Cerjan (explained).** `CerjanBoundarySpec(...; kind=:velocity)` (run3D.jl) puts no weight in the
operator: src/numSolvers applies a velocity sponge in its own marchers (`prepared.sponge`),
which the march of run3D.jl (assembled or matrix-free) never calls; run3D.jl weights only the
cut rows. So the 3-D runs have no absorbing layer (published errors unaffected: windows end before
the first return). Fix in dev/: apply `applyVelocitySponge!` after each step and drop the cut-row
weights — to do.
* flat3D OPT5 375 m (tricubic receivers): Metal Float32 march 23.7 s (CPU 8 threads 42 s), traces
  1.6e-5 from Float64, errors vs SPECFEM3D unchanged (0.37 / 0.25 %), peak memory 18 GB.
