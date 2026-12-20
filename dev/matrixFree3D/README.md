# dev/matrixFree3D — matrix-free 3-D operators (Claude, 18 Dec 2026; owner's OK)

**20 Dec 2026: `mfOperator.jl` and `mfDevice.jl` moved to `src/numSolvers/matrixFree/`** (owner: "GPU doit être dans src/"), included by `src/flexOPT.jl` and exported (`mfBuild`, `mfDeviceMarch`, ...). The ENV switches `FLEXOPT_MF_CERJAN_VOLUME` and `FLEXOPT_NEAR27_STENCIL` are read at run time. `dev/cutCells/run3D.jl` uses them from flexOPT.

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

## 18 Dec 2026 (morning; owner: OK for the three items and for src/)
**Cerjan → velocity sponge** (`FLEXOPT_SPONGE=velocity`, default; `rows` = the runs before).
After every step, u^{n+1} ← u^n + G (u^{n+1} − u^n) on the condensed padding nodes,
G = exp(−d·dist²) from `flexOPT.velocitySponge` (the sponge src's marchers apply); no weight in any
row any more. CPU march and GPU kernel (`_k_sponge!`); tiny OPT5: GPU-KA = CPU to 1e-15. The
matrix-free runs before this are skipped by cost3DAnalysis.

**Cut-cell geometry (src/cutCells, owner's OK).** `CutCellGeometry` computes the moments once per
distinct corner pattern (a plane or a layer cuts every cell of a level the same way) and
`addSimplexMonomialMoments!` evaluates the Grundmann–Möller sums as one matrix product (5–13×
per cell for degrees 6–10); the rule cache is now guarded by a lock (it was filled from threads).
Moments equal to round-off (1e-12 at degree 8: the GM rule itself is only that accurate). flat3D
OPT5 375 m: geometry 415 s → 1 s. Side effect: on the 500 m grid the plane passes through the
nodes, and the cells above it, of zero volume, were computed with a fraction ~1e-11 > tolerance
(cut, "void merged") and are now ~1e-13 (void, "pinned"): traces change by 2e-9 (tiny), errors
vs SPECFEM3D identical (OPT3 3.76/3.12 %, OPT5 0.49/0.25 % at 500 m).

**near27 as a 27-point stencil** (`FLEXOPT_NEAR27_STENCIL=1`, default): `near27Stencil` folds the
A_r stencil of each level onto the 27 neighbours and keeps in CSR only the rows that differ from
it (checked entry by entry: surface, box edges, aggregated columns). y is expanded with E and the
stencil kernel is reused (27 offsets, one time level). tiny: = CSR to 8e-16. 76 % (500 m) and
80 % (375 m) of the nodes go to the stencil. Metal Float32 march: OPT5 500 m 12.6 → 9.7 s,
375 m 23.7 → 13.7 s; peak memory 16 → 12.9 GB (500 m).

**Profiling**: `FLEXOPT_GPU_PROFILE=1` prints the time of every operation of the device march.

### Several GPUs (design for CSCS; not implemented)
* Unknowns: condensed material nodes; every operator of the march reads the expanded field
  u = E u_r on the full grid (A_r, L_r: radius 2 for OPT5, 1 for OPT3; near27: radius 1; E itself:
  the aggregation reads up to `CUT_REACH` nodes below the surface). So a decomposition of the
  **grid** into boxes (slabs in y first, then pencils) with a halo of 2 planes (OPT5) is enough:
  each GPU owns the material nodes of its box, expands u on box + halo, applies the stencils to its
  owned nodes, and exchanges the halo of u before each stencil product.
* Per step (2 corrections, near27 with 2 sweeps): exchanges before L_r (known fields, 2 levels),
  2 × A_r and 4 × near27 → 7 halo exchanges of 3 fields. Slab of N_x × N_z, halo 2: 6 N_x N_z
  values per face per exchange; e.g. 1000 × 1000 × 500 grid on 8 GPUs (slabs of 125 in y):
  2 faces × 6 × 1000 × 500 × 4 B (Float32) = 24 MB per exchange, 170 MB per step, against
  ~0.5 G nodes × 125 × 9 coefficient reads per stencil per GPU: communication ≪ compute on
  GH200 (NVLink/Slingshot); overlap by computing the inner nodes first.
* Everything irregular (cut rows, aggregation, sources, receivers, sponge, near27 CSR rows) is a
  list of rows: each GPU keeps the rows of its owned nodes; their columns stay inside the halo
  (radius ≤ 2 + aggregation reach), which is checked at set-up.
* Construction is already per node (stencils per level, cut rows per configuration): each rank
  builds its own rows; the recipe is computed once and broadcast.
* Implementation path: MPI.jl + CUDA-aware MPI (`MPI.Isend` on CuArrays), the same
  KernelAbstractions kernels with an owned-node list per rank; test first on the CPU backend with
  2–4 MPI ranks on the Mac (traces identical to one rank), then on CSCS.

### Where the GPU march time went (item 3b)
`FLEXOPT_GPU_PROFILE=1` on flat3D OPT3 375 m: the kernels of one step (L_r 1.0 ms, 2 × [E 0.13 +
A_r stencil 0.45 + cut rows 0.29 + blocks 0.07 ms]) add up to ~3 ms, but a step took 31 ms. The
rest was the Metal compilation of every kernel at its first call (3.4 s per run, counted in the
march) and a host round trip per step (source values up, receiver values down). Now: one warm-up
on zero fields before the timing (compilation, like the loading of the code, not counted), the
source values of all steps uploaded once, the receiver values kept on the device and read back
at the end. Traces unchanged. Shared-memory tiling of the stencil kernel is therefore not the
priority on this GPU (the stencil is 0.45 ms for 0.6 M unknowns); to revisit on GH200 with large
grids, where the kernels, not the launches, will dominate.
