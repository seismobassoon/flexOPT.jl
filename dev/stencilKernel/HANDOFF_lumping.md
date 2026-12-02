# Handoff — performance step 3: explicit step by lumping (Dec. 2026)

Steps 1 and 2 of the time-marching performance work are done. This note is the starting
point of step 3 (new chat). Rules: any change in `src/` is announced first and needs the
user's OK; Claude-authored code otherwise goes in `dev/`, `helpers/`, `notebooks/`.

## State after steps 1–2

- **Step 1 (operator cache)**: `src/numSolvers/operatorCache.jl`, `cachedVolumeOperator`,
  files `data/operators/<label>_<hash>.jld2`; check `dev/cutCells/checkOperatorCache.sh`.
- **Step 2 (fast sparse products)**: `src/numSolvers/stencilOperator.jl`
  - `ThreadedCSR` (2a): threaded row gather, **default** (`FLEXOPT_SPMV=csr`).
  - `StencilOperator` (2b): per-point 27/125-point coefficients, CSR fallback for cut,
    extension and pinned rows (`FLEXOPT_SPMV=stencil`). Not faster than csr while the
    coefficients are stored: its real use is 2c (coefficients from the models on the fly).
  - `csc` = SparseArrays `mul!` (1 thread), still available.
  - Bit-identical to csc (same summation order, no fma/@simd): checked product by product
    (`dev/stencilKernel/checkSpMV.jl`, real + synthetic 2-D/3-D operators) and on full
    `run3D` runs flat3D --tiny and oblique10 --small (`dev/stencilKernel/checkRun3D.sh`).
- **OpenBLAS vs Julia threads**: BLAS threads (dot, norm in BiCGStab) spin and steal the
  cores of `@threads`. `dev/cutCells/run3D.jl` sets `BLAS.set_num_threads(1)` when Julia is
  threaded (`FLEXOPT_BLAS_THREADS` overrides). This changes the rounding of dot/norm, so
  results are not bit-identical to runs made with threaded BLAS.

## Pending decisions on src/ (asked, not yet answered)

1. Move the BLAS=1 setting from `run3D.jl` into `src/` (it concerns all threaded flexOPT runs).
2. Exclude `src/numSolvers/stencilOperator.jl` from `operatorSourceHash` (otherwise every
   edit of it invalidates the operator cache: ~400 s rebuild for oblique10 --small).

## Starting point for step 3

`run3D.jl` oblique10 --small (0.12 M unknowns, 416 steps), csr + BLAS 1, M1 Max, 8 threads
(log `data/dev/stencilKernel/oblique10_csr_blas1.log`):

    march 18.7 s = BiCGStab 16.4 s [Ar products 11.5 s (7712, 1.49 ms each), predictor 1.8 s, vectors 3.1 s]
                 + right-hand side 1.6 s [Lr products 1.4 s] + rest 0.7 s

(csc + threaded BLAS, Nov. 30: march 80 s.) BiCGStab needs 7–10 iterations per step to
1e-10, i.e. ~18 products Ar·x per step: that is what lumping removes.

## What exists already

- `prepareLumpedFuturePredictor` / `applyLumpedFuturePredictor!` (`src/numSolvers/linearSolution.jl`):
  per-point blocks = sum of the future-time coefficients of a row. In `run3D` the blocks
  are diagonal (worst block condition 1.00).
- `propagateLinearSystem(...; scheme=:predictor_corrector, predictor_mode=:lumped_future,
  corrector_iterations=k)`: Richardson defect correction; `k=0` = pure lumped (explicit) step.
- `run3D.jl`: its own `predictorBlocks` (constraint points: diagonal coefficient only, since
  the lumped block of an extrapolation row is 1 − Σw = 0) and `bicgstabLumped!`.

## Plan to discuss

- Variants per step: pure lumped (0 products Ar), 1 correction (2 products), k corrections,
  full BiCGStab (reference). Cf. Takeuchi & Geller (2000): predictor with lumped mass + one
  corrector keeps the accuracy of the optimal operators — to be checked in the paper.
- Accuracy and stability (CFL may change), interaction with cut-cell rows and void
  constraints (extension rows have zero lumped blocks).
- Validation against SPECFEM in 1-D, 2-D, then 3-D, as for the cut cells; raw traces,
  no normalisation, wiggle plots. Possible material for the OPT paper (Fuji & Duretz).

## Results, Dec. 1 2026 (oblique10 --small, 416 steps, csr, 8 threads; `runLumping.sh`)

Lumped blocks P, k Richardson corrections x += P (b - A x), k products Ar per step. Error = raw traces
(all receivers, 3 components) vs BiCGStab 1e-10 (march 18.7 s).

| start x0            | k | max|Δu|/max|u| | ‖Δu‖/‖u‖ | march | note |
|---------------------|---|---------|---------|-------|------|
| P b                 | 1 | 1.7e-1  | 3.9e-1  | 3.7 s | stable but wrong: error on u, not on its 2nd time difference |
| 2u^n − u^(n−1)      | 1 | 2.5e-2  | 2.4e-2  | 3.2 s | **unstable**: residual 1e-5 → 13 and max|u| ×100 after step ~360 |
| 2u^n − u^(n−1)      | 2 | 1.0e-3  | 8.4e-4  | 3.9 s | stable over 2 s, residual decreasing to 5e-6 |
| 2u^n − u^(n−1)      | 3 | 4.8e-5  | 7.3e-5  | 4.7 s | stable |

The extrapolated start (Takeuchi & Geller 2000 idea) is what makes lumping work: each correction gains
×10–20. With k = 2 the Ar products are no longer the main cost: right-hand side (Lr, 18.5 M nnz,
~3 ms/product) 1.2–1.4 s + rest 0.7 s. Each run still spends ~330 s on geometry + cut-cell rows (not cached).

Open: long-time stability of k = 2 (k = 1 blew up only after ~1.7 s); compare the k = 2 error (8e-4)
with the OPT3 discretisation error vs SPECFEM; flat3D to separate the cut-cell rows.

### Long run, Dec. 1 (oblique10 --small, 10 s = 2079 steps, `FLEXOPT_3D_DURATION=10`)

k = 2 and k = 3 (extrapolated start) are both stable over 2079 steps: residual flat (k=2 ~3e-6,
k=3 ~8e-7), max|u| identical to 2–3 digits between k=2 and k=3 at every printed step (no k-dependent
growth; the late ~1e-5 level is the reverberation of the small box with only 6 Cerjan cells, not a
lumping instability). Timings: k=3 march 20.3 s (Ar 8.8 s at 1.41 ms, Lr 6.9 s at 3.3 ms); the k=2 run
was slowed by machine load (Ar 3.65 ms/product, geometry 89 s instead of 70 s), so its 35.8 s is not
meaningful; expected ≈ 15 s. Lr (two past levels, 18.5 M nnz) is now the largest single cost.

### Dec. 1 evening: src + projects

* `src/numSolvers/linearSolution.jl` (approved): `propagateLinearSystem(...; predictor_start=:extrapolated,
  residual_stride=n)`; defaults unchanged.
* `dev/stencilKernel/lumpedMarch.jl`: `condensedLumpedPropagate` (condensed cut-cell systems, any dimension:
  the src path cannot lump extension rows, block 1 − Σw = 0). Validation scripts: `lumping1D.jl` (exact),
  `validateLumping2D.sh` (LU, SPECFEM2D), `validateLumping3D.sh` (BiCGStab, SPECFEM3D).
* `dev/greenland_nov2026`, `dev/japanTrench_nov2026`: march now starts from 2uⁿ − uⁿ⁻¹ with 3 corrections
  (was P⁻¹b + 8); `FLEXOPT_PREDICTOR_START=predictor FLEXOPT_CORRECTIONS=8` restores the old march (cache key
  `marching.predictorStart`). Time vs frequency benchmark: `run.jl fcomp tiny` (figures tagged with the march).

### Validation results (runs of Dec. 1 evening, read Dec. 2)

* **2-D** (`validateLumping2D.sh`, k = 2, all cases stable): raw rel. L2 vs SPECFEM2D equal to LU within
  ±0.015, e.g. tilt0 deep OPT3 0.212 (LU 0.226), OPT5 0.078 (LU 0.080); hill shallow OPT5 0.048.
  The lumped error is not added noise: it shifts the scheme slightly (OPT3 even a bit closer to SPECFEM).
* **3-D standard** (k = 2, 1248 steps): vs BiCGStab 1e-10 ‖Δu‖/‖u‖ ≈ 1e-2 (flat3D 1.0e-2, oblique10 9.4e-3,
  oblique20 9.5e-3), march 23–71 s vs 460–480 s (the BiCGStab references are the Nov. 27 csc runs).
  1e-2 is small next to OPT3's 0.3–0.6 vs SPECFEM3D, but larger than the 8e-4 of the 2-s test: try k = 3.
  `compare3D.jl` crashed on the 3-tuple variants (Vector{Tuple{String,String}}): fixed, rerun it.
