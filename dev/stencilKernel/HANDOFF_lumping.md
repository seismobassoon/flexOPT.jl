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
