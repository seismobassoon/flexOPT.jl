# dev/stencilKernel — performance step 2: fast sparse products for time marching

Code under test: `src/numSolvers/stencilOperator.jl` (included in `flexOPT`).

| kernel (`FLEXOPT_SPMV`) | what | rows handled |
|---|---|---|
| `csc` (default) | `mul!` of SparseArrays, 1 thread | all |
| `csr` (2a) | `ThreadedCSR`: rows contiguous, multithreaded gather | all |
| `stencil` (2b) | `StencilOperator`: coefficients (offset, block, equation, point), no column indices; 27/125 points in 3-D, 9/25 in 2-D | stencil rows; other rows (cut cells, extensions, pins) via a CSR part |

Both fast kernels add each row in the same order and with the same operations as
SparseArrays (increasing column, `y += a*(x*α)`, no fma/@simd), so the products are
**bit-identical** to `csc`. A faster variant with `@simd`/`fma` (≈1e-15) and coefficients
computed on the fly from the models (step 2c) come later.

Checks, from the flexOPT root:

    julia --project=. -t auto dev/stencilKernel/checkSpMV.jl          # products: real cached operator + synthetic 2-D/3-D, timings 48³
    julia --project=. -t auto dev/stencilKernel/checkSpMV.jl --big    # timings 96³ (0.88 M points)
    FLEXOPT_CPU_RECIPE=1 bash dev/stencilKernel/checkRun3D.sh flat3D --tiny   # full run3D: traces csc / csr / stencil

Logs and results: `data/dev/stencilKernel/`.
