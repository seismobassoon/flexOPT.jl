# `src/numSolvers/matrixFree` — device march (CPU threads, Metal, CUDA)

Written for both readers: an AI coding agent configuring a run, and a person running flexOPT by hand.
(Claude, 20 Dec 2026, at the owner's request.)

## Files

| file | content |
|---|---|
| `mfOperator.jl` | matrix-free 3-D operators (`mfBuild`, `MFAr`, `MFLr`, predictors, condensation) |
| `mfDevice.jl` | 3-D lumped march with the matrix-free operators on a KernelAbstractions device (`mfDeviceMarch`) |
| `deviceLumped.jl` | lumped march with the *assembled* condensed operators, any dimension (`deviceCondensedMarch`; used in 2-D) |
| `deviceFloat.jl` | choice of the floating-point type of the march (`deviceSupportsFloat64`, `deviceFloatType`) |
| `deviceDFT.jl` | running DFT of the whole field during the march (`deviceDFT`, `dftAccumulate!`, `dftResult`) |

## Switches (environment variables, read at run time)

| variable | values | meaning |
|---|---|---|
| `FLEXOPT_GPU` | *(empty)* \| `cpu` \| `metal` \| `cuda` | march on a KernelAbstractions device; empty = threaded CPU march |
| `FLEXOPT_GPU_FLOAT` | `auto` (default) \| `64` \| `32` | floating-point type of the device march |
| `FLEXOPT_DFT_FREQS` | e.g. `0.5,1,2` (Hz) | running DFT of the whole field in the device march (2-D and 3-D drivers) |
| `FLEXOPT_DFT_CHECK` | `1` | 2-D driver: store every step and compare with the DFT of the snapshots |

`auto` runs a tiny Float64 kernel on the device once (`deviceSupportsFloat64`, cached) and uses
Float64 if it works, Float32 otherwise, with an `@info` line saying so. `64` stops with an error on a
device that cannot run Float64; `32` always uses Float32. The type actually used is printed
(`device march (metal, Float32)`) and stored in the outputs (`device` key).

Only the march runs in that type. The recipe, the operators, the cut-cell rows and the condensation
are always built in Float64 on the CPU and converted when they are copied to the device.

## Float64 or Float32: the factors

1. **What the device supports.**
   * CPU backend and CUDA: Float64 is available — `auto` takes it.
   * Data-centre NVIDIA GPUs (A100, H100, GH200 as at CSCS): Float64 at half the Float32 rate; take Float64.
   * Consumer NVIDIA GPUs: Float64 at 1/32–1/64 of the Float32 rate; Float32 is much faster.
   * Apple GPUs (Metal): no Float64 in Metal.jl 1.9 / Julia 1.12 (the probe fails), so `auto` gives Float32.
     If a later Metal.jl accepts or emulates Float64, `auto` will take it with no code change; check
     the timing: emulated Float64 can be slower than the threaded CPU march.
2. **Accuracy needed.** Float32 keeps ~7 significant digits. In the 2-D benchmark (180–480 steps)
   the Metal traces differ from the Float64 march by < 3e-5 of the maximum, far below the
   discretisation errors of OPT3 (2–20 %) and OPT5 (0.2–1 %). Use Float64 when the comparison needs
   errors below ~1e-4: very long runs (many thousands of steps), small differences of two runs
   (finite-difference sensitivity tests, adjoint/gradient checks, perturbation of a reference), or
   convergence studies near round-off.
3. **Stability margin.** Round-off reduces the margin of the CFL limit. In Float32, OPT5 grew at
   CFL 0.9 at 375 and 500 m (2-D, hat in time) while it is stable in Float64: use **CFL ≤ 0.75 for
   OPT5 in Float32**. OPT3 was stable up to 0.9 in both. (Separately, the recipes are built on the
   dimensionless grid Δ = 1: building them at a small physical Δx loses the positivity of the mass to
   round-off even in Float64.)
4. **Memory and speed.** Float32 halves the device memory of the operators and fields. The march is
   bandwidth-bound (sparse/stencil products), so Float32 is up to ~2× faster where both are native.
5. **Reproducibility.** Float32 results depend slightly on the device and on the summation order;
   for reference results kept in a paper or a test, store the Float64 run.

**Default rule (what `auto` does, and what an agent should keep unless told otherwise):** Float64
when the device has it; otherwise Float32 with OPT5 at CFL ≤ 0.75 and errors read only above ~1e-4.

## Timings (Apple M1 Max, construction on 8 threads, Metal Float32 march)

| benchmark | CPU march (8 threads, Float64) | GPU march |
|---|---|---|
| 2-D flat free surface, OPT5 500 m, CFL 0.6 | 3.0 s | 0.8 s |
| 2-D flat free surface, OPT5 250 m, CFL 0.6 | 23 s | 7.0 s |
| 3-D flat free surface, OPT5 500 m (matrix-free) | — | 4–5 s |

The device initialisation (Metal: 15–25 s, once per Julia session) is not counted.

## Frequency domain: LU or time march + running DFT

`freqs` (keyword of `deviceCondensedMarch` and `mfDeviceMarch`) returns `spectrum` (NP NF × nf):
U(f) = Σₙ uⁿ e^{−i2πf nΔt} Δt (convention e^{−iωt}, u⁰ = 0), accumulated on the device in the march
type, phases computed in Float64. One run per source gives every chosen frequency; the window must
be long enough for the field to have decayed (or be absorbed), as for any DFT of a time series.

Which solver for a frequency-domain problem:

| problem | recommended | why |
|---|---|---|
| spherical planet (radial grid × spherical harmonics) | LU on the CPU | small banded systems per (l, ω); one factorisation serves all sources |
| 2-D grid | LU (nested dissection) | fill-in moderate; one factorisation per frequency, sources almost free |
| 3-D box | time march on the GPU + running DFT | LU fill-in ~N^{4/3} memory, ~N² flops; iterative Helmholtz solvers need a dedicated preconditioner |

Checks (20 Dec 2026): 2-D OPT3 500 m, running DFT vs the DFT of every stored step: 1e-16 (CPU,
Float64), 2e-7 (Metal, Float32); 3-D tiny flat3D on Metal, at a receiver vs the DFT of its trace: < 3e-8.

## Using the GPU reasonably

A GPU at full load is its normal use (data-centre GPUs run 24/7; a laptop GPU throttles itself when hot).
On a shared cluster what counts is the allocation and the energy: build on the CPU (as the code does),
use the GPU for the march only, do not hold a GPU node for runs the CPU does in seconds, and estimate
the cost of a campaign before launching it.
