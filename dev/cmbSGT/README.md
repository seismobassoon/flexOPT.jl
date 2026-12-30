# dev/cmbSGT — high-frequency 1-D strain Green's tensors for the CMB region

"Go" of N. Fuji on 30 Dec 2026 for step 1, all runs on stella. `src/` is not modified.

## Goal

RSGT and TSGT up to high frequency (1–2 Hz in the end) for on-the-fly partial derivatives, then
g = Σ Jᵢᵀdᵢ and H = Σ JᵢᵀJᵢ accumulated waveform by waveform, for a 3-D model of the base of the mantle.

## Decisions

* OPT5, attenuation Q, radial TI (PREM first), 1-D frequency domain, LU (banded).
* Unknowns: Vp, Vs, Qp, Qs; ρ fixed. TSGT source depths every 20 km. These are defaults proposed to N. Fuji and
  covered by his go; to be revised if he prefers otherwise. 3-D block size: after the first kernels / coverage map.
* H: solve (H + λI) δm = g every K events (option 2). Blocks that are not sampled stay at the
  reference model and are shown as such, with the resolution.
* The sum over l is cut by an explicit source–receiver rule, never by a silent cap (`computeSGTDisk` has `lcap = 2000`).

## Plan

1. **(this folder, in progress)** Threaded banded solver, l cut, comparison with `computeSGTDisk`, convergence in h and l, cost up to 0.2 Hz.
2. Radial functions stored per (ω, l) instead of strain on (r, θ) (the solver of step 1 already returns them).
3. Strain and kernels on the GPU per time window, added into g and H. Missing kernels: Qκ/Qp, waveform, envelope.
4. Validation at 0.05–0.1 Hz, then 0.5, 1, 2 Hz with convergence in h and l.

## Files

* `lib/sgtRadial1D.jl`: `computeSGTRadial` (20 radial functions per (ω, l, r)), `radialToDisk` (strain on (r, θ)), `lcutSourceReceiver`.
* `env.jl`: environment without Metal or plotting. `run.jl`: stages `check`, `lconv`, `hconv`, `cost`, `probe`.
* `slurm/sgt.sbatch`: batch script for stella (Julia 1.12.7).

## l cut

Smallest l for which the WKB decay ∫ √max(0, (l+½)²/r² − ω²/v²) dr between the source and the nearest stored
radius reaches ln(1/ε); v is the slowest wave speed. This is the static radius-ratio rule plus the evanescent
decay at frequency ω. `lconv` measures the actual error against ε.

## Limits

* Stored radii must be in the solid mantle (the fluid-core side needs `computeSGTDisk`).
* No l cut exists for a source within 1 km of the stored radii (error, not a silent fallback).

## Status and results

See the end of this file once the stella runs are read: `/gpfs/scratch/nobuaki/cmb_sgt/<run>/summary.txt`, logs in
`/gpfs/scratch/nobuaki/cmb_sgt/logs/`.
