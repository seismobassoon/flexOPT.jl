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

1. **(this folder; runs of 30 Dec below)** Threaded banded solver, l cut, comparison with `computeSGTDisk`, convergence in h and l, cost up to 0.2 Hz.
2. Radial functions stored per (ω, l) instead of strain on (r, θ) (the solver of step 1 already returns them).
3. Strain and kernels on the GPU per time window, added into g and H. Missing kernels: Qκ/Qp, waveform, envelope.
4. Validation at 0.05–0.1 Hz, then 0.5, 1, 2 Hz with convergence in h and l.

## Files

* `lib/sgtRadial1D.jl`: `computeSGTRadial` (20 radial functions per (ω, l, r)), `radialToDisk` (strain on (r, θ)), `lcutSourceReceiver`.
* `lib/sgtAssembly1D.jl`: assembly with memory linear in the number of nodes.
* `env.jl`: environment without Metal or plotting. `run.jl`: stages `check`, `lconv`, `hconv`, `cost`, `assembly`, `probe`.
* `slurm/sgt.sbatch`: batch script for stella (Julia 1.12.7).

## l cut

Smallest l for which the WKB decay ∫ √max(0, (l+½)²/r² − ω²/v²) dr between the source and the nearest stored
radius reaches ln(1/ε); v is the slowest wave speed. This is the static radius-ratio rule plus the evanescent
decay at frequency ω. `lconv` measures the actual error against ε.

## Limits

* Stored radii must be in the solid mantle (the fluid-core side needs `computeSGTDisk`).
* No l cut exists for a source within 1 km of the stored radii (error, not a silent fallback).

## Status and results (stella, 30 Dec 2026; PREM, OPT5 + Q + TI, source depth 200 km, stored radii in the lowest 500 km)

Errors: worst (source, strain) pair. Against `computeSGTDisk` and for the l cut: maximum norm; for h: L2 over radii and angles.

* **Same result as `computeSGTDisk`** (same l, both families, h = 10 and 20 km, 0.005–0.1 Hz): strain within 1.4e-10.
  This checks the solver, not the physics: both share the operators, sources and strain formulas.
* **Speed** (h = 10 km, one thread): 0.7 ms (TSGT) and 0.5 ms (RSGT) per (ω, l), against 48 and 33 ms for `computeSGTDisk` with 19 angles
  (that time includes its sum on (r, θ)).
* **l cut** with ε = 1e-8: l = 224, 413, 780 at 0.05, 0.1, 0.2 Hz (1861 at 0.5 Hz, 3646 at 1 Hz); error ≤ 2.4e-7 (h = 5 km, 0.05–0.2 Hz).
* **Windowed assembly** (`lib/sgtAssembly1D.jl`): identical matrices (difference 0), memory linear in n. The dense assembly was
  killed (16 GB) at h = 0.25 km; the windowed one peaks at 2.5 GB there.
* **Convergence in h** (range over TSGT/RSGT; reference h = 0.3125 km up to 0.2 Hz, 0.125 km above):

| f (Hz) | h = 2.5 | 1.25 | 0.625 | 0.5 | 0.25 km |
|---|---|---|---|---|---|
| 0.05 | 0.3 % | 0.08–0.09 % | 0.02 % | | |
| 0.1 | 2.1–2.3 % | 0.4–0.5 % | 0.05–0.09 % | | |
| 0.2 | 32–45 % | 3.2–4.3 % | 0.4 % | | |
| 0.5 | | | | 3.2–5.9 % | 0.4–0.5 % |
| 1.0 | | | | 10–38 % | 1.5–2.8 % |

  The reference is the finest grid of the same scheme, so the true errors are slightly larger. Observed order: about 2 to 3, not 4.
* **OPT3** needs a much finer grid: at h = 1.25 km, 1.6–1.8 % at 0.05 Hz and 13–14 % at 0.1 Hz (reference h = 0.625 km).
* **Near-boundary rows** `nearRows=clippedFamily` (OPT5's own rows instead of OPT3 ones): about half the error at 0.2 Hz, but the band goes from
  5 to 9 and the solve is 1.3 to 1.8 times slower. No clear gain; `:fallback` is kept. The cause of the order < 4 is not found.
* **Cost** (8 threads on one node, all busy). 0.05–0.2 Hz, h = 1.25 km: 0.24 core-hours and 2.5 GB per source depth, measured. The next two are
  extrapolated from the measured time per (ω, l), ω step 1/2048 s, radii every 2 km: 0.05–0.5 Hz at h = 0.5 km, 7 core-hours, 39 GB;
  **0.05–1 Hz at h = 0.25 km, 50 core-hours, 152 GB** (the estimate before these runs was 13 core-hours).

Runs: `/gpfs/scratch/nobuaki/cmb_sgt/<run>/summary.txt`, all together in `SUMMARY.txt` there; logs in `logs/`.

## Open questions

* Seismograms (ScS, SKS wiggles) from these SGTs, and a comparison with an independent code: not done yet.
* Cost at 1 Hz: leaving out the nodes far below the turning depth at high l would shorten most systems; not tried.
* 2 Hz: neither h nor cost measured.
