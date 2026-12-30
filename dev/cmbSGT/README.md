# dev/cmbSGT — high-frequency 1-D strain Green's tensors for the CMB region

"Go" of N. Fuji on 30 Dec 2026 for step 1, all runs on stella. `src/` is not modified.

## Goal

RSGT and TSGT up to high frequency (1–2 Hz in the end) for on-the-fly partial derivatives, then
g = Σ Jᵢᵀdᵢ and H = Σ JᵢᵀJᵢ accumulated waveform by waveform, for a 3-D model of the base of the mantle.

## Decisions

* OPT5, attenuation Q, radial TI (PREM first), 1-D frequency domain, LU (banded).
* Unknowns: Vp, Vs, Qp, Qs; ρ fixed. TSGT source depths every 20 km (superseded by the basis: any depth). These are defaults proposed to N. Fuji and
  covered by his go; to be revised if he prefers otherwise. 3-D block size: after the first kernels / coverage map.
* H: solve (H + λI) δm = g every K events (option 2). Blocks that are not sampled stay at the
  reference model and are shown as such, with the resolution.
* The sum over l is cut by an explicit source–receiver rule, never by a silent cap (`computeSGTDisk` has `lcap = 2000`).

* Zone: 1000 km above the CMB (N. Fuji, 31 Dec 2026): Vs for the LLVPs and their details, Vp for ULVZs, Qs together with Vs for composition.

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
* **Why the order was 2 to 3, and how to get 4** (same evening). OPT5 needs BOTH its own near-boundary rows (`nearRows=clippedFamily`, not the
  OPT3 rows of `:fallback`) AND its own source stencil Γ (`source=gamma`, not a Lagrange δ); with only one of them the order stays 2. This was
  already measured for the SH shell in stage p7 of `dev/spherical1Delastic`; the SGT code (`computeSGTDisk` and the first version here) had neither.
  For RSGT, solved as an adjoint, Γ goes on the reading at the stored radii, not on the load at the receiver. Where Γ would cross an
  interface (stored radii within a few nodes of 3480 and 3630 km) the Lagrange reading is kept (order 2 there, with a warning).
  Strain error against h = 0.3125 km (TSGT / RSGT), h = 2.5, 1.25, 0.625 km:

| f (Hz) | rows + Γ | first version (neither) |
|---|---|---|
| 0.05 | 2.2/2.6e-4, 1.4/1.7e-5, 0.9/1.0e-6 | 3.3/2.7e-3, 8.6/7.8e-4, 1.8/1.5e-4 |
| 0.1 | 6.9/8.0e-3, 4.5/5.2e-4, 2.7/3.1e-5 | 2.3/2.1e-2, 5.5/3.5e-3, 8.5/5.1e-4 |
| 0.2 | 0.22/0.32, 1.4/2.1e-2, 0.8/1.2e-3 | 0.32/0.45, 3.2/4.3e-2, 3.8/4.2e-3 |

  The band goes from 5 to 9: the solve is 1.4 to 1.8 times slower at the same h. Use it for the SGTs (options `nearRows=clippedFamily source=gamma`).
* **Cost** (8 threads on one node, all busy). 0.05–0.2 Hz, h = 1.25 km: 0.24 core-hours and 2.5 GB per source depth, measured. The next two are
  extrapolated from the measured time per (ω, l), ω step 1/2048 s, radii every 2 km: 0.05–0.5 Hz at h = 0.5 km, 7 core-hours, 39 GB;
  **0.05–1 Hz at h = 0.25 km, 50 core-hours, 152 GB** (the estimate before these runs was 13 core-hours).

Runs: `/gpfs/scratch/nobuaki/cmb_sgt/<run>/summary.txt`, all together in `SUMMARY.txt` there; logs in `logs/`.

## Seismograms against classic DSM

* **Against classic DSM** (tipsv re = 1e-4, tish in quadruple precision re = 1e-3; PREM + Q, source 200 km, 27 distances 10–140°, OPT5 rows + Γ,
  h = 1.25 km, raw spectra): L2 misfit ≤ 2e-4 up to 0.1 Hz, ≤ 6e-4 for 0.1–0.15 Hz, ≤ 2.1e-3 for 0.15–0.2 Hz (Z, R, T), same for TSGT and RSGT.
  With h = 0.625 km against tipsv re = 1e-5: ≤ 3.0e-4 in every band.
* Tools: stage `seis` (surface spectra by TSGT and by RSGT; they agree to 7e-15 for f ≤ 0.02 Hz) and `compareDSM.jl` (classic DSM tish + tipsv,
  `slurm/makeDSMinputs.py`; wiggles in `figures/` and `compare_*/section_{ScS,SKS}.png`;
  the drawing clips peaks above 10 deg).

## Compact storage (question of N. Fuji, 31 Dec 2026)

* Sources and receivers lie above the stored zone, so for every (ω, l) the field there is a combination of 2 P-SV solutions and 1 SH solution,
  the same for all source depths. In the 0.2 Hz set the 3rd singular value of the P-SV columns is 2e-8 of the first (single precision).
  Stage `depthbasis` predicts other source depths from that basis and compares with direct solutions: strain within 2e-10 at 0.05, 0.1 and 0.2 Hz for a source at 213 km
  (h = 0.625 km, condition of the 2x2 fit ≤ 1.8); depths 50, 413, 635 km and 1 Hz: `depthbasis_*/summary.txt`
  (`*_l0bug`: first run, l = 0 wrongly treated with one solution; do not use).
* All depths tested (50, 213, 413, 635 km) hold within 3e-10 up to 0.2 Hz; 213 km within 2e-8 at 0.5 and 1 Hz (h = 0.25 km).
* **Production** (`lib/sgtBasis1D.jl`, stage `basis`, `slurm/basis1Hz.sh`; N. Fuji chose 1000 km above the CMB, 31 Dec 2026): 0 to 1 Hz, ω step
  1/2048 s, ω_I·tlen = ln 10⁴, one file per frequency `basis1Hz/freq/wKKKKK.jld2` with `Q` (basis, radii 3480:2:4480 km, 10 numbers), `C` (coefficients
  of source depths 0.625:1.25:699.375 km, 10 numbers), `rsgt` (receiver at the surface, 20 numbers), `cond`. TSGT of depth iz: `basisToRadial(Q, C, iz)`.
  h = 0.625 km up to 0.2 Hz, 0.35 km up to 0.5 Hz, 0.2 km up to 1 Hz (aim: strain error below about 1 %). Restart: run `basis1Hz.sh` again, finished files are kept.
  Size about 760 GB (165 kB per (ω, l): Q 40, C 45, rsgt 80), more than the 170 GB first announced.
  Checks against direct solutions: `basisCheck_*/summary.txt`: 2e-6 at 0.045 Hz, 1.2e-5 at 0.2 Hz (TSGT), 3e-6 (RSGT). This is the single precision
  of the files: with the basis kept in double precision the error is 6e-11 at 0.1 Hz (`checkPrecision.jl`). Near interfaces (Γ would cross) a few depths and radii use the order-2 reading.
  C is not smooth across an interface of the model: interpolate in depth inside one layer only.
* Interpolation in r (`checkCompact.jl`, 0.2 Hz, S wavelength 36 km, radii every 10 km, values and derivatives): 2.3e-2 with 2 radii, 5.9e-4 with 4, 1.9e-5 with 6.
* In θ nothing is interpolated: the sum over l gives any angle.

## Open questions

* Cost at 1 Hz: leaving out the nodes far below the turning depth at high l would shorten most systems; not tried.
* 2 Hz: neither h nor cost measured.
