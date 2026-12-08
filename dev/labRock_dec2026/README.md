# dev/labRock_dec2026 — Lai et al. (2021) laboratory sample with flexOPT

> **Rule for everyone working here, and for their Claude (the most important rule of
> flexOPT.jl): never modify anything in `src/` without asking Nobuaki Fuji explicitly
> first and getting his OK.** Say which file, what change and why, then wait. New code
> goes in `dev/`, `helpers/` or `notebooks/`. See also `CLAUDE.md` at the repository root.

Goal: redo the waveform modelling of **Lai, Fuji, Katayama, Bonilla & Capdeville (2021)**,
*Rock deformation monitoring using Monte Carlo waveform inversion*, JGR Solid Earth 126,
e2021JB021873 (data: Zaima & Katayama 2018, doi:10.1029/2018JB016377) with flexOPT:
**OPT3 and OPT5, cut cells, purely elastic first**, in the **time domain** (lumped
predictor–corrector) and the **frequency domain** (for Q later), with the rock|jacket
interface written as a discontinuity (cut cells on both sides + jump conditions).

Started 2026-12-08 (Nobu + Claude); a collaborator continues from this file.
Claude-authored; nothing in `src/` has been changed for this sub-project yet.

## 1. What the paper did (the target)

| item | Lai et al. (2021) |
|---|---|
| sample | Aji granite cylinder, Ø 20 mm × 40 mm, two flats cut 0.6 mm deep (18.8 mm apart) for the transducers |
| jacket | Shin-Etsu KE45 W RTV silicone around the lateral surface: Vp 1390, Vs 138 m/s, ρ 1050, Qp 6, Qs 4 (Table 2); Poisson 0.47–0.49 |
| outer boundary | free surface outside the jacket |
| solver | SEM3D, hexahedra ≈ 0.3 mm, degree 5, 3 SLS (33 kHz–3.3 MHz) for constant Q |
| source | P: explosion; S: shear stress along xz; STF = recorded input wavelet low-passed at 2 MHz (App. B) |
| geometry of source/receiver | setting (b): both slightly **outside** the rock, in the jacket (Fig. 2) |
| records | strain (P and S pairs separately), antipodal transducer |
| processing | Butterworth 1.5–3.5 MHz (P), 1.0–3.0 MHz (S), Hann window on first arrivals, ~8 μs |
| inversion | 6000-model grid search on (Vp, Vs, Qp, Qs), objective = α·CC + β/L1 + γ/L2 |
| rock ranges | Vp 3700–5800, Vs 2660–3550 m/s, ρ = 2650 fixed, Qp 10–200, Qs 10–90 |

## 2. What flexOPT has today, and what is missing

| piece | status |
|---|---|
| cut-cell free surface, 3-D, OPT3 (`src/cutCells`, stage 2) | done; oblique planes vs SPECFEM3D ≈ 4 % raw L2 (`dev/cutCells/outputs/compare3D/errors.csv`) |
| OPT5 cut cells | 1-D and 2-D done; 3-D supported by `dev/cutCells/run3D.jl` (`FLEXOPT_CUT_SCHEME=OPT5`) but no 3-D result yet |
| lumped-future predictor–corrector (`propagateLinearSystem`, `predictor_mode=:lumped_future`) | done, used with cut rows in 3-D (k = 2 corrections) |
| stencil / CSR kernels (`FLEXOPT_SPMV`) | done; the stencil kernel still **stores** coefficients per point (on-the-fly coefficients = "step 2c", not done) |
| **internal discontinuity (stage 3 of `src/cutCells`)** | **design only** (README of `src/cutCells`, Ovcharenko 2015 eq. 31–42) — the main new development here |
| 3-D frequency domain `3DsismoFreqIsoHetero` with constant Q (`dev/japanTrench_nov2026` f2–f4) | done; one sparse LU per frequency → practical limit ≈ 0.5–1 M complex unknowns |
| Q in the time domain (memory variables) | missing (new famousEquation → `src/`) |
| strain output in 3-D | missing (`application/Outputs_1D` has the 1-D "cooking" recipes) |

## 3. The jacket and the interface condition (decision needed)

Silicone S waves are not resolvable: λ_S = 138/2e6 ≈ **69 μm** at 2 MHz, against
Δx ≈ 125 μm for the rock. With Poisson 0.47–0.49 and Qs = 4 the jacket is almost a
viscous fluid. Two options for the purely elastic start:

* **(a) jacket as a fluid (μ = 0)** — rock|jacket conditions: normal displacement
  continuous, normal traction continuous, tangential traction zero on both sides
  (a slipping solid–fluid interface). This is how "normal displacement and traction
  continuous" reads, and it removes the unresolvable S mode. A displacement-based
  fluid can carry spurious zero-frequency (rotational) modes: watch for them.
* **(b) welded solid–solid** (all of u and the traction continuous, as in SEM3D), keeping
  μ_silicone: physically what the paper did, but its S waves are aliased on any
  affordable grid unless Qs = 4 kills them, i.e. only sensible in the frequency domain
  or with time-domain Q.

Stage 3 should implement both (the transfer U0 = (B⁻A⁻)⁻¹A⁺B⁺U1 differs only by which
jump conditions fill B, A), with a 1-D/2-D analytical check for each.

## 4. Plan (stages)

| stage | content | needs `src/`? |
|---|---|---|
| A `sizing`, `geometry` | grid sizes; rock and jacket level sets, volumes vs closed forms, cells cut by both interfaces (this folder) | no |
| B rock only, free surface | Appendix A model (b): cut cylinder with free surface; OPT3/OPT5 cut-cell vs zigzag; reference = Lai's SEM3D synthetics if available, otherwise SPECFEM3D on an external (gmsh) mesh | no (existing stage 2) |
| C stage 3 interfaces | two-sided cut rows + jump conditions (welded and slip); 1-D two-layer bar and 2-D inclusion vs analytical solutions, then 3-D | **yes** (`src/cutCells/`, ask Nobu first) |
| D rock + jacket, elastic, time domain | OPT3 and OPT5, lumped predictor; transducers in the jacket (setting b); strain at the receiver | strain output: probably |
| E frequency domain | Q off vs D on a down-scaled copy (the problem depends only on f·L/V: a 4× coarser grid at 4× lower frequency tests the same physics in ~1/64 of the unknowns); then Q on | maybe (cut rows in the frequency operator) |
| F Q at full band | time-domain memory variables (new famousEquation) **or** frequency domain on Alps (`areas/alps-cscs-gpu`) | yes |
| G data | Zaima & Katayama traces + input wavelet, the paper's filters/windows, raw comparison, then the grid search / gradient inversion | no |

## 5. Sizing (from `run.jl sizing`; OPT3, Courant 0.4 assumed)

| Δx | full sample (jacket 0.5 mm) | assembled A,L,R | S points/λ at 2 / 3 MHz |
|---|---|---|---|
| 0.125 mm | ≈ 10 M nodes, 30 M dof | ≈ 150 GB | 10.6 / 7.1 |
| 0.2 mm | ≈ 2.5 M nodes | ≈ 37 GB | 6.6 / 4.4 |
| 0.25 mm | ≈ 1.3 M nodes | ≈ 20 GB | 5.3 / 3.5 |

Δt ≈ 9 ns at 0.125 mm → ≈ 900 steps for 8 μs: the marching is cheap; **memory is the
limit**. At the accuracy of the 3-D cut-cell benchmark (0.125 mm) the assembled operator
does not fit on the M1 Max (64 GB). Ways down, in order of effort: (1) half height
(z-mirror symmetry for the P pair if both transducers are at the same height, or a
truncated height with absorbing ends: top/bottom reflections arrive after ≈ 7.7 μs);
(2) OPT5 at a coarser grid (fewer points per λ for the same error — to be measured);
(3) stencil coefficients computed on the fly from (ρ, λ, μ) for the uncut nodes (only two
materials!) with cut rows stored explicitly (≈ 0.3–0.5 M cut nodes × 15 kB ≈ 5–8 GB);
(4) Alps GPUs.

## 6. Open questions (for the collaborator)

1. Jacket thickness, and is it also on the end faces? (Fig. 1c; placeholder 0.5 mm, lateral only.)
2. Heights of the P and S transducer pairs, and the transducer diameter (Fig. 1a: "10 mm"?).
   A transducer is better modelled as a traction over its glued area than as a point.
3. Interface: fluid-like jacket with slip (option a) or welded (option b) for the first runs?
4. Do we still have Ssu-Ting Lai's SEM3D mesh, synthetics and STF? (Best reference for B–D.)
5. The Zaima & Katayama (2018) records (dry and wet, every stress step) and the recorded input wavelet.
6. Which strain component is recorded (ε_xx on the flat for P, ε_xz for S?).

## 7. Running

```sh
julia --project=. dev/labRock_dec2026/run.jl sizing
julia --project=. dev/labRock_dec2026/run.jl geometry          # d050 d025
julia --project=. dev/labRock_dec2026/run.jl geometry d0125    # target grid
```
Figures: `dev/labRock_dec2026/outputs/geometry/sample_<case>.png` (git-ignored).
All sample values live in `sampleGeometry.jl` (`LAB`); PLACEHOLDER marks what still has
to be read off Fig. 1 or confirmed.
