# dev/pegs_dec2026 — prompt elasto-gravity signals (PEGS) with a self-gravitating OPT entry

Started 2026-12-18 (Claude, for the Geodynamica gallery). Run:

    julia --project=. -t auto dev/pegs_dec2026/run.jl all        # or: harms | halfspace

## Plan
1. famousEquations entry `2DsismoFreqSelfGravity` (P-SV, frequency domain), fields (u_x, u_y, ψ):
   `m u − ∇·(C:∇u) + κ∇ψ = F`, `∇²ψ + ∇·(r u) = F₃`, with ψ = φ₁/(4πGρ0), κ = 4πGρ0ρ, r = ρ/ρ0.
   ψ is solved everywhere, also where ρ = 0 (air), so δg = −∇φ₁ is known ahead of the P front and above
   the ground. Background-gravity (g₀) terms are NOT in the entry (next step).
   **Status: prototype in `selfGravityEntry.jl`, evaluated inside module flexOPT by run.jl (src/ untouched).
   Moving it to src/motorsOPT/famousEquations.jl needs Nobu's OK (CLAUDE.md).**
2. Validation against the analytic gravity perturbation of a point force in an infinite medium
   (2-D analogue of Harms et al. 2015, GJI 201, 1416): `stages/harms.jl`.
3. Half-space with free surface: δg_z (+ free-air term), ü_z, accelerometer ü_z − δg with and without the
   feedback κ∇ψ: `stages/halfspace.jl`.

## Results
* harms v3 (dx 16/8/4/2 km, 0.04 Hz, ω − 0.05i): ψ relative error 0.07–0.16 → 1e-3 → 3e-4…1.6e-3; ∂xψ
  0.13–0.45 → 2.5e-3…6e-3 → 6e-4…1.5e-3. The feedback κ∇ψ changes ψ by ~1e-4 (Cowling-like analytic is fine).
  Time domain (dx 4 km, 33 frequencies): δg_x before, through and after P on the analytic curve.
* Bugs on the way: (v1) echoes of the frame after S, 150 km sponge too thin → 300 km, σ = 2.5π/T.
  (v2) a 15–29 % error independent of dx: **∇²ψ has no material variable, so it is part of EVERY
  per-variable assembly** (geoAssemble with all materials 0 returns it). Splitting A(ω) = K − ω²M + iωM_γ by
  assembling with only ρ non-zero multiplied the Laplacian by (1 − ω² + iωγ). Fix: subtract the all-zero
  assembly from the ω-scaled parts. Worth a line in the entry's comment.
* halfspace v1: source too long (σ_t 20 s), its own P started before the marked arrival; M0 unrealistic.
  v2 (dx 5 km, 58 frequencies to 0.12 Hz, M0 1e17 N m/m, σ_t 8 s at synthesis): the elastic run (no feedback)
  is not zero before P numerically (Gaussian tail + dispersion, ~1e3 nm/s²), so the gravity-induced ground
  acceleration is taken as the DIFFERENCE feedback on − off (linear problem). Before P (t < centroid − 4.5σ_t + r/α):
  | station | max δg (nm/s²) | max ü induced | max a_z = ü − δg | a/δg |
  |---|---|---|---|---|
  | 200 km | 3.0 | 1.6 | 1.4 | 0.47 |
  | 300 km | 14.5 | 5.5 | 9.1 | 0.62 |
  | 400 km | 36.2 | 9.9 | 26.3 | 0.73 |
  = partial cancellation of PEGS on inertial sensors (Vallée et al. 2017), without the g₀ terms.
  100 km not plotted (pre-P window shorter than the source; wrap-around offset of the static field).
* Paper: paragraph "Self-gravitation and prompt elasto-gravity signals" at the end of "How much physics do we
  need?", figures fig:pegsHarms and fig:pegsHalfspace (backup /tmp/geodynamica-sub-tem.tex.bak_20261218_pegs).

## Open questions
* g₀ terms (buoyancy, advection of initial stress) in a second entry or as optional variables?
* 3-D entry, spherical Earth (planet1D) for real PEGS comparisons (Tohoku, Vallée et al. 2017).

## Spherical Earth (18 Dec): stages `sphereChecks` and `tohoku` (Nobu: "PEGS dans la Terre sphérique pour voir si
Martin Vallée a pu bien faire ça")

`lib/selfGravSphere.jl`: SNREI (self-gravitating, non-rotating, elastic, isotropic) spheroidal response per degree
l, frequency domain, conventional DSM linear elements (U, V, P per node; fluid core and ocean in displacement form
with μ = 0, V separate across solid–fluid interfaces; exterior P ∝ r^{−(l+1)}), moment-tensor point source at the
pole (pole coefficients of dev/spherical1Delastic/lib/sources1D.jl). Not an OPT scheme yet: it is the reference.

`sphereChecks`:
* homogeneous sphere, l = 0: elastic radial modes 0.52013 / 1.2132 / 1.85608 mHz vs exact 0.52013 / 1.21319 /
  1.85607 (h 10 km); self-gravitating 0.33812 / 1.14701 / 1.81351 vs exact ω² = ω_e² − 16πGρ/3: 0.33812 / 1.14701 /
  1.8135;
* Kelvin Love numbers (static tide l = 2, homogeneous, λ/μ = 1000, h 20 km): h2 0.6660 (0.6662), k2 0.3996 (0.3997);
* isotropic PREM: 0S0 1227.61 s with full gravity (published 1227.52 s; Cowling 1133 s, none 1064 s); 0S2–0S5 0.5 %
  shorter than the published periods, as expected for an elastic model at the 1 s velocities (the published
  values include anisotropy and the Q dispersion of shear-dominated modes; 0S0, κ-dominated, agrees to 1e-4).

`tohoku`: Vallée et al. (2017) set-up (their supplement): GCMT centroid 37.52°N 143.05°E 20 km,
(203°, 10°, 88°), M0 5.31e22 N·m, triangle 140 s; PREM mantle + 40 km continental crust (my 2-layer crust: their
values are not given); a_z = ü_z − δg_up, causal Butterworth 2-pole HP 0.002 Hz + 6-pole LP 0.03 Hz; 11 stations
(IRIS coordinates; F-net FUK, SHR approximate: their distances match the paper to 1 %). Their modelling: AXITRA
(flat layers, Earth flattening), no self-gravitation: δg from the elastic field, then ü from the body force ρΔg,
free-air/Bouguer neglected. Variants here: `full` (SNREI), `first` (as theirs, but spherical), `firstG` (first
order with the g0 terms).
* v1 (fmax 0.06 Hz, ω_I·tlen = ln 1e4): not usable for `full`: the late arrivals of the 4096 s period wrap to t = 0
  with weight 1e-4 (150 nm/s² of δg at MAJO at t = 0), and the g0-term response leaked through the band truncation
  (0.055 Hz ringing growing towards P). `first`: −2.0 nm/s² 5 s before P at MDJ and INCN (paper: ~−1.5).
* v2 (fmax 0.12 Hz, ω_I·tlen = ln 1e10, crust h = 2 km): see below.
* v2 results (a_z 5 s before P, nm/s²; full / first-order "as Vallée" / first + g0; leak = |ü| of the elastic run
  before P, removed by the difference):

| station | Δ | full (+free-air) | first | first+g0 | leak | Vallée Fig. 3 sim. (read off) |
|---|---|---|---|---|---|---|
| MDJ | 12.4° | −1.76 (−1.74) | −1.64 | −1.66 | 22 | ≈ −1.7 |
| FUK | 12.6° | −1.06 | −1.06 | −0.99 | 22 | ≈ −0.8 |
| INCN | 13.0° | −2.12 | −1.99 | −2.02 | 27 | ≈ −1.9 |
| NE93 | 17.9° | −1.68 | −1.61 | −1.57 | 17 | ≈ −1.3 |
| BJT | 21.0° | −1.46 | −1.34 | −1.36 | 27 | ≈ −1.3 |
| MA2 | 22.6° | −0.27 | −0.27 | −0.25 | 4 | ≈ −0.2 |
| XAN | 27.8° | −0.81 | −0.74 | −0.75 | 12 | ≈ −0.6 |
| ULN | 28.1° | −0.82 | −0.77 | −0.76 | 7 | ≈ −0.6 |

  At 12–28° the self-gravitating spherical result and the first-order treatment differ by ≤ 10 % (the g0 terms and
  the self-coupling are below that; the free-air term ~1 %, as they estimated), and both are within ~20 % of their
  simulated curves (my reading of their figure; different crust, flattening vs sphere). MAJO, INU, SHR (< 7°):
  NOT resolved here — the traces are not zero at t = 0 (MAJO 250 nm/s², INU 17) and the elastic leakage is
  2e2–3e4 nm/s²; open (near-field static term, l truncation, or the zero-frequency modes of the fluid core in
  displacement form).

### v4 (final for now): constant lmax = 2000, fmax 0.12 Hz
The near-station artefact of v2 was the frequency-dependent lmax (300 + ωa/2.5 km/s): a cut in l that moves with ω is
an acausal filter (MAJO δg_first at t = 0: −46 / −1.8 / −0.02 nm/s² for lmax 300+ωa/2.5, 600+2ωa/2.5, constant 150).
With lmax fixed (2000, taper over the last 20 %) every trace starts at 0. a_z 5 s before P (nm/s²):

| station | Δ | full (+FA) | first ("as Vallée") | first + g0 | full / first |
|---|---|---|---|---|---|
| MAJO | 4.0° | −0.79 (−0.79) | −0.68 | −0.78 | 1.16 |
| INU | 5.3° | −0.91 | −0.89 | −0.90 | 1.02 |
| SHR | 6.7° | −0.38 | −0.37 | −0.37 | 1.03 |
| MDJ | 12.4° | −2.04 (−2.03) | −1.95 | −1.94 | 1.05 |
| FUK | 12.6° | −1.34 | −1.29 | −1.27 | 1.04 |
| INCN | 13.0° | −1.91 | −1.82 | −1.81 | 1.05 |
| NE93 | 17.9° | −1.60 | −1.51 | −1.49 | 1.06 |
| BJT | 21.0° | −1.42 | −1.34 | −1.31 | 1.06 |
| MA2 | 22.6° | −0.27 | −0.26 | −0.25 | 1.04 |
| XAN | 27.8° | −0.80 | −0.75 | −0.74 | 1.07 |
| ULN | 28.1° | −0.84 | −0.79 | −0.78 | 1.06 |

Conclusion: the first-order treatment of Vallée et al. (δg from the elastic displacement, then ü from −ρ∇φ1 only)
is within 2–7 % of the full self-gravitating spherical solution at every station except MAJO (16 %, where the g0
terms matter at 4°: first + g0 recovers the full value); the free-air term is < 1 %. The full solution is
systematically a few % larger (more negative). Residual: small wiggles (~0.2 nm/s²) on the full MAJO trace from
20 s on, the leakage of the elastic run through the g0 terms (2.6e2 nm/s² pre-P in ü_none). The v2 values at
12–28° in the table above were ~5 % off (frequency-dependent lmax); use these.

## Juhel et al. (2019) configuration (19 Dec): stage `juhel`
Nobu: check that our frequency-domain simulation does roughly what Juhel et al. (2019, GJI 216, 935; normal modes)
did. `julia --project=. -t 6 --gcthreads=1 dev/pegs_dec2026/run.jl juhel` (`PEGS_JUH_MODELS=prem` = quick look).
* Config: isotropic PREM without ocean (original PREM crust), l ≤ 2695 at every frequency, spectra to 0.2 Hz with a
  cosine taper 0.1–0.2 Hz (their mode sum: f ≤ 200 mHz, taper 100–200 mHz), tlen 2048 s, ω_I·tlen = ln 1e10,
  GCMT + 70 s triangle, causal Butterworth 2–30 mHz; stations KA (Kamioka) + the 11 Vallée stations. Same numerics
  with PREM + 40 km continental crust (tohoku.jl model) to separate model and numerics.
* Cost: 410 frequencies × (full, none, first) at l ≤ 2695 ≈ 1 h 55 for PREM on 6 threads (Mac shared). Spectra
  in 10 interleaved, separately cached chunks (`juhel_chunk_*`): the first single-block run (8 threads) died
  after 85 min with a segfault in Julia's parallel GC (`jl_parallel_gc_threadfun`); rerun with `--gcthreads=1`.
* PREM results, 5 s before P (nm/s²; g1 = δg_up incl. free air, s̈ = ü_full − ü_none, a_z = s̈ − g1):

| station | Δ | g1 | s̈ | a_z full | a_z first | leak ≤ P−10 s |
|---|---|---|---|---|---|---|
| KA | 4.71° | −1.460 | −2.112 | −0.652 | −0.647 | 27 |
| MAJO | 3.99° | −1.361 | −1.790 | −0.429 | −0.419 | 20 |
| INU | 5.31° | −1.305 | −1.897 | −0.592 | −0.580 | 14 |
| SHR | 6.70° | −0.597 | −0.818 | −0.221 | −0.215 | 2.2 |
| MDJ | 12.36° | 1.600 | −0.119 | −1.719 | −1.632 | 0.6 |
| FUK | 12.62° | 0.721 | −0.350 | −1.072 | −1.016 | 1.3 |
| INCN | 13.02° | 1.671 | 0.040 | −1.631 | −1.543 | 0.15 |
| NE93 | 17.85° | 1.927 | 0.454 | −1.473 | −1.364 | 0.12 |
| BJT | 21.02° | 1.615 | 0.311 | −1.304 | −1.202 | 0.16 |
| MA2 | 22.60° | −0.024 | −0.228 | −0.203 | −0.186 | 0.09 |
| XAN | 27.75° | 0.791 | 0.083 | −0.708 | −0.652 | 0.09 |
| ULN | 28.10° | 0.867 | 0.118 | −0.749 | −0.689 | 0.07 |

  As in their description: at INU g1 and −s̈ cancel until ~40–45 s, then −s̈ dominates; at MDJ g1 ~ 1–2 nm/s²
  before P with little induced motion. Not checked against their digitised curves (overlay to do by eye on
  their Figs 2/7: outputs/pegs_juhel_compare top row, in their convention). Leak = |ü| of the elastic run
  (numerical, removed by the difference; 260 nm/s² with tlen 4096 in tohoku v4).
* PREM + 40 km continental crust (tohoku.jl model), same numerics, a_z 5 s before ITS P (P 1–3 s later), and at
  PREM's P−5 s (same time); effect = (crust − PREM)/|PREM|:

| station | crust40, own P−5 | crust40, PREM's P−5 | effect own / same t |
|---|---|---|---|
| KA | −1.161 | −0.836 | −78 % / −28 % |
| MAJO | −0.832 | −0.540 | −94 % / −26 % |
| INU | −1.040 | −0.789 | −76 % / −33 % |
| SHR | −0.415 | −0.344 | −88 % / −56 % |
| MDJ | −2.033 | −1.927 | −18 % / −12 % |
| FUK | −1.337 | −1.239 | −25 % / −16 % |
| INCN | −1.906 | −1.814 | −17 % / −11 % |
| NE93 | −1.610 | −1.585 | −9 % / −8 % |
| BJT | −1.431 | −1.413 | −10 % / −8 % |
| MA2 | −0.270 | −0.268 | −33 % / −32 % |
| XAN | −0.800 | −0.794 | −13 % / −12 % |
| ULN | −0.843 | −0.837 | −13 % / −12 % |

  The slower 40 km crust delays P by 1–3 s and enlarges a_z: +10–15 % at 12–28° at the same time, +25–55 %
  within 7° (where the signal grows steeply just before P, the later P adds as much again). Numerics check:
  crust40 here (l ≤ 2695, 0.2 Hz, tlen 2048) vs tohoku v4 (l ≤ 2000, 0.12 Hz, tlen 4096): MDJ −2.03 / −2.04,
  INCN −1.91 / −1.91, BJT −1.43 / −1.42, MA2 −0.270 / −0.27; near stations INU −1.04 / −0.91, MAJO −0.83 / −0.79
  (higher l and band matter only within ~5°).
