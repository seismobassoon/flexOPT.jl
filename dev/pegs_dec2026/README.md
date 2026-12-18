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
