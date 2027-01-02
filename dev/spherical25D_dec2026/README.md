# dev/spherical25D_dec2026 — 2.5-D spherical elastic waves (AxiSEM-like), DRAFT

Approved by Nobu on 20 Dec 2026 (draft in dev/, not in src/). After the merge of `reorg/dev-tree` this folder moves
to `dev/seismology/global/`.

## Equations (lib/spherical25DEquations.jl)

Source on the symmetry axis; meridian half-plane (s ≥ 0, z), s ≡ x, z ≡ y for the gallery helpers. Azimuthal orders,
real convention

    u = Σ_m [ U_s^m cos mφ,  U_φ^m sin mφ,  U_z^m cos mφ ]

Strain of one order: ε_ss = ∂s U_s, ε_φφ = (U_s + m U_φ)/s, ε_zz = ∂z U_z, 2ε_sz = ∂z U_s + ∂s U_z,
2ε_sφ = ∂s U_φ − (m U_s + U_φ)/s, 2ε_φz = ∂z U_φ − m U_z/s.

Momentum × s (weak form with measure s ds dz, symmetric):

    s ρ ∂t²U_s = ∂s(s σ_ss) + ∂z(s σ_sz) + m σ_sφ − σ_φφ + s f_s
    s ρ ∂t²U_φ = ∂s(s σ_sφ) + ∂z(s σ_φz) − m σ_φφ + σ_sφ + s f_φ
    s ρ ∂t²U_z = ∂s(s σ_sz) + ∂z(s σ_zz) + m σ_φz + s f_z

Affine material fields (seven): ρs = sρ (frequency: ms = −ω² sρ), λs = sλ, μs = sμ, λ1 = λ, μ1 = μ, λi = λ/s,
μi = μ/s, with

    s σ_ss = (λs + 2μs) ∂s U_s + λs ∂z U_z + λ1 (U_s + m U_φ)
    s σ_zz = λs ∂s U_s + (λs + 2μs) ∂z U_z + λ1 (U_s + m U_φ)
    s σ_sz = μs (∂z U_s + ∂s U_z)
    s σ_sφ = μs ∂s U_φ − μ1 (m U_s + U_φ)
    s σ_φz = μs ∂z U_φ − μ1 m U_z
      σ_φφ = λ1 (∂s U_s + ∂z U_z) + (λi + 2μi)(U_s + m U_φ)
      σ_sφ = μ1 ∂s U_φ − μi (m U_s + U_φ)
      σ_φz = μ1 ∂z U_φ − μi m U_z

Axis s = 0: m = 0: U_s = U_φ = 0; m = 1: U_z = 0, U_s + U_φ = 0; m ≥ 2: U_s = U_φ = U_z = 0.
Sources on the axis: single force F_z → m = 0, F_x → m = 1; moment tensor M_zz, M_xx + M_yy → m = 0;
M_xz, M_yz → m = 1; M_xx − M_yy, M_xy → m = 2 (source term M : ε(w)*, the stiffness strain operator).
Outer core: s ρ/κ ∂t²χ − ∂s(s ρ ∂s χ) − ∂z(s ρ ∂z χ) + m² ρ/s χ = 0 (u_f = ∇χ), coupled through ghostBoundaries
with the weight s in the line integrals.

## Entries (separate, selectable; Nobu's rule)

`2p5Dspherical{Elastic,Anelastic,Viscoelastic}{Time,Freq}{SingleForce,MomentTensor}_m{0,1,2}`
(single force: m ≤ 1; anelastic = frequency only, complex λ, μ from Q(r); viscoelastic = time only, memory stresses
of standard linear solids, DRAFT: the memory evolution residuals are not appended yet), and
`2p5DsphericalAcousticTime_m{m}`. Couplings: solid alone / solid + fluid / solid + fluid + air
(`flexOPT.famousCouplingSets()`, src/motorsOPT/famousBoundaryConditions.jl).

## Status (20 Dec 2026)

* All entries load (`check_entries.jl`); OPT3 recipe of `2p5DsphericalElasticTimeSingleForce_m1` generated (26 s).
* Bug caught on the way: two closures `acc` defined in an if/else are both hoisted in Julia (the second wins), so the
  time entry first came out without ∂t²; replaced by one ternary.
* Next: half-disk (s, z) grid with the axis rows of each m, surface / CMB / ICB cut (ghostBoundaries, u–χ), PREM at
  T ≈ 30 s in frequency and time; compare with the existing DSM-TI / TISH-TIPSV results of dev/spherical1Delastic
  (no DSM recomputation). Then the viscoelastic time entry.

## First frequency-domain results (20 Dec 2026), `freq_vs_1D.jl`

m = 0, vertical point force on the axis at 590 km depth, PREM (Voigt-isotropic, no ocean in planet1D's PREM),
surface u_r at 10°, 20°, …, 180°, against the existing 1-D spectra of dev/spherical1Delastic (p5, DSMconv h = 5 km,
PREM TI, same complex ω, DSM units: force 1 = 1e15 N, displacement in km). Raw values, nothing fitted.
Operators: stiffness and mass built apart (cutCellRows takes real materials), A(ω) = K − ω̃² M, so one build serves
all frequencies.

| dx | scheme | T = 100 s | T = 50 s | T = 30 s |
|---|---|---|---|---|
| 50 km | OPT3 | phase +9° (10°) … +40° (80°) | | |
| 25 km | OPT3 | phase +3° … +19° | | |
| 50 km | OPT5 | phase +3° … +11° | | |
| 25 km | OPT5 | rel. L2 0.076 | 0.084 | 0.43 (3.8 points per crustal S wavelength) |

The long-period floor (~8 %) is probably the model difference (Voigt-isotropic vs TI in the upper 220 km) — to check
with the TI moduli.

### Seismograms, `freq_sweep.jl` (dx 25 km, OPT5, 83 frequencies f ≤ 0.025 Hz, ~20 s each after a 95 s build)

Same inverse transform and taper as shTimeSeries (dev/spherical1Delastic), on the same band for both codes;
outputs/sweep_m0_fz_dx25_pts5_k82.png (raw u_r, one scale). Waveforms overlay at all 18 stations; relative L2
over 0–2500 s: 0.21 overall, 0.10 at 10° growing to 0.36–0.43 at 90–100° (and again towards 180°): a small
phase drift with distance, as expected from the Voigt-isotropic upper mantle against PREM's TI. Next: a TI 2.5-D
entry (A, C, F, L, N) to remove the model difference, then the time domain.

## Radial TI entry (20 Dec 2026)

`2p5DsphericalAnisoElastic{Time,Freq}SingleForce_m{0,1,2}` (lib/spherical25DEquations.jl): any tensor with the
meridian plane as mirror (13 constants in (s, z, φ)), 19 affine stiffness fields (s C, C, C/s weightings, header
of the entry). `tiTensor25D(A, C, F, L, N, θ)` rotates PREM's radial TI into (s, z, φ); checks: isotropic input →
isotropic tensor at any θ; θ = 0 → C_zz = C, C_ss = A, C_sz,sz = L, C_sφ,sφ = N, C_ss,φφ = A − 2N.
`build25D(m; aniso = true)`. Traction ghosts: PREM just inside the solid at the foot (crust, lowermost mantle,
inner core: isotropic in PREM).

| run (m = 0, u_r, 18 stations, rel. L2 vs DSMconv h = 5 km) | 100 s | 50 s | 30 s |
|---|---|---|---|
| Voigt-isotropic, OPT5, dx 25 km | 0.076 | 0.084 | 0.43 |
| TI, OPT5, dx 25 km | 0.053 | 0.063 | |
| TI, OPT5, dx 12.5 km | | 0.050 | 0.073 |
| 1-D OPT5 vs DSMconv (the reference's own spread) | 0.0015 | 0.0054 | 0.012 |

## Cut solid discontinuities (welded ghosts), in progress — lib/spherical25DLayered.jl

Nobu (19 Dec, "B + C"): each side its own equation and materials, the true condition with the normals, also
inside the rock. `build25DLayered(m; cuts = [5701e3, 5971e3, 6151e3])`: one field and one operator per layer
(PREM of the layer at the radius clamped into it), joint ghost fits p_A, p_B constrained at the foot point by
u_A = u_B and σ_A·n = σ_B·n (exact normal, own tensors, hoop terms); `testSide = :continuous`: across a welded
interface a row is the plain hat of its node, assigned to the node's owner (the transposed test leaves
∮ σ·n (w_A − w_B): 32 % instead of 13 % at dx 50). Checks (lame_check.jl): static Lamé field and rigid translation:
interior rows 1e-16, rows within 2 cells of the welded interface 1e-4 — the same level as the free-surface and CMB
rows (cut-cell rows themselves); mass Σ M·1 = ∫ s ρ̃ to 1e-5, with or without a jump.

| dx 25 km, TI, OPT5 (rel. L2) | 100 s | 50 s |
|---|---|---|
| layered, no cut | 0.057 | 0.058 |
| cut 220 only | 0.066 | 0.078 |
| cuts 670, 400, 220 | 0.069 | 0.128 (systematic phase lag −4 … −27°) |
| cuts, ghost fit q = 3, r = 3 | | 0.099 |

Open: the welded cuts are consistent statically but lag dynamically; convergence (dx 12.5) running.

### Diagnostics of the remaining ~5 % (20 Dec 2026)

* 1-D reference: 1-D OPT5 vs DSMconv 0.15 % (100 s), 0.5 % (50 s), 1.2 % (30 s) — not the reference.
* True fluid–solid ghost conditions (σ·n = −ω̃²χ n read from the fluid, ∂χ/∂n = ρ̃ u·n read from the solid;
  `build25D(…; trueBC = true)`, ghostMap25DTrue / ghostMapScalarTrue): 5.3 / 6.2 % instead of 5.3 / 6.3 % — not
  the core boundaries.
* Source and scaling: Σ b_z = F/(2π ρ0 v0² dx²) to 1e-6, mass rows Σ M = s ρ̃ to 2e-5, result invariant under
  (ρ0, v0) → (3000, 6000).
* At 100 s (layered, no cut, TI): phases within ±2° of the 1-D at every station at dx 12.5, but |u_r| too large by
  a nearly uniform factor: median 1.022 (dx 50), 1.058 (dx 25), 1.075 (dx 12.5) — the 2.5-D converges (Cauchy
  differences 4.3 % then 2.6 %) to something ~8–10 % above the 1-D amplitude. Open: a uniform amplitude factor
  (source on the axis in the Petrov–Galerkin rows of the parity extension? near-surface crust, 1–2 cells?).
* Welded cuts (670, 400, 220): first-order convergence, 50 s: 12.8 % (dx 25) → 6.7 % (dx 12.5); still above the
  uncut 5.0 % at dx 12.5.

### Nitsche for the welded cuts — terms proposed (to be read by Nobu before any code)

Why: the joint ghost fit (u and σ·n continuous at the foot) is exact in statics but gives first-order dynamics,
because the continuity is imposed only pointwise at the feet of the ghost nodes, while the cut rows integrate
∮ σ·n w over Γ with the test side of each layer. Nitsche imposes the same conditions weakly on Γ, consistently
with the volume integrals, and is symmetric.

Each layer r keeps its own field u_r and its own cut operator (natural condition on Γ, i.e. the ghosts are fitted
with the traction-free constraint as at the free surface, NO joint fit). On Γ = ∂Ω_A ∩ ∂Ω_B, n from A to B,
[w] = w_A − w_B, {σ(u)·n} = κ_A σ_A(u_A)·n + κ_B σ_B(u_B)·n (κ_A + κ_B = 1; Hansbo weights κ_r ∝ cut area of
Ω_r in the cell, or κ_r ∝ 1/μ_r for strong contrasts). The 2.5-D bilinear form (everything with the s weight):

    a(u, w) = Σ_r ∫_{Ω_r} σ_r(u_r) : ε(w_r) s dA
            − ∫_Γ {σ(u)·n} · [w] s dΓ                (consistency: restores the traction on Γ)
            − ∫_Γ {σ(w)·n} · [u] s dΓ                (symmetry: adjoint consistency, keeps K symmetric)
            + (γ / h) ∫_Γ μ̄ [u] · [w] s dΓ           (penalty, γ ≈ 10–50 for q = 2, μ̄ = max μ_r)
    m(u, w) = Σ_r ∫_{Ω_r} ρ_r u_r · w_r s dA          (unchanged)

σ_r(u)·n includes the hoop terms of the 2.5-D strain (u_s/s, i m u_φ/s, …) exactly as in traction25D. Quadrature:
circleQuadrature on Γ (the interfaces are circles here; the StagYY interface of paulInterfaces.jl gives curvePoint
and the normal for Paul), the traces u_r(x_q) and σ_r(u_r)(x_q) from the own-side LS polynomial of each layer
(the same hat rows as interfaceHatMatrix for the u–χ coupling). Small cut cells: ghost penalty
j(u, w) = Σ_F γ_g h^{2k+1} ∫_F [∂^k_n u][∂^k_n w] on faces of cut cells (k = 1..q) if the condition number blows up.

What changes w.r.t. the present code: (1) layer ghosts fitted traction-free on Γ instead of jointly; (2) the test
side transposed per layer (no continuous test map needed any more — continuity of the test function is weakly
imposed too); (3) three new Γ blocks between layers A and B, real, frequency independent → added to K only.
Expected: consistent in the dynamics, so the order should be that of the volume operators (q + 1 = 3 at best);
the statics checks (lame_check.jl) must still give 1e-16 in the interior and the cut-row level on Γ.

### The amplitude floor is the point force on the axis (20 Dec 2026, 100 s, TI, no cut)

Median |u_r(2.5-D) / u_r(1-D)| over the 18 stations (phases within ±0.5° in every case):

| source | dx 50 | dx 25 | dx 12.5 |
|---|---|---|---|
| point, even on s′ = ±½ through R_force (first version) | 1.022 | 1.058 | 1.075 |
| point, odd (SPH25_ODDSRC=1) | | 0.853 | |
| point, direct φ_i(x_s), no R_force (SPH25_ODDSRC=2) | | 1.069 | |
| Gaussian σ = 0.7 cell (17.5 km) | | 0.978 (L2 3.4 %) | |
| Gaussian σ = 25 km | | 0.948 | 0.965 (L2 4.0 %) |
| Gaussian σ = 50 km | | 0.886 | (running) |

The far field of a Gaussian of width σ is the point-force field × exp(−k²σ²/2): for σ = 25 km at 100 s about
0.99 (P) and 0.96 (S) — so the Gaussian runs say the 2.5-D amplitude is right to ~2 %, and their difference
dx 25 → dx 12.5 shrinks. The point force sits at s′ = ±½ whatever dx, where the rows carry 1/s ~ 1/h terms: the
error of the point-force response is scale-invariant, O(1) and does not go away with h (it grows towards ~1.09).
Consequence: a 2.5-D source must have a physical width (a few cells at the finest dx), and the 1-D reference must
be filtered by the same Gaussian for a sharp comparison (per-l factor exp(−l(l+1)σ²/2r_s²) plus the radial
smoothing of X(r)); `forceRHS25DGauss(sys, F, rs; σ)`, SPH25_GAUSS = σ in cells.

### Nitsche prototype — first results (20 Dec 2026, TI, cuts 670/400/220, relative L2 vs 1-D)

`build25DLayered(…; weld = :nitsche, γN)` (SPH25_WELD=nitsche, SPH25_GAMMA): ghosts on a welded side = plain LS
extension, transposed test side, symmetric Nitsche terms (nitscheBlocks25D). v1 = all traces from the own-side LS
polynomials; v2 (default, SPH25_NITSCHE_HAT=1) = test traces [w] by bilinear hats of the extended test field.
Statics (lame_check.jl, SPH25_WELD=nitsche): Lamé and translation exact to the cut-row level (1e-13 interior,
1e-5 near Γ, mass 1e-5).

| dx 50 | 100 s | 50 s |
|---|---|---|
| joint fit, continuous test (reference) | 0.132 | |
| Nitsche v1, γ 20 / 60 | 0.318 / 0.418 | |
| Nitsche v2, γ 5 / 20 / 100 | 0.208 / 0.241 / 0.307 | 1.00 / – / 0.83 |

The error GROWS with γ: the jump [u] the penalty sees is not small, i.e. the traces of the two layers are not
consistent with what the OPT cut rows integrate (their implicit test functions are not the hats, so
−∫{σn}[w] does not cancel the boundary term they leave out). Not usable as is; what it would need: Nitsche terms
built from the same row weights as the cut rows (the boundary moment of the recipe), not from separate traces.

## Long period (≤ 30 s), frequency and time (20 Dec 2026, Nobu's request of 20 Dec 03:59)
* Time domain (`time_vs_1D.jl`): the frequency operators marched in scaled time, [MS −CE; 0 MF] ẍ + [KS 0; CF KF] x
  = b g(t), central differences, mass LU once, dt = 0.9 · 2/√λmax(M⁻¹K) (power iteration). Source: vertical force at
  590 km, Gaussian of σ = 1 cell, g(t) = exp(−((t − 60)/15)²); reference: 1-D DSMconv (elastic) spectra × G(ω) at the
  same complex ω, same inverse transform. dx 25 km, TI, band 5: dt 1.10 s, 2277 steps, 5 min; relative L2 over the 18
  stations 0.19 (10°: 0.17, 20°: 0.10 … 180°: 0.33); waveforms overlay (outputs/time_m0_dx25.0_G1.0_B5.0_tau15.0_T2500.0.png).
* Frequency sweep to 30 s (`freq_sweep.jl`, SPH25_KMAX=109, Gaussian σ = 1 cell, band 5, TI): dx 25: 0.29 (flat
  spectrum to 30 s: ~4–5 points per crustal S wavelength). dx 12.5 (σ = 2 cells) running, frequency and time.
* Next: viscoelastic time march with memory forces (M ü + K_U u − Σ r_l = f, τ_l ṙ_l + r_l = K_l u, K_l built with
  δM_l(Q(r))), against the 1-D DSM+Q (dev/spherical1Delastic p6).

## Viscoelastic benchmark: 1-D flexOPT freq / 2.5-D freq / 2.5-D time, the same Q(r) (20 Dec 2026)
* `lib/spherical25DSystem.jl`: `build25D(...; anelastic = true)` adds KQ, the operator of the 1/Q-weighted moduli
  (tipsv split: κ-parts A−4N/3, C−4N/3, F+2N/3 with Qκ; μ-parts 4N/3, 4N/3, −2N/3, L, N with Qμ), so that
  K(ω) = K + g(ω) KQ; `anomaly = (r, θ) -> (δvp, δvs, δρ)` (isotropic path) for laterally varying models turned
  about the axis (Paul 2.5-D).
* `visco_vs_1D.jl`: SPH25_VMODE = time (5 SLS, τ 2.7–159 s, fitted to a(ω) = (2/π) ln(ω/2π) + i on 1 mHz–0.06 Hz,
  max misfit 0.087 for |a| ≤ 4.5; memory vectors q_l with τ_l q̇_l + q_l = KQ x, Crank–Nicolson; one extra matvec
  per step) | freqDSM (g = a(ω), as the 1-D code) | freqSLS (g = SLS modulus at the complex ω).
* `ref1D_fzQ.jl`: 1-D f_z spectra elastic + anelastic from the cached p6 systems (DSMconv_ref h 5 km, or
  SPH25_1DKEY=OPT5: flexOPT 1-D OPT5 h 10 km). ω_I tlen = ln 10⁴ (p5 used half that ω_I).
* `compare3_visco.jl`, dx 25 km, τ = 15 s, relative L2 (18 stations): 2.5-D time vs 2.5-D freq 0.022 (t ≤ 1500 s) /
  0.049 (t ≤ 2500 s); 1-D flexOPT vs DSM+Q 0.003 / 0.006; 2.5-D vs 1-D 0.13–0.14 / 0.40–0.47. Per frequency the
  2.5-D/1-D error is the same with and without Q (< 2 % at 1–5 mHz, 20 % at 0.02 Hz, 48 % at 0.03 Hz: dx 25), and
  the late-time part is a slow drift from the lowest bins (0–0.6 mHz, ~10 %) amplified by exp(ω_I t).
* Running: τ = 30 s source (T ≈ 30 s), freqSLS, dx 12.5.
* τ = 30 s (T ≈ 30 s), dx 25, t ≤ 1500 s: 2.5-D time vs 2.5-D freq 0.005; 2.5-D vs 1-D flexOPT 0.053; 1-D flexOPT vs
  DSM+Q 0.001. freqSLS vs freqDSM 0.005 (the SLS fit); time vs freqSLS 0.022 at τ = 15 s (time step), 0.005 at
  τ = 30 s. Over 2500 s the 2.5-D/1-D gap is ~0.46 at τ = 30 s: the late very-long-period drift (bins < 0.6 mHz, also
  in the elastic runs) — open point (u–χ core at ω → 0? static part of the Gaussian source?).
* Moment tensor (`momentRHS25D`, m = 0, 1, 2; `mt_vs_1D.jl`, `ref1D_mt.jl`): 45° thrust at 590 km on the pole,
  m = 0 + m = 2 summed on φ = 0, vs 1-D DSM: phases and polarities of u_r and u_θ right at every distance; rel. L2
  0.34 (t ≤ 1500 s, τ = 15 s, dx 25). The m = 2 single-force entries are now registered (operator only).
* Running: dx 12.5 (σ = 2 cells), τ = 30 s: time viscoelastic, then freqDSM up to k = 82 (0.025 Hz).
* 20 Dec 2026: the symbolic `…ViscoelasticTime…` entries now carry the memory variables as validated: fields
  (U_s, U_φ, U_z, Q_s, Q_φ, Q_z); momentum residual − y_l Q (unrelaxed moduli λs…μi = K + (c1 + Σy) KQ); memory
  residual τ_l ∂t Q + Q − KQ u with the 1/Q-weighted moduli λQs…μQi (one mechanism, L copies for L mechanisms).
  check_entries.jl prints them. Not in src/ (famousEquations.jl): waiting for Nobu's written answer.

## 20 Dec 2026 — 2.5-D entries moved into src/motorsOPT/famousEquations.jl (N. Fuji, 17:01Z: "Oui 2.5D pour ces combinaisons dans src ; puis même 2.5D cartésien acoustique élastique anélastique viscoélastique aussi mais pas besoin de calculer")
* Backup `/tmp/famousEquations.jl.bak_20261220_pre25D`. Appended under a "2.5-D" banner after the ménage sections:
  33 spherical entries (`eq_2p5Dspherical…_m0/1/2`: elastic / anelastic / viscoelastic, single force / moment tensor,
  acoustic, radial-TI aniso; helpers `_sigma25D`, `spherical25DEntry`, `spherical25DAcousticEntry`,
  `_sigma25DAniso`, `spherical25DAnisoEntry`) and 10 Cartesian entries (`eq_2p5Dcartesian…`, `cartesian25DEntry`,
  `cartesian25DAcousticEntry`, `cartesian25DNames`), each with a `# PDE:` line; memory terms use `∂t` of src.
  The Cartesian acoustic fields are named κ⁻¹, ρ⁻¹ (as the 2-D gallery). `tiTensor25D` (numeric helper) stays here.
* Checks (load only, no computation): 43/43 entries load; PDEs identical to the dev files (spherical m = 1 freq,
  Cartesian viscoelastic MT); k = 0 → U_y row is SH. The dev lib files stay (used by the 2.5-D systems); to retire
  once the runs call the src entries.

## 20 Dec 2026 — three methods in velocity (compare3_visco_vel.jl; N. Fuji card 18:52Z: Butterworth causal, one pass, 2–20 mHz)
Velocity: frequency side × i sin(ω_cΔt)/Δt (ω_c = ω − iω_I), time side (u^{n+1} − u^{n−1})/2Δt (saved every step);
Butterworth band-pass 2–20 mHz order 4, causal, the same for the four traces; dx 25, τ 30, t0 90. Relative L2:

| pair | t ≤ 1500 s | t ≤ 2500 s |
|---|---|---|
| 2.5-D time vs 2.5-D freq SLS | 0.008 | 0.017 |
| 2.5-D time vs 2.5-D freq DSM | 0.010 | 0.019 |
| 2.5-D freq vs 1-D flexOPT | 0.060 | 0.071 |
| 1-D flexOPT vs DSM+Q | 0.002 | 0.003 |

The late drift of the displacement plots is gone (it lived in the two lowest bins, < 0.6 mHz, amplified by exp(ω_I t)).
Figure: outputs/compare3_visco_vel_m0_dx25.0_G1.0_B5.0_L5_tau30.0.png, copied to the paper figs/compare3_visco_PREM_dx25_vel.png.
Open: freqDSM a(ω) at the complex ω and ω = 0 term (after CMAME); 2.5-D vs 1-D 6 % = dx 25 (dx 12.5 paused).

## 20 Dec 2026 — 12.5 s run prepared (N. Fuji 19:02Z: "jusqu'à 12,5 s pour voir des phases de noyaux"), NOT launched (CMAME timings)
* `run12p5.sh`: 1-D references to 0.15 Hz (flexOPT 1-D spherical OPT5, and DSM as control), 2.5-D viscoelastic
  march dx 6.25 km (≈ 4 M unknowns, est. ~8 h single-thread with the mass LU), SLS fitted on 1–150 mHz with 7
  mechanisms, source τ 12.5 s, t0 40 s; then compare3_visco_vel with Butterworth 2–80 mHz causal.
* New ENV (defaults keep the old files): SPH25_REF_FMAX (suffix _f…), SPH25_SLS_FMAX (suffix _sf…),
  SPH25_MASS = lu | jacobi (Jacobi sweeps on the mass, warm start, residual checked; to test at dx 50 first),
  SPH25_BW_F1/F2. 2.5-D frequency at 12.5 s: not planned (LU of 4 M per frequency); stays the 30 s control.
* Names: "flexOPT 1-D spherical" for our engine, "DSM (Tokyo)" only for the Tokyo code (grey control), in the
  compare3 scripts and legends. Backups of the four scripts: scratchpad bak125/.

## 20 Dec 2026 — final plan for the paper (N. Fuji 19:15Z), to launch after the CMAME timings
A) Benchmark at τ 30 s, dx 25 km, PREM Q, four methods (flexOPT 1-D spherical, 2.5-D freq, 2.5-D time visco,
   DSM (Tokyo) grey), velocity, Butterworth causal 2–20 mHz, THREE components (v_r, v_θ, v_φ), a station every 5°,
   larger amplitude (traces may touch/cross).
   Source: double couple, 30° thrust (dip 30°, rake 90°, strike along y): Mxx = −sin2δ, Mzz = +sin2δ, Mxz = −cos2δ,
   Myy = Myz = Mxy = 0 → cos-parity only (what momentRHS25D carries), m = 0, 1, 2 all excited. Profile at φ = 30°
   (cos mφ, sin mφ ≠ 0 for m = 1, 2 → v_φ ≠ 0). Needs: receivers every 5°, the three components stored, the
   m = 1, 2 marches and spectra, the 1-D MT references (both codes). Estimate ~1.5 h (marches ~35 min, 2.5-D
   freq ~45 min, 1-D ~10 min). Note: the 20 Dec thrust check (u_r, τ 15) gave L2 0.34 → to understand first (m = 2).
B) 12.5 s, 2.5-D time only, PREM and Paul sb11, both with PREM Q, same thrust source as the Paul runs (m = 0 + 2).
   dx 6.25 km: ~4 M unknowns, ~8 h (m = 0) and ~12 h (m = 2) per model single-thread → ~40 h CPU, ~20 h wall two
   at a time (64 GB). Alternative dx 8.3 km (~4.8 points per 40 km in OPT5): ~2.4× cheaper, ~9 h wall.

### 20 Dec 2026 — thrust check L2 0.34 understood (mt_diag_bands.jl, cached files, no new run)
m = 0 and m = 2 parts are both off by 0.34 (u_r), with the right shape (correlation 0.94–0.98, m = 2 sign right) but
too small. Per band (u_r, amplitude 2.5-D / 1-D): 2–6 mHz 0.99 (L2 0.02), 2–10 mHz 0.98 (0.055), 10–20 mHz 0.87
(0.19), 20–40 mHz 0.66 (0.50). This is the Gaussian source of σ = 1 cell = 25 km, far field × exp(−k²σ²/2)
(S at 20 mHz: kσ ≈ 0.7 → 0.78), not the moment tensor nor m = 2. The same σ = 25 km sits in the f_z benchmark
(G1.0): it probably explains most of the 6 % 2.5-D vs 1-D there too. Fix for figure A: σ = 0.5 cell (12.5 km at
dx 25 → ≥ 0.97 up to 20 mHz) with the Σ-normalisation, checked first on m = 0 (≈ 8 min march) after CMAME.
* B, PREM branch also checks the 2.5-D time march against flexOPT 1-D spherical (frequency) at 12.5 s (N. Fuji
  19:33Z): same thrust (m = 0 + 2), 1-D MT references to 0.15 Hz (ref1D_mt with fmax 0.15), σ = 0.5 cell (≈ 4 km at
  dx 8.3), velocity, Butterworth causal 2–80 mHz, three components.
* Geometry for B / PREM (prepared, not run): `ref1D_mt.jl` now takes SPH25_1DKEY=OPT5 (flexOPT 1-D spherical),
  SPH25_Q=1 (PREM Q), SPH25_REF_FMAX=0.15, SPH25_DTH=2 (paul25D stations θ = 0:2:180), SPH25_PHI=0, SPH25_SRCDEPTH=50
  (Paul's thrust at 50 km), SPH25_MT=thrust45 (Mrr = 1, Mθθ = −1 = momentRHS25D (−M0, 0, M0, 0, 0, 0)); it also
  stores u_φ. `surfaceU25D` returns u_φ as a third value (order-m amplitude × sin mφ). Figure A: SPH25_MT=thrust30,
  SPH25_DTH=5, SPH25_PHI=30.

## Figure A done (21 Dec 2026, about 4:30)

- Setup: PREM with PREM Q; 30° thrust at 590 km; point source passed through Γ_M (each moment component made exact separately, no net force); φ = 30°; three components, one station every 5°; dx 25 km; τ 30 s.
- Processing: velocity; same G(ω) for every method, no spectral window (G = 2e-10 at 0.05 Hz); causal Butterworth 2–20 mHz, order 4.
- Reference: flexOPT 1-D spherical (frequency). Each station and component is divided by the max of flexOPT 1-D (N. Fuji's explicit exception to the no-normalisation rule).
- Figure: `outputs/compare4_mt_thrust30_phi30_dx25_vel.png`, copied to Dropbox as `figs/compareA_thrust30_3comp.png`.

Relative L2 against flexOPT 1-D, raw traces, t ≤ 2500 s:

| Method | v_r | v_θ | v_φ |
|---|---|---|---|
| 2.5-D freq | 0.180 | 0.139 | 0.083 |
| 2.5-D time | 0.185 | 0.143 | 0.082 |
| DSM (Tokyo) | 0.046 | 0.034 | 0.004 |

- 2.5-D freq and 2.5-D time agree with each other. The gap to the 1-D comes from the point-source excess at low frequency (+6 % at 2–10 mHz, open question). Next check: dx 12.5 km.

## Where the 2.5-D / 1-D gap of figure A comes from (21 Dec 2026, post-processing only)

CORRECTED. A first version of this section blamed the core phases. It was wrong: its "early" window
(t < 330 s + 5.5 s/deg) ended before direct S at most distances, so it compared P with everything else.

`phase_windows.jl`: PREM ray times (590 km), window T + t0 - 45 s ... T + t0 + 100 s, 2.5-D freq against flexOPT 1-D,
stations 30-90 deg (L2 / amplitude ratio):

| phase | component | L2 | amplitude | touches the core |
|---|---|---|---|---|
| P | v_r | 0.030 | 1.013 | no |
| PcP | v_r | 0.058 | 1.029 | yes |
| S | v_theta | 0.101 | 0.913 | no |
| sS | v_phi | 0.081 | 0.942 | no |
| ScS | v_theta | 0.116 | 0.910 | yes |
| SKS | v_theta | 0.105 | 0.906 | yes |

- Direct S has the same deficit (about 9 %) as ScS and SKS, P is right to 1-3 %, median delays are below 0.3 s: the bulk
  of the gap is an S amplitude error that does not need the core. Suspect: the point moment source on the axis (P/S
  ratio), consistent with the point-force floor found above; not demonstrated yet.
- True fluid-solid ghosts (trueBC) had already been tested in frequency (vertical force, 100 / 50 s): no gain.
- Open for the core: PKP / PKIKP at 140-180 deg, L2 0.25, delay about -3 to -4 s (weak phases, windows overlap).
- Windows overlap (S / ScS beyond about 60 deg), so ScS there is not independent of S.

## The point moment source on the axis: cause and fix (21 Dec 2026)

Cause (`axis_adjoint.jl`, m = 0): the discrete adjoint field is exact (1.000) from the 3rd column on, but U_z is 9 % too
large on the first column (s = 1/2) at 5 and 10 mHz; the rows next to the axis are wrong by an O(1) factor. Every source
placed there inherits it, including the exact M:grad of the hat test functions (Mzz +7 to +13 %). m = 1, 2 not looked at
with the adjoint.

Fix: `momentRHS25DRegular` (lib/spherical25DSystem.jl): M:grad w at s = 0, exact limit of U/s, w = the regular
polynomial of order m (degree 7, exact parities) determined by the nodes s = 2.5 ... 6.5, z +- 5. Plane-wave test: error
<= 1 % at 20 mHz for S. No calibration on a seismogram, no R_force, no Gaussian. Condition: a smooth medium within about
7 cells of the source (590 km at dx 25: the 670 is 3 cells away, not treated; 50 km depth: NOT valid as it is).

`source_freq.jl`: 2.5-D against 1-D, L2 over the stations 30-150 deg, old source -> new source, dx 25 km:

| part | component | 4 mHz | 7 mHz | 10 mHz | 13 mHz |
|---|---|---|---|---|---|
| Mzz | u_r | 0.124 -> 0.049 | 0.122 -> 0.056 | 0.079 -> 0.022 | 0.067 -> 0.032 |
| Mxx = Myy | u_r | 0.013 -> 0.028 | 0.027 -> 0.015 | 0.056 -> 0.022 | 0.090 -> 0.049 |
| Mxz | u_r | 0.114 -> 0.028 | 0.280 -> 0.065 | 0.203 -> 0.061 | 0.317 -> 0.100 |
| Mxz | u_theta | 0.180 -> 0.032 | 0.207 -> 0.059 | 0.336 -> 0.113 | 0.470 -> 0.122 |
| Mxx = -Myy | u_r | 0.024 -> 0.026 | 0.043 -> 0.015 | 0.074 -> 0.033 | 0.112 -> 0.055 |

Remaining: +2 to +5 % at 4 mHz, and an amplitude loss growing with frequency (m = 0, 20 mHz: 0.90-0.99), which looks
like the grid at dx 25 (to check at dx 12.5). `visco_vs_1D.jl`: SPH25_PTSRC=regular (default, tag Greg) | dirac.

## Nitsche-OPT at the CMB and ICB, boundary moments (21 Dec 2026)

`build25D(...; core = :bm)` (SPH25_CORE=bm; default for the mt runs of visco_vs_1D.jl, tag `Gregbm`; `:hat` = old).
* sigma.n = -p n and u.n enter only through the Gamma terms the cut rows leave out: solid rows + w^2 oint s W chi n_s,
  fluid rows + oint s W u.n_s, with the value pieces of the fluid recipe and the moments of the same Gamma_h
  (dev/cutCells/boundaryMoments). No penalty.
* Both fields are continued across Gamma by a plain LS polynomial (degree 3, radius 4.5, band 5), no condition imposed.
  The free surface keeps its sigma.n = 0 ghosts.
* Check: oint s z p n_z = -1.720378e6 (boundary moments) against -1.720382e6 (circle quadrature).

L2 of u_r against flexOPT 1-D, m = 0, dx 25 km, regular source, `hat` / `bm`:

| part | 7 mHz | 10 mHz | 13 mHz | 16 mHz |
|---|---|---|---|---|
| Mzz | 0.056 / 0.056 | 0.022 / 0.023 | 0.032 / 0.032 | 0.039 / 0.037 |
| Mxx = Myy | 0.015 / 0.015 | 0.022 / 0.022 | 0.049 / 0.048 | 0.046 / 0.045 |

Correct, and no visible gain at these frequencies: the core boundaries were not the limiting error.
NOT done: m = 1, 2 in frequency; static exact test; long-time stability; phase windows of PKP / PKIKP.
The three time marches (m = 0, 1, 2, regular source + bm) are suspended since 11:10 (CMAME has the machine).

### What would change in src (list for N. Fuji, nothing touched)

| file | change |
|---|---|
| src/cutCells/ (new file boundaryMoments.jl) | `boundaryScheme`, `boundaryRows`, `boundaryMoments2D` moved from dev; the 3-D moments are in the CMAME thread's dev/cutCells/nitsche3D, to be merged with its author |
| src/cutCells/ghostBoundaries.jl | a plain LS continuation (no condition) beside `ghostMapElastic` / `ghostMapScalar`, with its own GhostFit (degree 3) |
| src/fluidSolid/fluidSolidCut.jl | coupling blocks from the boundary moments instead of `interfaceHatMatrix`; plain continuation at the interface |
| src/flexOPT.jl | include and export |

Before that: stability test, static exact test, and the solid-solid case (flux + penalty terms), not settled in 2.5-D.

### Compared with Nissen-Meyer, Fournier & Dahlen (GJI 2007, 168, 1067; 2008, 174, 873), 21 Dec 2026

By hand, no run. P = the regular axis coefficient (U_s = s P for m = 0, 2; U_s = -U_phi = P for m = 1).

| m | 2007, eqs 5-7, right-hand side | `_regularMomentWeights` x 1/(2 pi) | |
|---|---|---|---|
| 0 | (1/2pi) [Mzz dz wz + (Mxx+Myy)/2 * 2 ds ws] | (1/2pi) [Mzz dz wz + (Mxx+Myy) P] | same |
| 1 | (1/pi) Mxz [ds wz + dz w+] | (1/2pi) 2 Mxz [ds wz + dz P] | same |
| 2 | (1/pi) (Mxx-Myy)/2 * 2 ds w+ | (1/2pi) 2 (Mxx-Myy) P | same |

(their w_phi has the sign opposite to our U_phi). Axis conditions (eq. 4) = our parities.
Differences: they have nodes ON the axis (Gauss-Lobatto-Jacobi, weight s) and essential conditions there, so grad w is
the derivative of the axial element's own polynomial. Our nodes start at s = 1/2 and our first two columns are wrong, so
w is a degree-7 fit on s = 2.5-6.5 cells, |z| <= 5. Their source is also spread over its element (sect. 4.2, fig. 2);
ours is wider. They find the field good from about two elements away (sect. 5.2).

Fluid-solid (2008, eqs 8-12): same potential u = grad(chi)/rho, same two material-independent boundary integrals, same
signs as CE and CF at the CMB and the ICB. Their mesh follows the boundary; ours cuts it.

Their L2 against normal modes is 0.5-1 % (100 s, solid homogeneous-type test of 2007, other settings than ours): not
comparable one to one with ours (2-10 %), but a target.

Ideas, NOT tested: (a) source near a boundary (B, 50 km): keep the fit inside the layer of the source (one-sided in z),
as their elements do; (b) repair the first two columns (axis nodes or the s-weighted moments), which would also allow a
compact source and help where waves refocus on the axis (antipode).

The older source (`momentRHS25DPoint`: Msz = Mxz, Mphiz = -Mxz; m = 2: Mss = D, Mphiphi = -D, Msphi = -D,
D = (Mxx-Myy)/2) also reduces by hand to eqs 6-7: the components and factors were right, only its place on the first
columns was wrong.

**Proposal for the axis rows (theory: N. Fuji; hypothesis, NOT tested).** Our rows integrate the test function W_i with the
SIGNED weight s over the extended plane. Folded onto s > 0 this is the weight s with the test function
W_i(s) - W_i(-s), for every field. That vanishes on the axis, whereas U_z (m = 0) and U_+ (m = 1) must not: the operator
stays consistent for smooth fields, but its test space, hence its adjoint and any source paired with it, is wrong in
the first columns, by an amount that does not depend on dx. This matches axis_adjoint.jl. The counterpart of their
s-weighted quadrature would be
1. integrate on s > 0 only (weight s), the axis as a straight cut boundary: half-cell moments, zero flux on it;
2. fold the test function with the parity of its own field: W_i(s) + p W_i(-s), p = parity of the field
   (m = 0: U_s odd, U_z even; m = 2: U_s, U_phi odd, U_z even);
3. m = 1: rows for U_+- = (U_s +- U_phi)/2, only U_+ non-zero on the axis; else the 1/s terms do not cancel;
4. 1/s terms: moments of W/s and W/s^2 against the polynomials, not 1/s interpolated as a material.
Then M:grad w could be taken on the nearest nodes as in 2007. Test: m = 0 adjoint = 1.000 from the first column.

### Prototype of the axis rows, `axis = :fold` (written 21 Dec 2026, NOT RUN: not even loaded)

N. Fuji, 21 Dec 2026: "Oui, prototype dans dev/". Code `lib/axisRows.jl`, `build25D(...; axis = :fold, axisTrial = :row|:cell)`
(TI, `core = :bm` only; the default stays `:signed`). Draft note: `axisRows_note.tex`. While writing: a second error in the
same two columns, the recipe interpolates lambda/s, mu/s across their pole (rows s = 1/2, 3/2); the prototype treats both.
Correction to the proposal above: the signed weight tests with W(s) - p W(-s), p the parity of the field. It is wrong for
the odd fields too (non-zero on the axis), not only for U_z (m = 0) and U_+ (m = 1).

Order of the tests, after CMAME, nice 19:
1. `axis_rows_check.jl` (small block): sign and scale against the recipe, rigid motions in K and in its transpose;
2. `SPH25_CORE=bm SPH25_AXIS=fold axis_adjoint.jl`, m = 0: adjoint 1.000 on the first column? (:row, :cell);
3. `SPH25_CORE=bm SPH25_AXIS=fold source_freq.jl`, m = 0, 1, 2: sources regular / near / hat against flexOPT 1-D;
4. largest eigenvalue and a long march; then figure A once.

**The mirror (N. Fuji, 21 Dec 2026).** His suggestion: a source some points inside is not good either, but the symmetry
allows a mirror about the axis (he is still thinking about it). The fields already have one (parity copies); the weight s
(should be |s|) and the 1/s moduli do not. Idea 1 = `axis = :fold` above. Idea 2, not written, closer to OPT because the
recipe's Taylor inversion is kept: near the axis use smooth even unknowns,
m = 0: U_s = s a, U_z = c; m = 1: U_+ = a, U_- = s^2 b, U_z = s c; m = 2: U_+ = s a, U_- = s^3 b, U_z = s^2 c.
The 1/s terms disappear (positive powers of s only), the weight |s| needs the axis cell integrated in two halves, and the source
has no s-derivative left (m = 0: Mzz dz c + (Mxx+Myy) a at s = 0). Plan proposed to him: test idea 1 first, then idea 2.

`axis = :mirror` written the same day (`lib/axisMirror.jl`, `momentRHS25DMirror`; NOT RUN): idea 2 with the recipe's Taylor
inversion for the rows s = 1/2, 3/2. The powers of s are in the moments, not in the interpolated moduli (m = 2 reaches |s| s^6).
Same tests as `:fold`, side by side: `axis_rows_check.jl` prints both; then SPH25_AXIS=mirror in axis_adjoint.jl,
source_freq.jl, visco_vs_1D.jl (SPH25_PTSRC=mirror).

### Axis tests, 22 Dec 2026 (night)

`axis_rows_check.jl`: the axis assembler with a plain expansion reproduces the recipe rows on s = 8.5 to 6 digits
(m = 0, 1, 2; stiffness and mass). Rigid motions: K u = 0 to round-off for all variants; wᵀK at 1e-3 (m = 0) to 3e-2 (m = 1)
on the first columns for ALL variants, the present signed rows included: not discriminating.
`source_freq.jl`, m = 0, dx 25, L2 of u_r against flexOPT 1-D at 7 / 10 / 13 mHz:

| source | signed (present) | fold | mirror |
|---|---|---|---|
| Mzz regular | 0.056 / 0.022 / 0.031 | 0.078 / 0.042 / 0.044 | 0.056 / 0.022 / 0.031 |
| Mzz on the axis | - | near 0.125 / 0.084 / 0.074, hat 0.123 / 0.084 / 0.053 | 0.032 / 0.025 / 0.038 |
| Mh regular | 0.015 / 0.022 / 0.048 | 0.013 / 0.028 / 0.054 | 0.015 / 0.039 / 0.063 |
| Mh on the axis | - | near 0.42-0.59, hat 0.35-0.50 | 0.28 / 0.19 / 0.22 (amp 1.27 / 1.16 / 1.16) |

Fold: worse, dropped. Mirror: Mzz on the axis good, Mh (through U_s/s = a + b) 15-27 % too strong; not understood yet
(bug or method). Next diagnosis: SPH25_CORE=bm SPH25_AXIS=mirror axis_adjoint.jl, m = 0 (35 min build).
Decision for the night (to be confirmed by N. Fuji): figure A and B with the signed operator and the regular source.
Builds: fold 1355 s, mirror 2032 s (single thread, nice 19), 8-14 GB each.

Nitsche-OPT at the CMB / ICB (`core = :bm`), regular source, dx 25, L2 against flexOPT 1-D (u_r / u_θ / u_φ), 22 Dec 2026:
m = 1 (Mxz) 4 mHz 0.029 / 0.031 / 0.036, 7: 0.064 / 0.056 / 0.029, 10: 0.059 / 0.108 / 0.025, 13: 0.102 / 0.115 / 0.045;
m = 2 (Md) 4: 0.026 / 0.023 / 0.035, 7: 0.015 / 0.031 / 0.015, 10: 0.033 / 0.033 / 0.030, 13: 0.055 / 0.078 / 0.039.
Same as the hat coupling within 0.005 (m = 0 likewise): correct, no gain at these frequencies. Figure A redone with it:
`runA2.sh` (tag Gregbm), the time march doubling as the stability test (2500 s).

Figure A redone (time part, 22 Dec 2026, `runA2.sh`, tag Gregbm): L2 against flexOPT 1-D, t ≤ 2500 s, all stations,
raw v_r / v_θ / v_φ 0.101 / 0.082 / 0.058 (old Gpt 0.185 / 0.143 / 0.082); per-station normalised 0.107 / 0.121 / 0.081
(old 0.195 / 0.191 / 0.181). Marches stable over 2500 s; with Nitsche λmax 47.5 (16.7 before), dt 0.653 s.
compare3_mt.jl fix: the derivative and the filter use the stored sample spacing (the march stores every 2nd step).
SPH25_OUT sets the figure folder (Documents seems iCloud-synced: a PNG save into outputs/ timed out).

### Solid–solid jumps in the mt runs (22 Dec 2026, N. Fuji: "il y a quand même des discontinuités dans le manteau et Moho")
* build25D (figure A): Moho, 220, 400, 670 neither cut nor smoothed on purpose: each node takes PREM at its radius
  (0.5 km table, "below"), the OPT5 recipe interpolates the moduli over its 5 points → each jump smeared over ±2 nodes
  (±50 km at dx 25); the crust (24.4 km) is at most one row of nodes.
* Phase windows of figure A, time part (phase_windows.jl, Gregbm): P / S at 5–30° 3.5–5 %, lags −0.2…−0.4 s; worst
  windows SH: SS 91–140° 12 % (amp 0.90), S 31–90° v_φ 8.6 % (amp 0.94), ScS v_φ 5–30° 14 % (overlaps S).
* build25DLayered(…; weld = :bm, anelastic = true): KQ per layer (tipsv split as build25D) and the Γ consistency term
  of the 1/Q moduli (γ = 0 on KQ); layerView25D / sourceView25D / topView25D for momentRHS25DRegular and
  surfaceU25D. visco_vs_1D.jl: SPH25_CUTDEPTHS="24.4,220,400,670" (CMB/ICB of the layered builder: hat). Smoke test
  dx 100, m = 0 and 2: builds (1 h single thread, < 7 GB), sizes consistent. Not yet run against the 1-D.
* Cost: the bm CMB/ICB coupling makes the frequency LU 3–5× more expensive per frequency than hat (fill-in);
  the figure A frequency part therefore uses hat (runA3.sh, k ≤ 82).

## Figure B, PREM branch: status and restart (23 Dec 2026)

- flexOPT 1-D reference for B done: `data/dev/spherical25D_dec2026/ref1D_mt_d200_thrust30_OPT5h2.5_Q_f0.15_dth5.0_phi30.0.jld2`
  (OPT5, h 2.5 km, PREM + Q, thrust30 at 200 km, 492 frequencies to 0.15 Hz, θ = 5:5:180, φ = 30°). Built with
  `SPH_SOLVER=banded` (17 min); LU would take ~22.6 h. LU vs banded on 3 frequencies: relative gap 2e-12.
- Recipe fix: `src/motorsOPT/makeOPTrecette.jl` l. 294–311 (N. Fuji's OK, 23 Dec): mixed affine/symbolic weak forms
  are made symbolic before the sum. Checked: 1-D SH/PSV/fluid OPT5 = forced symbolic (0 difference); 2D FreqIsoHetero
  OPT3 and 2.5-D m = 2 OPT5 bit-identical to the previous src.
- B PREM: `runB_prem.sh` (dx 8.3, regular source at 200 km, bm core, τ 7.5 s, SLS to 0.15 Hz, m = 0, 1, 2 serially).
  First try: m = 0 died at 16:08 in macOS libmalloc ("BUG IN LIBMALLOC: err == VM_RECLAIM_SUCCESS", xzone deferred
  reclaim, Julia GC at ~15 GB); the script now exports `MallocDeferredReclaim=0 MallocSecureAllocator=0`.
- No checkpoint: the operator is rebuilt every run (only recipes are cached) and the march state is not saved; each
  order's result is saved at its end (`data/dev/spherical25D_dec2026/visco_time_mt*_m<m>_dx8.3_Gregbm_*.jld2`), and
  orders already saved are skipped on restart. After a reboot, from the repository root:

      nohup zsh dev/spherical25D_dec2026/runB_prem.sh > ~/flexOPT_backups_20261223/runB_prem.log 2>&1 &

  then `compare3_mt.jl` with `SPH25_ATAG`/`SPH25_FTAG` set to the dx 8.3 tag and `SPH25_REFFILE` above (figure B).
- Backups of /tmp (bak files, scratchpad with figs/ and bak125/): `~/flexOPT_backups_20261223/`.

## Figure B, PREM branch: m = 2 at dx 8.3 (29 Dec 2026)

- m = 0 (alloc2 setting, peak 47.9 GB) and m = 1 (peak 32.9 GB) done. m = 2 crashes in macOS libmalloc (xzm,
  "Illegal instruction: 4"): three times in one process, then again with the build / march split
  (`runB_prem_stages.sh`, `SPH25_STAGE=build|march`, `SPH25_STAGES=march` to march alone): the march read the saved
  system (`…_m2_dx8.3_…_sys.jld2`, 13.4 GB, kept) and died right after the mass LU, peak 42 GiB (guard at 52 GB).
  The crashed process hangs at 0 % CPU and needs kill -9 (hence the earlier exit 137).
- The build-stage read-back check used `isequal` on sparse matrices (generic method, visits every entry: 9 h 30
  without end); replaced by `sameData` (colptr / rowval / nzval compared directly).
- Next (coordination, 29 Dec): march alone with Julia 1.13 (separate clone), same settings; if it crashes too,
  no dx 10 km without asking.
- Draft figure: `compareB_prem.jl` with `SPH25_MLIST="0 1"` → `outputs/compareB_PREM_draft_m01.png` (title says
  m = 2 missing), copied to Dropbox `figs/`. L2 vs flexOPT 1-D, t ≤ 2500 s, raw: v_r 0.44, v_θ 0.37, v_φ 0.94.
- Per order (29 Dec, coordination: frequency vs time, like with like): `ref1D_fine.jl` with `SPH25_MT=orders` splits the
  thrust by order (m0: Mrr, (Mθθ+Mφφ)/2; m1: Mrθ; m2: (Mθθ−Mφφ)/2), written with `order = :upper` (pointSource reads
  diagonal first by default since 22 Dec, 5717c7c). Check: m0+m1+m2 = thrust (3e-15), and the 23 Dec reference equals
  the upper-order thrust exactly (it was made with the right tensor). `compareB_prem.jl` with `SPH25_PERM=1`:
  `compareB_PREM_m01_perm.png` (2–80 mHz) and `_f40` (2–40 mHz), copied to Dropbox figs/.
  L2 raw / per-station, t ≤ 2500 s: 80 mHz: m0 v_r 0.64/0.62, v_θ 0.34/0.46; m1 v_r 0.34/0.54, v_θ 0.36/0.44,
  v_φ 0.40/0.48. 40 mHz: m0 v_r 0.34/0.46, v_θ 0.22/0.39; m1 v_r 0.27/0.48, v_θ 0.32/0.42, v_φ 0.27/0.43.
- Slow monochromatic packets in the 2.5-D only (≈ 3.3 km/s, from the source at t ≈ 0): mostly gone at 40 mHz, so
  grid dispersion of crust-trapped waves: S points per wavelength at dx 8.3, 80 mHz: upper crust (3.2 km/s) 4.8,
  lower crust (3.9) 5.9, upper mantle (4.4) 6.6; at 40 mHz 9.6 / 11.7 / 13.3.
- m = 2 dropped (N. Fuji, 29 Dec: "on fait pour |m| <= 1"); the m = 2 `_sys.jld2` (13.4 GB) is kept.
- Late artefact of the 1-D synthesis (29 Dec): with ω_I·T = ln 10⁴ the 1-D reference grows a late signal (×exp(ω_I t):
  at θ = 25°, m = 0 v_r, 2–20 mHz, 1.5–2.2× the P/S peak after 2300 s); rebuilt with SPH25_OMEGAI=1e-2 (ln 100) it is
  27× smaller (= the ratio of exp(ω_I t) at 2350 s), and the 2.5-D agrees with that reference to 0.045–0.074 in every
  window up to 2500 s at 2–20 mHz. So point b was the 1-D, not the 2.5-D.
- Per-station L2 at 2–20 mHz: the per-station normalised value is driven by tiny-amplitude stations (θ ≥ 100° in
  t ≤ 1500 s, peaks 0.1–3 % of the panel maximum) and by the antipode (θ = 180°: m = 0 v_θ and m = 1 v_r vanish by
  symmetry), not by the main arrivals (0.03–0.14 up to 95°).
- Proposed final figure B: per order, 2–20 mHz, t ≤ 2500 s, 1-D with ω_I·T = ln 100
  (`compareB_PREM_m01_perm_f20_wi1e-2.png`): L2 raw m0 v_r 0.062, v_θ 0.052; m1 v_r 0.038, v_θ 0.046, v_φ 0.071.
  Same at 2–40 mHz (`_f40_wi1e-2`): 0.20, 0.12; 0.087, 0.11, 0.24, with grid dispersion above 40 mHz.

## Figure B final, caption, and a Paul sb11 cost estimate (30 Dec 2026)

- Band chosen by N. Fuji (29 Dec, decision card): 2–20 mHz. Final figure `compareB_PREM_m01_perm_f20_wi1e-2.png`;
  caption and short paragraph (English) in `figB_caption.tex`, not yet in the Overleaf .tex.
- Paul sb11 in 2.5-D, |m| ≤ 1, 2–20 mHz: estimate only, nothing run. Scaled from the B PREM runs at dx 8.3
  (single thread; 2.29 M unknowns; m = 0: build 1585 s, march 1.75 s/step × 11427 steps ≈ 5.6 h, peak 47.9 GB;
  m = 1: build 2001 s, 2.15 s/step ≈ 6.8 h, peak 32.9 GB). Unknowns ∝ dx⁻², steps ∝ dx⁻¹ (CFL), memory ∝ unknowns.

  | dx | unknowns | steps | time per order | both orders | peak memory | S points/λ at 20 mHz (upper crust) |
  |---|---|---|---|---|---|---|
  | 16 km | ≈ 0.62 M | ≈ 5900 | ≈ 0.9–1.1 h | ≈ 2 h | ≈ 9–13 GB | 10 (≈ dx 8.3 at 38 mHz: L2 0.09–0.24) |
  | 12.5 km | ≈ 1.0 M | ≈ 7600 | ≈ 1.8–2.2 h | ≈ 4 h | ≈ 14–21 GB | 12.8 (≈ dx 8.3 at 30 mHz: L2 0.05–0.15) |

  The PREM run at the same dx is needed as control (sb11 − PREM at one dx), which doubles these numbers.
- Before such a run (dev only, no src): (1) the anomaly path of `build25D` is isotropic only (`aniso && error`), while
  figure B uses `aniso = true`: either extend it to the TI moduli or run PREM and sb11 both isotropic as paul25D;
  (2) `visco_vs_1D.jl` does not pass `anomaly` (paul25D's `anomalyOf`); (3) Paul's own source (45° thrust at 50 km)
  has no m = 1 part, so |m| ≤ 1 means m = 0 only with it, m = 0 and 1 with the figure B source (30° thrust, 200 km).
  At dx 16, SPH25_SLS_FMAX=0.05 keeps the shortest SLS time (≈ 3 s) well above dt (≈ 0.42 s).

## PREM vs Paul sb11 in 2.5-D, dx 12.5, isotropic (30 Dec 2026, N. Fuji's card "dx 12,5 km, isotrope, ~8 h")
- `build25D(...; tiIso = true)`: the TI path (needed for Q) fed with the Voigt-isotropic κ, μ of each node, after the
  anomaly if any (A = C = κ + 4μ/3, F = κ − 2μ/3, L = N = μ); nodes with a zero anomaly are left untouched.
  Check at dx 100, m = 0: zero anomaly = isotropic PREM bit for bit (all fields, sameData); sb11 changes KS by 1.5 %,
  KQ 2.3 %, MS 0.5 % (relative norms); isotropic vs TI PREM: KS 0.23 %. `visco_vs_1D.jl`: SPH25_ISO=1,
  SPH25_ANOMALY=<StagYY name> (tag `_iso[_<name>]`). Chain `runB_sb11.sh` (build/march split, alloc2, SLS to 0.05 Hz,
  SPH25_SEED=1), guard `~/flexOPT_backups_20261223/memguardSb11.sh` (52 GB, kills a child stuck at 0 % CPU).
- dx 12.5: 0.90 M solid + 0.11 M fluid unknowns; dt 0.327 s, 7644 steps, 0.67 s/step.
- PREM iso m = 0: done (build 15 min, peak 35 GB; march 1 h 30).
- PREM iso m = 1: build done (20 min, peak 41.7 GB, read back identical), march crashed twice (02:57, 03:00) in
  macOS libmalloc xzm (`_xzm_reclaim_mark_used_locked`, from `xzm_segment_group_free_chunk`), ~30 s after the mass
  LU, rss 21.6 GB, same place as m = 2 at dx 8.3; exit 137 by itself. MallocSecureAllocator=0 does not switch xzm off.
  Chain stopped after the allowed retry; sb11 not started. Kept: both `_sys.jld2` (4.3 and 6.0 GB).
- sb11 iso m = 0 (04:40–06:28, LU): build 17 min (peak 35.6 GB, read back identical), march 7709 steps, dt 0.324 s
  (λmax 48.13 against 47.32 for PREM), 1 h 30.
- m = 1, ways round the xzm crash (coordinator's order: Jacobi, then Julia 1.13):
  * Jacobi mass (`SPH25_MASS=jacobi`, `SPH25_MASS_TOL=1e-12`): diverges on these systems (m = 0: residual NaN in the
    first solves; m = 1: λmax ≈ 1e306); the ρ ≈ 0.6 of ghostSrcCheck does not hold here. Dropped; the solve now stops
    with an error on a non-finite residual.
  * Julia 1.13 (`SPH25_JULIA="julia +1.13 --project=<flexOPT-julia113 clone>"`, src still read from this checkout):
    the same xzm crash twice (06:45, 06:48), ~30 s after the LU, rss ≈ 23 GB. Base.hash differs in 1.13, so the file
    tag moved (989711 → 923304): `SPH25_SRCTAG` pins it.
  * Power iteration and march in preallocated buffers (`mul!`, `ldiv!`, same operations in the same order): m = 0,
    150 s, LU, imposed λ = 47.32: traces identical bit for bit to the old march (max |Δ| = 0). PREM m = 1 then ran
    past the crash point (λmax 47.323, 7644 steps, 0.85 s/step). The crash came from the GC freeing the large
    temporaries of the old loops.
- PREM iso m = 1 march 06:58–08:51 (λmax 47.323); sb11 iso m = 1 build 08:51–09:12 (read back identical), march
  09:13–11:07 (λmax 48.133, dt 0.324 s); peak of the m = 1 chain 37 GB (guard now follows the julia grandchildren).
- Figure `outputs/compareB_PREM_vs_sb11.png` (`compareB_sb11.jl`; Dropbox `figs/compareB_PREM_vs_sb11.png`): PREM and
  sb11 have their own dt, both resampled to 1 s by Catmull–Rom cubic interpolation before the difference.
  ‖sb11 − PREM‖ / ‖PREM‖, velocity, causal Butterworth 2–20 mHz, t ≤ 2500 s (all stations | per-station normalised):
  m = 0 v_r 0.46 | 0.54, v_θ 0.39 | 0.59; m = 1 v_r 0.39 | 0.54, v_θ 0.42 | 0.57, v_φ 0.48 | 0.56.
  Physical, not numerical: P and the first arrivals overlay; the sb11 surface waves come late, by ≈ 5 s at 30° and
  ≈ 20 s at 75° (raw and filtered traces checked per station), and the phase shift of the big arrivals makes the norm.

### Correction, delay of the sb11 surface waves measured (2 Jan 2027)
The "≈ 5 s at 30°, ≈ 20 s at 75°" above was read by eye on u_r, m = 0. Measured by cross-correlation (`xcorr_sb11.jl`,
2–20 mHz, velocity, window ±120 s around the PREM max, lags ±40 s), delay sb11 − PREM:

| | 30° | 45° | 60° | 75° |
|---|---|---|---|---|
| v_r, m = 0+1+2 | +2.1 s (0.994) | +9.6 s (0.974) | +11.5 s (0.989) | +12.2 s (0.995) |
| v_θ, m = 0+1+2 | +2.9 s (0.994) | +9.8 s (0.986) | +11.5 s (0.992) | +12.1 s (0.997) |
| v_φ, m = 0+1+2 | +2.9 s (0.918) | +2.9 s (0.657) | +6.7 s (0.926) | +8.5 s (0.961) |
| v_r, m = 0 | +2.3 s | +9.3 s | +11.3 s | +12.0 s |

(correlation in brackets). Same as the other thread (branch claude/paul25D-3comp: +2 / +10 / +12 / +12 s), no cycle
skip; m = 0 alone gives the same, so the 20 s was a misreading. At 90° the window reaches the end of the 2500 s record.
The Geodynamica .tex (since 1 Jan 2027) and `paper_insert_figAB.tex` still say 5–20 s: correction proposed, N. Fuji decides.

## Figure B complete, m = 0 + 1 + 2 (30 Dec 2026, N. Fuji: "Oui je veux" for m = 2)
- m = 2 at dx 8.3 (PREM TI + Q): march alone from the 29 Dec `_sys.jld2` with the preallocated loop, 11:08–17:54,
  λmax 46.70, dt 0.219 s, 11436 steps, 1.95 s/step, peak 41 GB, no crash (the old loop crashed three times there).
- `compareB_prem.jl`: with SPH25_REFWI the full branch now takes the whole thrust of the per-order file
  (`thrust30_upper`, ω_I·T = ln 100); file names carry `_f<mHz>` and the wi tag.
  * `compareB_PREM_m012_f20_wi1e-2.png` (Dropbox figs/): m = 0 + 1 + 2 against flexOPT 1-D, 2–20 mHz, t ≤ 2500 s,
    L2 raw | per-station: v_r 0.052 | 0.094, v_θ 0.050 | 0.085, v_φ 0.052 | 0.293.
  * `compareB_PREM_m2_perm_f20_wi1e-2.png` (Dropbox figs/): m = 2 against the 1-D restricted to m = 2:
    v_r 0.077, v_θ 0.058 | 0.277, v_φ 0.053 | 0.511. The per-station m = 2 v_r value (488) is the antipode alone:
    there the 1-D m = 2 v_r vanishes by symmetry (peak 7.7e-9 of the panel max); every other station 0.05–0.11.
- Cost of m = 2 for PREM vs sb11 at dx 12.5 (from the m = 1 runs; m = 2 ≈ m = 1 at dx 8.3): build 20–25 min per model,
  peak 40–45 GB; march 0.85–0.95 s/step × ≈ 7650 steps ≈ 2 h per model; ≈ 4 h 30–5 h for both. Launched 17:55 on the
  coordinator's choice (`SB11_MODELS="PREM G1m20_sb11_03140" SPH25_MS=2 runB_sb11.sh`).
- m = 2 PREM vs sb11 at dx 12.5, iso: PREM build 17:55–18:17 (39.7 GB, read back identical), march 18:17–20:14
  (λmax 50.12, 7867 steps, 0.86 s/step); sb11 build 20:14–20:37 (40.4 GB, identical), march 20:37–22:36 (λmax 50.88,
  7926 steps); chain peak 39.9 GB, no crash. `SB11_MS="0 1 2" compareB_sb11.jl` → `compareB_PREM_vs_sb11_m012.png`
  (Dropbox figs/, next to the m = 0 + 1 one): m = 2 v_r 0.44 | 0.55, v_θ 0.31 | 0.62, v_φ 0.43 | 0.69 (all | per station);
  m = 0, 1 as above.
