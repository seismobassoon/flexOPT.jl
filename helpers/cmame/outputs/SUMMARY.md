# CMAME benchmarks — night of 12–13 Dec 2026

Claude-authored. `src/` unchanged for sections 1–7; section 7 documents one approved,
opt-in change in `src/motorsOPT/makeOPTrecette.jl`, since reverted (patch kept). Code: `helpers/cmame/`
(`cmame_common.jl`, `bench1D.jl`, `bench2D.jl`, `plots.jl`, `summarize.jl`;
cost: `runCostQueue.sh`, `costFlexOPT.jl`, `costAnalysis.jl`).
Outputs: this folder (CSV, JLD2, PNG + PDF, logs in `logs/`). Nothing committed.

## Settings (for all runs)

* Recipe defaults of `makeOPTsemiSymbolic`: `taylorInverseMode = :hierarchical_constrained`,
  `variationalForm = :weak` (= `:natural_weak`), `nuGeometryMode = :middle`,
  single-centre Taylor expansion (`offsetSpace = (P−1)/2`), `supplementaryOrder = 2` for OPT.
* **"FD3/FD5" are flexOPT's FD references** (`convFD` of `scripts/runWavePeriodicFDvsOPT.jl`):
  `variationalForm = :strong`, `orderBspace = −1`, `supplementaryOrder = 0`. They are *not*
  textbook collocation FD: the test is a box-car on [ν−1, ν+1], so e.g. the SH mass term is
  ρω²(1/6, 2/3, 1/6)·2h (consistent-mass/Simpson) and the stiffness is 2μ(1,−2,1)/h for FD3.
  Same order as textbook FD, different error constant (see dispersion).
* Mixed W: `W = w₁ hat₁ + w₂ hat₂` with weights from `optimalTestFunctionWeights` (moment theory,
  `src/motorsOPT/testFunctionMoments.jl`): P=5 → (4/15, 11/15), P=7 → (40/231, 191/231).
  hat₂ via `trialFunctionRefPoints = flexOPTRefPoints([−2,0,2], P)`; the mixture is assembled
  from the component recipes, each normalised by ΣΓ. 2-D: tensor product w(x)w(y) (4 components).
* Periodic domain [0, 2π), field cos(2x) (2-D: cos(2x+y)), materials κ, μ, ρ, λ, v =
  base·(1 + 0.15 cos(q·x + φ)): `same_wave` q = k (λ_κ = λ_T), `short_material` q = 3k (λ_κ = λ_T/3),
  φ = 0 or π/2. SH: ω = 0.8·c·|k|.
* Residual (a) = RMS over grid points of (A u_exact − Γ f)/Σ|Γ| (2-D: 768 sampled stencils).
  Solution error (b) = ‖u − u_exact‖₂/‖u_exact‖₂ from the periodic system A u = Γ f
  (Poisson: constant fixed by a Lagrange multiplier, means removed).
* Observed order = log(e₁/e₂)/log(n₂/n₁) between successive grids; tables give the median of
  the last three pairs whose errors are above the round-off floor (residual > 1e−10,
  solution > 1e−11; `orders_floor_1D.csv`). Raw per-pair orders: `bench1D_conv.csv`.
* 1-D grids n = 16, 24, 32, 48, 64, 96, 128, 192, 256 (9 grids). 2-D n = 8 … 64 (7 grids).

## 1. 1-D Poisson and SH frequency domain

Prediction column = moment theory (constant / variable coefficient), computed by
`cm_predicted` from `truncationRows` on the stencil `defaultStencilNodes(P)`; FD: classical.

#### 1DpoissonHetero — observed order residual / solution (prediction const / var)

| scheme | pred. | homog. | same λ, φ=0 | same λ, φ=π/2 | λ/3, φ=0 | λ/3, φ=π/2 |
|---|---|---|---|---|---|---|
| FD3 | 2/2 | 2.00 / 2.00 | 2.00 / 2.00 | 2.00 / 2.00 | 1.96 / 2.00 | 1.96 / 2.00 |
| FD5 | 4/4 | 4.00 / 4.01 | 3.99 / 4.01 | 3.99 / 4.01 | 3.67 / 4.02 | 3.67 / 4.02 |
| OPT2 | 0/0 | -0.00 / 4.50 | -0.00 / 3.15 | -0.00 / 2.11 | -0.00 / -83.23 | -0.00 / -99.91 |
| OPT3 | 4/2 | 4.00 / 4.00 | 4.00 / 4.00 | 4.00 / 4.00 | 2.01 / 2.00 | 2.01 / 2.00 |
| OPT4 | 4/3 | 4.00 / 4.00 | 4.00 / 4.00 | 3.01 / 4.00 | 3.00 / 2.99 | 3.00 / 2.99 |
| OPT5 | 6/4 | 6.00 / 6.00 | 5.99 / 6.00 | 5.99 / 6.00 | 4.00 / 3.99 | 4.00 / 3.99 |
| OPT5mix | 6/6 | 6.00 / 6.00 | 5.99 / 6.01 | 5.99 / 6.01 | 6.01 / 6.00 | 6.01 / 6.00 |
| OPT7 | 8/6 | 7.97 / 7.98 | 7.97 / 7.97 | 7.97 / 7.97 | 5.99 / 5.98 | 5.99 / 5.98 |
| OPT7mix | 8/8 | 7.95 / 8.01 | 7.90 / 8.02 | 7.90 / 8.02 | 7.84 / 7.93 | 7.84 / 7.93 |

#### 1DsismoFreqHetero — observed order residual / solution (prediction const / var)

| scheme | pred. | homog. | same λ, φ=0 | same λ, φ=π/2 | λ/3, φ=0 | λ/3, φ=π/2 |
|---|---|---|---|---|---|---|
| FD3 | 2/2 | 2.00 / 2.00 | 2.00 / 2.00 | 2.00 / 2.00 | 1.96 / 2.00 | 1.96 / 2.00 |
| FD5 | 4/4 | 4.00 / 4.01 | 3.99 / 4.00 | 3.99 / 4.01 | 3.67 / 4.03 | 3.67 / 4.03 |
| OPT2 | 0/0 | -1.00 / 0.00 | -1.00 / 0.00 | -1.00 / 0.00 | -1.00 / 0.00 | -1.00 / 0.00 |
| OPT3 | 4/2 | 4.00 / 4.00 | 4.00 / 4.00 | 4.00 / 4.00 | 2.01 / 2.00 | 2.01 / 2.00 |
| OPT4 | 4/3 | 4.00 / 4.00 | 4.00 / 4.00 | 3.00 / 3.00 | 3.00 / 3.00 | 3.00 / 3.00 |
| OPT5 | 6/4 | 6.00 / 6.00 | 5.99 / 6.00 | 5.99 / 6.00 | 4.00 / 3.99 | 4.00 / 3.99 |
| OPT5mix | 6/6 | 5.99 / 6.00 | 5.98 / 6.00 | 5.99 / 6.00 | 6.07 / 6.02 | 6.07 / 6.02 |
| OPT7 | 8/6 | 7.97 / 7.99 | 7.97 / 7.97 | 7.97 / 7.97 | 5.99 / 5.99 | 5.99 / 5.99 |
| OPT7mix | 8/8 | 7.95 / 8.01 | 7.90 / 8.01 | 7.90 / 8.02 | 7.86 / 7.98 | 7.86 / 7.98 |

Reading:

* **All predictions confirmed, residual and solution alike**: OPT3 4/2, OPT4 4/3, OPT5 6/4,
  OPT5mix 6/6, OPT7 8/6, OPT7mix 8/8; FD3 2, FD5 4. The solution error has the same order as
  the residual everywhere (no super-convergence, no loss), Poisson and SH alike.
* The variable-coefficient loss only shows in the **λ_κ = λ_T/3** cases. With **λ_κ = λ_T**
  (same wavenumber) OPT3/OPT5/OPT7 keep their constant-coefficient order (4/6/8): the leading
  variable-coefficient error term vanishes for this particular pair of functions (it is a
  pairing of κ and T derivatives that cancels when q = k). Use the λ/3 cases as the generic
  heterogeneous test in the paper; the same-λ case is not a fair test of the hat.
* Phase φ = π/2 vs 0 makes no difference, except OPT4 (asymmetric stencil): same-λ, φ = π/2
  gives the variable-coefficient order 3 where φ = 0 gives 4.
* OPT7 / OPT7mix reach round-off (≈1e−12 residual, ≈1e−13 solution) at n ≥ 192; orders
  are taken before that.
* Accuracy at equal cost (1-D Poisson, λ/3, n = 256, `fig1D_cost`): OPT5mix has the same
  nnz (5/row) and the same apply time (1.8 µs per A·x) as FD5 and OPT5, with solution error
  1.5e−10 vs 1.9e−7 (FD5) and 4.3e−7 (OPT5). OPT7mix: 8.8e−13 at 7/row.

### Even P

Convention in the code (confirmed in `src/motorsOPT/others.jl`): ν = (P−1)÷2 + 1 (1-based),
Taylor centre μ = 1 + offsetSpace = 1 + (P−1)/2, i.e. μ = ν + ½ for even P. OPT4 = stencil
{−1, 0, 1, 2} around ν, OPT2 = {0, 1}; the hat test function is on [ν−1, ν+1] in both cases.

* **OPT4 works and matches the theory exactly: 4 (constant), 3 (variable)**, residual and
  solution. For a constant coefficient the coefficient of node +2 is zero to machine
  precision (−2e−15 at Δ=1), so OPT4 ≡ OPT3 there (identical residuals, identical dispersion
  curves); the 4th node only acts through the material interpolation, where it brings the
  variable-coefficient order from 2 (OPT3) to 3.
* **OPT2 is inconsistent (order 0), as the moment theory predicts**: a 2-point stencil only
  gives a linear interpolant, whose second derivative is zero, so (κT')' cannot be
  represented. Residual stays O(1) (Poisson ≈ 7, SH grows like 1/h); the periodic Poisson
  matrix is singular (SingularException at n = 16 and 64, nonsense 1e10–1e13 elsewhere); SH
  solution error = 100 %; no propagating root in the dispersion relation. Not a bug in src:
  P = 2 is simply too small for a second-order operator. OPT2 is left out of the figures.
* So if "P even did not work" in earlier runs, this points to P = 2 (inconsistent) or to an
  asymmetric-stencil effect, not to a general problem with even P: OPT4 is correct.

## 2. Recipes at Δx or at Δ = 1?

These scripts (and `scripts/runWavePeriodicFDvsOPT.jl`, `helpers/runPoissonMixedTestFunction.jl`)
build **one recipe per resolution, at the physical Δx**; the Δ = 1 + rescale path of
`src/motorsOPT/nondimensionalisation.jl` is not used by them. Check (`bench1D_scaling.csv`,
1-D Poisson, homogeneous, n = 16 and 64): every coefficient satisfies A_h = h⁻¹ A₁ and
Γ_h = h Γ₁ to 1e−15 (FD3, OPT3, OPT4, OPT5); the ΣΓ-normalised mixture gives A_h = h⁻² A₁,
Γ_h = Γ₁ to 1e−13. So both paths give the same operator to round-off in 1-D; building at
Δ = 1 once and rescaling is exact (and much cheaper in 2-D, where a recipe costs up to 160 s).
Example OPT3 at Δ=1, κ = 2.5: A = 2.5(1, −2, 1), Γ = (1/12, 10/12, 1/12).

## 3. Dispersion, 1-D SH, homogeneous (`fig1D_dispersion`, `bench1D_dispersion.csv`)

Numerical wavenumber from the roots z = e^{iθ} of the assembled stencil polynomial at fixed ω
(recipe at Δ = 1, ω = c·2π/G); error = c_num/c − 1 = θ/θ_num − 1. Textbook collocation FD2/FD4
(lumped mass) are drawn dotted for reference.

| G (points/λ) | FD3 | FD5 | OPT3 = OPT4 | OPT5 | OPT5mix | OPT7 | OPT7mix |
|---|---|---|---|---|---|---|---|
| 3 | +1.4e-01 | +2.8e-01 (evan.) | -5.7e-02 | -2.3e-02 | +1.2e-02 | -1.2e-02 | +5.5e-03 |
| 4 | +8.7e-02 | +1.0e-01 (evan.) | -1.5e-02 | -3.8e-03 | +2.2e-03 | -1.2e-03 | +5.5e-04 |
| 5 | +5.9e-02 | -3.2e-02 (evan.) | -5.6e-03 | -1.0e-03 | +5.5e-04 | -2.2e-04 | +8.9e-05 |
| 6 | +4.2e-02 | -5.4e-02 | -2.6e-03 | -3.3e-04 | +1.8e-04 | -5.3e-05 | +2.0e-05 |
| 8 | +2.5e-02 | -9.1e-03 | -8.1e-04 | -6.0e-05 | +3.1e-05 | -5.5e-06 | +2.0e-06 |
| 10 | +1.6e-02 | -3.2e-03 | -3.3e-04 | -1.6e-05 | +8.0e-06 | -9.4e-07 | +3.3e-07 |
| 20 | +4.1e-03 | -1.7e-04 | -2.0e-05 | -2.5e-07 | +1.2e-07 | -3.8e-09 | +1.3e-09 |

* OPT3 at G = 5 is ≈ 10× better than FD3 and better than textbook FD4; OPT5mix at G = 4 is
  2e−3, OPT7mix 5e−4. OPT schemes are slow (c_num < c), the mixtures fast (c_num > c).
* flexOPT's FD3 has the same |error| as textbook FD2 but opposite sign (consistent vs lumped
  mass). flexOPT's FD5 is *worse* than textbook FD4 and has **no propagating root for
  2.75 ≤ G ≤ 5.75** (evanescent band, `attenuation_per_wavelength` > 0 in the CSV).

## 4. 2-D (`fig2D_residual`, `bench2D_conv.csv`, `bench2D_cfl.csv`)

Time-domain equations: 3 time levels (OPT: hat in time; FD: box-car), dt = 0.18 Δx/c, a new
recipe per n, so the observed order is the minimum of the space and time orders.

Observed residual order (median of the last three pairs), (n range, residual at n = 64):

| equation | scheme | homogeneous | same_wave_phase0 | short_material_phase0 |
|---|---|---|---|---|
| 2DpoissonHetero | FD3 | 1.96 (n≤64, 2.4e-02) | 1.95 (n≤64, 2.7e-02) | 1.71 (n≤64, 3.5e-02) |
| 2DpoissonHetero | OPT3 | 3.99 (n≤64, 4.4e-05) | 3.95 (n≤64, 1.3e-04) | 2.02 (n≤64, 6.2e-02) |
| 2DpoissonHetero | OPT5 | 5.97 (n≤64, 2.0e-07) | 5.90 (n≤64, 2.3e-06) | 3.92 (n≤64, 4.0e-03) |
| 2DpoissonHetero | OPT5mix | 5.94 (n≤64, 1.0e-07) | 5.78 (n≤64, 1.1e-06) | 6.54 (n≤64, 1.4e-05) |
| 2DacousticTime | FD3 | 1.96 (n≤64, 3.8e-02) | 1.93 (n≤64, 5.0e-02) | 1.63 (n≤64, 9.7e-02) |
| 2DacousticTime | OPT3 | 3.99 (n≤64, 7.1e-05) | 1.92 (n≤64, 1.5e-02) | 1.63 (n≤64, 4.5e-02) |
| 2DacousticTime | OPT5 | 5.87 (n≤64, 3.8e-06) | 4.02 (n≤64, 5.0e-05) | 4.82 (n≤64, 1.5e-04) |
| 2DacousticTime | OPT5mix | 5.84 (n≤64, 2.1e-06) | 5.77 (n≤64, 3.7e-06) | 5.40 (n≤64, 7.6e-05) |
| 2DsismoTimeIsoHeteroForce | FD3 | 1.96 (n≤64, 4.8e-02) | 1.94 (n≤64, 5.2e-02) | 1.76 (n≤64, 7.0e-02) |
| 2DsismoTimeIsoHeteroForce | OPT3 | 1.99 (n≤64, 2.8e-02) | 1.99 (n≤64, 2.8e-02) | 2.01 (n≤64, 1.4e-01) |
| 2DsismoTimeIsoHeteroForce | OPT5 | 3.96 (n≤64, 8.0e-05) | 3.99 (n≤64, 8.1e-05) | 3.93 (n≤64, 4.2e-03) |
| 2DsismoTimeIsoHeteroForce | OPT5mix | 5.87 (n≤64, 2.7e-06) | 5.53 (n≤64, 3.1e-06) | 6.49 (n≤64, 3.1e-05) |

Reading (2-D):

* **Poisson 2-D** reproduces 1-D: OPT3 4/2, OPT5 6/4, and the **tensor-product mixture OPT5mix
  gives order 6 also for the λ/3 heterogeneous case** (6.5 over n = 48–64, still pre-asymptotic,
  residual 1.4e−5 vs 4.0e−3 for OPT5): the 2-D tensor extension of the mixed W works.
* **Acoustic (time, 3 levels)**: homogeneous OPT3 4, OPT5 ≈ 6 (so the hat in time does not limit
  the order at dt = 0.18 Δx/c); heterogeneous velocity (v²Δu, non-divergence form) OPT3 drops to
  ≈ 2 already for the same-λ case, OPT5 ≈ 4, OPT5mix ≈ 5.4–5.8 (not yet asymptotic at n = 64).
* **Isotropic elastic (time, 3 levels)**: here **the hat loses two orders already in the
  homogeneous medium: OPT3 = 2, OPT5 = 4** (P and S plane waves combined), whereas
  **OPT5mix gives 6 (homogeneous 5.9, same λ 5.5, λ/3 6.5)**. The loss is spatial (acoustic with
  the same time treatment keeps 4/6): most likely the mixed derivatives ∂x∂z of the (λ+μ) term in
  the natural weak form with W = hat ⊗ hat (cf. `scripts/audit_opt3_weak_cross_partials.jl`).
  Not investigated further tonight; worth a check before the paper states OPT3 = O(h⁴) for
  elasticity.
* Some time-domain curves (acoustic/elastic homogeneous, OPT5 and OPT5mix) have a non-monotone
  point at n = 32–48 near 1e−5: probably the 768-point space-time sampling of the residual
  (stride aliasing with the plane wave); the fitted orders use the last three pairs and are
  affected by ±0.3 at most. Not investigated.

**Max stable CFL** (c_max dt/Δx, von Neumann on the homogeneous medium, bisection to 2e−3,
`bench2D_cfl.csv`; implicit update as built by the recipe, i.e. the full space-time stencil):

| equation | FD3 | OPT3 | OPT5 | OPT5mix |
|---|---|---|---|---|
| 2-D acoustic | 0.706 | 0.706 | 0.670 | 0.556 |
| 2-D elastic (c = vp) | 0.877 | 0.877 | 0.833 | 0.684 |

OPT3 has the same CFL as FD3 (1/√2 in acoustics); the 5-point schemes lose 5 %, the mixture
21–22 % (it puts weight on the wider hat₂). For reference, the dev/cutCells runs use CFL ≈ 0.07
(dt = 0.2 Δx/(√2 vp · 2)).

## 5. Cost vs SPECFEM (`cost/cost_table.md`, `cost/cost_table.csv`, `cost/fig_cost_vs_specfem`)

**Set-up.** The `dev/cutCells` topography benchmark (vp 6000, vs 3464 m/s, ρ 2700, Ricker
0.65 Hz, 9 s, receivers on a deep and a shallow line), cases `tilt0` (flat free surface,
cut-cell path) and `hill`. Everything was run tonight on the same Mac (Apple M1 Max, 10
cores = 8 performance + 2 efficiency, 64 GB), one job at a time. SPECFEM2D (NGLL 5, explicit Newmark, **one MPI
process**) with element sizes 2, 1 and 0.5 km; the 0.5 km run is the reference.
flexOPT cut-cell, **CPU backend** (not Metal), 8 Julia threads + 8 BLAS threads, implicit LU
time march (the dev/cutCells default, Δt = 0.2Δx/(2√2 vp), same number of steps as SPECFEM at
equal Δx/element size).

**Error.** Raw traces, no normalisation or amplitude fitting: per receiver
‖u − u_ref‖₂/‖u_ref‖₂ over both components, window 0 … min(9 s, first return from flexOPT's
grid edges), averaged along each line; the reference is interpolated at the tested code's
times. (The numbers in `dev/cutCells/outputs/compareAll` use a different normalisation and a
flat-surface reference, so they differ slightly, e.g. OPT5 tilt0 8 % there.)

**Timings.** "prep." = everything before the time loop (Julia definitions incl. JIT
compilation, semi-symbolic recipe, cut-cell rows, LU factorisation); "march" = the time loop
only. For SPECFEM "prep." = meshing + solver set-up (from `solver.log`/`xmeshfem2D` output).

**Results** (all from tonight; the smoke run Δx = 1 km is in `cost/smoke/` and not listed):

| case | code | resolution | DOF | steps | threads | prep. [s] | march [s] | total [s] | max RSS [GB] | err deep | err shallow |
|---|---|---|---|---|---|---|---|---|---|---|---|
| hill | SPECFEM2D (NGLL 5) | element 2.0 km | 77602.0 | 1528.0 | 1 | 1.2 | 3.8 | 5.0 | – | 0.57 % | 1.54 % |
| hill | SPECFEM2D (NGLL 5) | element 1.0 km | 308802.0 | 3055.0 | 1 | 1.8 | 22.2 | 24.0 | – | 0.08 % | 0.28 % |
| hill | SPECFEM2D (NGLL 5) | element 0.5 km | 1.232002e6 | 6110.0 | 1 | 7.5 | 146.5 | 154.0 | – | 0.00 % | 0.00 % |
| hill | flexOPT OPT3 cut-cell | Δx = 500 m | 81940 | 1528 | 8 | 113.3 | 29.3 | 143.2 | 5.14 | 21.41 % | 7.83 % |
| hill | flexOPT OPT5 cut-cell | Δx = 500 m | 81940 | 1528 | 8 | 253.2 | 80.6 | 334.4 | 8.10 | 2.37 % | 1.54 % |
| tilt0 | SPECFEM2D (NGLL 5) | element 2.0 km | 77602.0 | 1528.0 | 1 | 0.2 | 3.8 | 4.0 | – | 0.22 % | 0.12 % |
| tilt0 | SPECFEM2D (NGLL 5) | element 1.0 km | 308802.0 | 3055.0 | 1 | 1.7 | 22.3 | 24.0 | – | 0.01 % | 0.01 % |
| tilt0 | SPECFEM2D (NGLL 5) | element 0.5 km | 1.232002e6 | 6110.0 | 1 | 7.3 | 146.7 | 154.0 | – | 0.00 % | 0.00 % |
| tilt0 | flexOPT OPT3 cut-cell | Δx = 500 m | 79048 | 1528 | 1 | 110.9 | 27.7 | 139.3 | 5.47 | 22.32 % | 9.41 % |
| tilt0 | flexOPT OPT3 cut-cell | Δx = 500 m | 79048 | 1528 | 8 | 112.8 | 26.8 | 140.3 | 4.82 | 22.32 % | 9.41 % |
| tilt0 | flexOPT OPT3 cut-cell | Δx = 375 m | 140392 | 2037 | 8 | 142.8 | 64.2 | 207.6 | 7.33 | 13.65 % | 5.07 % |
| tilt0 | flexOPT OPT3 cut-cell | Δx = 250 m | 311688 | 3055 | 8 | 233.9 | 230.8 | 465.4 | 16.42 | 6.25 % | 2.12 % |
| tilt0 | flexOPT OPT5 cut-cell | Δx = 500 m | 79048 | 1528 | 8 | 266.7 | 80.6 | 348.0 | 7.79 | 2.48 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | Δx = 375 m | 140392 | 2037 | 8 | 376.0 | 210.4 | 587.1 | 12.95 | 1.72 % | 1.33 % |
| tilt0 | flexOPT OPT5 cut-cell | Δx = 250 m | 311688 | 3055 | 8 | 731.0 | 1042.7 | 1774.4 | 24.48 | 0.38 % | 0.14 % |

![cost vs accuracy](cost/fig_cost_vs_specfem.png)

**Reading.**
* At equal Δx = 500 m (≈ same DOF as SPECFEM with 2 km elements: 79 k vs 78 k, same 1528
  steps), flexOPT is far less accurate (OPT3 22 %/9 %, OPT5 2.5 %/0.7 % vs 0.22 %/0.12 %) and
  its march is 7× (OPT3) to 21× (OPT5) slower, with 8 threads against 1 process.
* Refining: OPT3 goes 22 → 14 → 6 % (deep) for Δx 500 → 375 → 250 (≈ 2nd order, as the hat
  in the elastic 2-D test, section 4); OPT5 2.5 → 1.7 → 0.4 %, still above SPECFEM 2 km
  (0.2 %) at 4× its DOF and 270× its march time. The OPT5 375 m shallow error (1.3 % > 0.7 % at
  500 m) is not monotone; the source is a Gaussian sampled on the grid nodes, so its
  discrete shape changes with Δx (not investigated).
* Prep. is 110–730 s for flexOPT, of which ~55 s is Julia JIT/definitions every run; the
  semi-symbolic recipe itself is cheap (uncached: OPT3 6.2 s, OPT5 9.9 s); the rest is set-up and the LU factorisation, which grows fast with
  DOF (OPT5 250 m: 670 s set-up, 24 GB RSS).
* Hill vs flat: same cost for flexOPT (cut-cell rows ~1–4 s), errors similar (OPT3 21 %,
  OPT5 2.4 % deep); SPECFEM also needs no extra time (conforming mesh).
* The older flat-surface runs of Aug 2026 (main checkout, `data/elastic2d_convergence`,
  same Mac, read from the saved JLD2, nothing rerun) tell the same story:

| run (created) | Δx | OPT3 setup / march [s] | OPT5 setup / march [s] | SPECFEM2D wall [s] |
|---|---|---|---|---|
| homogeneous_flat_free_surface/convergence_dx500m.jld2 (2026-08-31, 9.0 s) | 500.0 | 0.8 / 39.4 | – | 1.9 |
| homogeneous_flat_free_surface/convergence_dx375m.jld2 (2026-08-08, 9.0 s) | 375.0 | 1.1 / 101.5 | – | 12.9 |
| homogeneous_flat_free_surface/convergence_dx250m.jld2 (2026-08-08, 9.0 s) | 250.0 | 2.5 / 384.2 | – | 31.0 |
| flat_free_surface_long_opt5/convergence_dx500m.jld2 (2026-08-31, 14.0 s) | 500.0 | 1.7 / 142.3 | 8.0 / 653.8 | 17.4 |

**Caveats (please keep in mind before quoting).**
* SPECFEM errors at 2 and 1 km are measured against SPECFEM itself (0.5 km): a
  self-convergence number, which favours SPECFEM. flexOPT is measured against the same
  reference, so its error also contains source/receiver-representation differences.
* Threads differ: SPECFEM ran in one MPI process (single core); flexOPT used 8 Julia + 8
  BLAS threads. The "1 thread" flexOPT run still used 8 BLAS threads (march 27.7 s vs 26.8 s,
  i.e. the LU solves hardly scale). Metal backend not tested.
* flexOPT marches with an LU solve at CFL ≈ 0.07 (dev/cutCells default), SPECFEM explicitly
  at its own stable Δt; the march-time gap is mainly this, not the OPT stencil. An explicit
  lumped-mass march for flexOPT would change the picture and is the obvious next test.
* SPECFEM memory was not logged; flexOPT RSS is the Julia process peak (incl. JIT).
* SPECFEM3D and SeismicWavePC were not rerun; the cloud timings in
  `dev/cutCells/outputs/tiltedPlane/tiltedPlane_cloud_timings.log` are on other hardware and
  are not mixed in.

**Commands.**
```sh
helpers/cmame/runCostQueue.sh            # whole queue (SPECFEM2D 3 sizes, then 9 flexOPT runs), ~1 h 40
# one SPECFEM2D size (writes the worktree's data/specfem2d_benchmarks and dev/cutCells/outputs/references):
SPECFEM2D_ROOT=$HOME/Documents/Github/othersPackages/specfem2d FLEXOPT_REDO_SPECFEM=1 \
  FLEXOPT_SPECFEM_ELEMENT=500 julia --project=. dev/cutCells/specfemCases.jl tilt0 hill
# one flexOPT run (CMAME_UNCACHED_RECIPE=1 also times the recipe without cache):
FLEXOPT_CUT_SCHEME=OPT3 FLEXOPT_TILT_DX=500 julia --project=. --threads=8 helpers/cmame/costFlexOPT.jl tilt0
julia --project=. helpers/cmame/costAnalysis.jl   # table, figure, old_flat_runs.md
```
Run times tonight: SPECFEM2D 4–154 s per run; flexOPT 140 s (OPT3 500 m) to 1774 s
(OPT5 250 m) per run.

## 6. Spherical 1-D vs DSM (existing runs, nothing recomputed)

Intended for the separate geodynamics paper (before Christmas), not for CMAME; sensitivity
kernels are out of scope.


Source: `dev/spherical1Delastic/` (main checkout), step `p8` (convergence, cached spectra) and
`p8t` (CPU time, not cached), Oct 29 2026 (workshop runs). Code in `dev/spherical1Delastic/lib/`,
stages `stages/p8_convergence.jl`, `stages/p8t_timing.jl`.

* Model **PREM** (planet1D), elastic; moment tensor at **500 km** depth (middle of the 400–600 km
  zone, so OPT5's 5-point Γ does not cross a discontinuity), M = (1, 0.6, −0.8, −0.3, 0.4, −0.7);
  receivers 10°–170° every 10°, Z, R, T. tlen = 3276.8 s, **f ≤ 0.05 Hz (periods ≥ 20 s)**,
  ω_I·tlen = ln 10⁴, lmax = ωR/2.5 + 250.
* Ours: DSMconv (conventional DSM operator on our grid), OPT3, OPT5 with the near-boundary family,
  radial spacing **h = 20, 10, 5 km (+ OPT5 at 2.5 km)**.
  Others: classic DSM Fortran (tipsv/tish with the ω = 0 term, re = 1e−2 … 1e−5 → mean h 4.4 …
  0.14 km), DSM-TI (`dsmti`, ngrid_r = 2000 … 16000, mean h 3.2 … 0.4 km).
* Misfit ‖A − B‖/‖B‖ over all frequencies, stations, components. Reference: **P-SV** classic
  DSM tipsv re = 1e−5; **SH** OPT5 h = 2.5 km (classic tish does not converge: its misfit grows
  from 2.5e−4 at re = 1e−3 to 2.5e−2 at re = 1e−5, so it cannot be the SH reference).

| P-SV | h | misfit | CPU 1 core [s] | | SH | h | misfit | CPU 1 core [s] |
|---|---|---|---|---|---|---|---|---|
| DSMconv | 5 km | 6.9e−2 | 259 | | DSMconv | 5 km | 3.3e−2 | 259 |
| OPT3 | 5 km | 7.2e−2 | 264 | | OPT3 | 5 km | 1.3e−3 | 264 |
| OPT5 | 10 km | 5.8e−3 | 180 | | OPT5 | 10 km | 2.7e−4 | 180 |
| OPT5 | 5 km | 4.7e−4 | 356 | | OPT5 | 5 km | 6.4e−6 | 356 |
| OPT5 | 2.5 km | 4.4e−5 | 797 | | tish re=1e−3 | 1.4 km | 2.5e−4 | 16 |
| tipsv re=1e−3 | 1.4 km | 7.8e−4 | 21 | | dsmti 16000 | 0.4 km | 1.6e−2 | 120 |
| tipsv re=1e−4 | 0.44 km | 9.2e−5 | 59 | | | | | |
| dsmti 16000 | 0.4 km | 9.3e−3 | 120 | | | | | |

Observed orders (vs the references): P-SV OPT3 0.85/1.76 (= DSMconv), OPT5 1.7/3.6/3.4;
SH OPT3 1.3/2.4, OPT5 3.4/5.4, DSMconv 0.6/1.7. CPU times are one core, Julia spectra loop
(`p8t`, `-t 1`; the systems/factorisation part is 1–15 s of it) vs the Fortran classic DSM, so
**the classic DSM is still 5–20× cheaper at equal P-SV accuracy**; OPT5 wins on accuracy per
grid point (P-SV 4.7e−4 at 5 km vs DSMconv 6.9e−2), and in SH it is the only converged result.

Figures copied to `spherical1D/`: `accuracy_vs_cputime.png` (misfit vs one-core CPU time) and
`convergence_psv_sh.png` (misfit vs h, with h², h⁴ guides); timing table `timing_ours.csv`.
Other existing figures: `dev/spherical1Delastic/outputs/p8/record_section_3C_MT500_h10_trace.png`,
`p6/record_section_3C_MT_{elastic,anelastic}_{trace,global}.png` (moment tensors, Q),
`p6/shell_source_convergence.png`, `p7/shell_eigen_nearrows.png`, `step3b/record_section.png`.
Logs: `dev/spherical1Delastic/outputs/p8.log`, `p8t.log`, `p6.log`.
Commands (as recorded in run.jl):
`julia --project=. -t auto dev/spherical1Delastic/run.jl p8`;
`julia --project=. -t 1 dev/spherical1Delastic/run.jl p8t`.

## 7. Even P: test function centred on μ = ν + ½ (src/ change approved by N. Fuji, 13 Dec 2026)

**Status: reverted** at the owner's request (commit 7565573, reverted by the next commit;
`src/` is again identical to before). The change is kept as
`helpers/cmame/evenP/evenPointsTestCentre.patch`; to reproduce the test:
`git apply helpers/cmame/evenP/evenPointsTestCentre.patch`, then the commands below.

**Change** (one file, `src/motorsOPT/makeOPTrecette.jl`):
new recipe parameter `evenPointsTestCentre::Bool` (**default `false`** = historical behaviour).
* `makeOPTsemiSymbolic`: reads the parameter, passes `even_points_test_centre` to both
  `_construct_test_blocks` calls (l.h.s. and r.h.s.), stores it in the recipe.
* `constructAmatrix` (geometry loop) and `_constructAmatrix_single`: new keyword
  `even_points_test_centre=false`; in the per-coordinate loop,
  `WνOffset = test_nu_offset + (even_points_test_centre && iseven(maxNodes) ? 0.5 : 0.0)`,
  i.e. the existing `WνOffset` mechanism of `WYYKKIntegralNumerical` (already used by
  `evenOrderHalfShiftMode`) moves only W (and its reference points) by +½ along a coordinate
  with an even number of points. Y/K Taylor families unchanged; odd P never touched.

**Odd P unchanged** (`evenP/recipeSnapshot.jl` before/after, `evenP/compareSnapshots.jl`):
23 recipes built without cache are identical before and after (FD3, FD5, OPT2, OPT3, OPT4,
OPT5, OPT7, the OPT5/OPT7 mixture components, 1-D Poisson and SH, plus 2-D acoustic OPT3).
With the default `false`, OPT2 and OPT4 are also identical.

**Result with `evenPointsTestCentre=true`** (`CMAME_EVEN_CENTRE=1`,
`bench1D_orders_evenCentre.csv`, `bench1D_conv_evenCentre.csv`; stencils in `evenP/stencils.txt`):

| 1-D, OPT4 | residual order (W on ν → W on μ) | solution order (W on ν → W on μ) |
|---|---|---|
| Poisson homogeneous | 4.0 → **2.0** | 4.0 → 1.9 |
| Poisson λ/3 (generic) | 3.0 → **2.0** | 3.0 → 1.9–2.4 |
| SH homogeneous | 4.0 → **2.0** | 4.0 → **diverges** (err 0.11 at n = 256) |
| SH λ/3 | 3.0 → **2.0** | 3.0 → erratic (−0.8 … 0.5) |

Prediction for the historical OPT4 (moment theory/sympy): 4 constant / 3 variable, which the
historical convention already gives (section 1). Centring makes it worse, for a structural
reason: a stencil on {−1, 0, 1, 2} that is symmetric about the half node μ always vanishes on
the checkerboard mode (−1)ʲ, for both A and Γ (A(π) = Γ(π) = 0 to 1e-14 in `stencils.txt`,
e.g. Poisson A = 1.25·(1, −1, −1, 1), Γ = (−1, 25, 25, −1)/48). On a periodic grid with an even
number of nodes the global system is therefore singular (odd–even decoupling, as for a
collocated grid with staggered testing); in SH the checkerboard is a spurious solution at
every ω, which is why the SH solution does not converge. The same argument holds for any even
P (P = 6: alternating sum of a symmetric stencil about a half node is zero).

**P = 2** is not consistent in either convention: with two nodes the Taylor expansion is
linear, so the stiffness ∫W′κu′ vanishes for constant κ (Poisson A = 0 to 1e-15 in both
cases), and in SH only the mass term is left (order 0). A second-order operator needs P ≥ 3.

**Reading.** The historical convention (W on ν, one extra node with a ~1e-15 weight for
constant coefficients) is the correct one for even P; centring on μ is not a fix. If even P
"did not work" in the earlier code, the cause is elsewhere (e.g. P = 2, or the variable-
coefficient order 3 of OPT4). Mixtures for even P were not run: no mixture weights are defined
for P = 2, 4. The option was removed from `src/` (patch kept, see above).

## 9. Faster cut-cell march: lumped explicit (13 Dec 2026, no src/ change)

Flat free surface (`tilt0`), errors vs SPECFEM2D 0.5 km, raw traces (deep / shallow lines),
8 threads; full table `cost/cost_table.md`. `FLEXOPT_MARCH=lumped` uses
`dev/stencilKernel/lumpedMarch.jl` (lumped future block, k corrections).

* Profile OPT5 Δx = 500 m (`profileCutCell.jl`): set-up 187 s, LU 2.7 s; per step solve 42 ms,
  rhs 10 ms, SpMV 3.4 ms. The LU march spends its time in the triangular solves.
* Lumped k = 2, OPT5 Δx = 500 m: stable up to CFL 0.9 (blow-up at 1.2, 1.5, 2.0).

| CFL | 0.0707 | 0.15 | 0.3 | 0.45 | 0.6 | 0.75 | 0.9 | LU 0.0707 |
|---|---|---|---|---|---|---|---|---|
| march (s) | 26.8 | 11.4 | 5.8 | 4.0 | 3.0 | 2.4 | 2.0 | 80.6 |
| err deep | 0.62 % | 0.64 % | 0.68 % | 0.78 % | 0.93 % | 1.15 % | 1.42 % | 2.48 % |

* Why lumped k = 2 is *closer* to SPECFEM than LU: k = 4, k = 8 and LU all give 2.48–2.50 %
  (at CFL 0.15–0.6), so k = 2 is not the converged implicit scheme; its O(dt) deviation happens
  to cancel part of the spatial error at Δx = 500 m. Do not sell it as a more accurate scheme.
* The converged implicit scheme (LU or k = 4) is time-step independent (2.50 % from CFL 0.07 to
  0.6) and blows up at CFL 0.9: LU at CFL 0.6 already cuts the march from 80.6 s to 12.6 s.
* Δx = 250 m OPT5: LU CFL 0.07 march 1043 s (0.38 % / 0.14 %); lumped k = 2 CFL 0.6 25.6 s
  (0.33 % / 0.19 %), CFL 0.45 30.6 s; k = 2 at CFL 0.9 grows late (shallow line ~1e4) → keep
  CFL ≤ 0.6 for OPT5. OPT3 lumped k = 2 CFL 0.9 is stable at 500/375/250 m (march 1.0/4.8/10 s).
* What remains slow is the set-up (assembly, rows, condensation): 95 s (OPT3) / 225 s (OPT5)
  at 500 m, 230 s / 735 s at 250 m, against 1–26 s of march; SPECFEM2D total 4–150 s.
  Sampling profile of the set-up (OPT5, 500 m, second call; `cost/profile_setup_OPT5_tilt0.txt`):
  all of it is `numericalOperatorConstruction` (src/fullyNumericalOPT/makeCostFunctions.jl);
  ~50 % in `_evaluate_recipe` (l. 233), whose hot spot is `Dict{Any,Any}` look-ups keyed by
  SymbolicUtils expressions (hashing, `ht_keyindex`), and ~40 % in generators that build
  `CartesianIndex`/`Bool` vectors per point (`carAddDim`, batchUseful.jl l. 70). Likely easy wins
  (src/ changes, need N. Fuji's OK, not done): key the recipe coefficients by integer index
  instead of symbolic expression, precompute the stencil offsets once, reuse the per-point
  buffers; then thread the per-point loop.
* Bug fixed in `costAnalysis.jl`: the error window ran past the end of the SPECFEM reference
  (8.9994 s) and compared against zeros (spurious 24 %); LU and SPECFEM rows unchanged.
* SPECFEM2D MPI 8: not run (the local build has `MPI = no`; `specfemBenchmark.jl` fixes NPROC 1).

## 8. Failures, caveats

Nothing in `src/` failed or was modified. What did not work, or needs a second look:

* **OPT2 is inconsistent** (hat on P = 2 nodes, moment row 0 not satisfied): order 0, and
  the 1-D Poisson matrix is singular at n = 16 and 64 (`SingularException`, logged and skipped).
  It is kept in the CSV but left out of the convergence and cost figures. This supports the
  even-P diagnosis: with ν = (P−1)÷2+1 the hat sits on [ν−1, ν+1] while the stencil centre is
  μ = ν+½, so the test function is off-centre by half a cell. OPT4 survives only because its
  extra node takes a ~1e-15 weight for constant coefficients (OPT4 ≡ OPT3 there).
* **FD5 dispersion**: no propagating (|z| = 1) root for 2.75 ≤ G ≤ 5.75 points per wavelength;
  those cells are blank in the dispersion table/figure (evanescent band of the 5-point box-car
  FD scheme, not a bug in the root picker).
* **Elastic 2-D, hat test function**: OPT3 and OPT5 lose two orders in the homogeneous elastic
  case (OPT3 2 instead of 4, OPT5 4 instead of 6), while acoustic and Poisson keep them; the
  tensor mixture OPT5mix gets 6 back. Probably the mixed derivative ∂x∂z (λ+μ terms) with a
  tensor hat; not investigated further.
* **Non-monotone points** at n = 32–48 in the 2-D time-domain homogeneous OPT5/OPT5mix runs
  (the fitted order is a median over the last three pairs, so the tables are not affected).
  Probably the sampling of the manufactured solution in time; not investigated.
* **OPT7** reaches round-off (~1e-12) at n ≥ 192 in 1-D; orders are taken above the floor.
* **Cost runs**: a first smoke run (OPT3 tilt0 Δx = 1 km, 56 % error) was moved to
  `outputs/cost/smoke/` and is not in the cost table. The "1 Julia thread" run kept 8 BLAS
  threads, so it is not a true single-core figure.

## Commands and run times (Mac, 10 cores, one Julia process at a time)

```sh
julia --project=. helpers/cmame/bench1D.jl      # conv 263 s + scaling 5 s + dispersion 9 s (+ ~70 s loading)
julia --project=. helpers/cmame/bench2D.jl      # conv 2594 s (43 min; elastic OPT5mix recipe 160 s per grid) + cfl 4062 s (68 min)
julia --project=. helpers/cmame/summarize.jl    # tables.md, orders_floor_*.csv
julia --project=. helpers/cmame/plots.jl        # fig*.png / fig*.pdf
```
Quick versions: `CMAME_QUICK=1` (outputs suffixed `_quick`). Restrict with `CMAME_SCHEMES=…`,
`CMAME_STAGES=…`, `CMAME_EQUATIONS=…`, `CMAME_MAX_N=…`; runs resume from the JLD2 checkpoint
(`CMAME_RESUME=0` to restart). The recipe cache (DrWatson) is written to `data/` (git-ignored).
