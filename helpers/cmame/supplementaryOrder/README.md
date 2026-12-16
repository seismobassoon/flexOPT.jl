# supplementaryOrder 0 vs 2 (16 Dec 2026)

`suppOrder.jl` (log `suppOrder.log`, table `../paper_figures/table_supplementaryOrder.{tex,csv}`), no src/ change.
OPT3 = 3 points in space and time, hat test functions, natural weak form,
`taylorInverseMode = :hierarchical_constrained`; periodic manufactured solutions of
`scripts/runWavePeriodicFDvsOPT.jl` (field wave vector (2,1)), Δt = 0.18 Δx/c.
Equations: `1DsismoTime` (1-D SH, time domain, the GT98 operator in the homogeneous medium)
and `2DacousticTime` (2-D scalar wave), each homogeneous and heterogeneous (`same_wave_phase0`).
Time domain: residual only (no time marching here, so no solution error).

## Verdict
supplementaryOrder = 2 does **not** reduce the error. Residuals at 5, 10 and 20 points per
wavelength are the same to < 0.5 % (s = 2 is marginally larger at 5 ppw), with the same observed
orders (≈ 3.9–4.0 for the homogeneous residual, 3.7–3.9 for the 1-D heterogeneous case, 1.7–1.9
for the 2-D heterogeneous acoustic case, for both values of s). The phase-velocity error is
**larger** with s = 2: along the grid axis −5.8e-3 vs −5.5e-3 at 5 ppw, −4.0e-4 vs −3.3e-4 at 10 ppw,
−3.7e-5 vs −2.0e-5 at 20 ppw (×1.8); on the 2-D diagonal −1.36e-5 vs −0.51e-5 at 20 ppw (×2.7).
The maximum stable Courant number is unchanged (1.00 in 1-D, 0.706 in 2-D). Hence s = 0, which
gives exactly the GT98/TG2000 operators (see ../exactDelta1), is the better default for the
3-point time-domain OPT3; s = 2 only fits the extra space–time Taylor terms (x²t, xt², x²t², …) by
least squares, which slightly detunes the error cancellation of the optimal operator.
Note: the 2-D heterogeneous order ≈ 1.9 is the same for s = 0 and 2, so it is not caused by s.
