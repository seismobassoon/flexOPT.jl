# supplementaryOrder 0 vs 2 (16 Dec 2026)

`suppOrder.jl` (log `suppOrder.log`, table `../paper_figures/table_supplementaryOrder.{tex,csv}`), no src/ change.
OPT3 = 3 points in space and time, hat test functions, natural weak form,
`taylorInverseMode = :hierarchical_constrained`; periodic manufactured solutions of
`scripts/runWavePeriodicFDvsOPT.jl` (field wave vector (2,1)), Δt = 0.18 Δx/c.
Equations: `1DsismoTime` (1-D SH, time domain, the GT98 operator in the homogeneous medium)
and `2DacousticTime` (2-D scalar wave), each homogeneous and heterogeneous (`same_wave_phase0`).
Time domain: residual only (no time marching here, so no solution error).

## Verdict (first version, 16 Dec morning; see the correction below)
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

## Correction and time marching (16 Dec, `suppOrderMarch.jl`, `dispersionScale.jl`)

**The s = 2 recipe depends on the absolute grid spacing; s = 0 does not.** The dispersion and CFL
numbers above were computed with recipes built at Δx = 1, while the residuals were computed with
recipes built at the physical Δx = 2π/n. At Δx = 1 the s = 2 operator differs from GT98/TG2000
(this is also the Δ = 1 case of ../exactDelta1, where s = 2 gives 361/4350 instead of 1/12).
At the physical spacing of these tests the extra Taylor rows (terms in Δx², Δt², …) carry tiny
weights and the s = 2 operator is practically the s = 0 one (`dispersionScale.log`):

| phase-velocity error, 20 ppw, Courant 0.18 | s = 0 | s = 2, Δx = 1 | s = 2, Δx = 2π/40 | s = 2, Δx = 0.01 |
|---|---|---|---|---|
| 1-D (and 2-D) along the axis | −2.035e-5 | −3.74e-5 | −2.036e-5 | −2.035e-5 |
| 2-D diagonal | −5.06e-6 | −1.36e-5 | −5.07e-6 | (recipe failed) |

So the "×1.8 / ×2.7 larger phase error with s = 2" of the first verdict is true only for a recipe
built at Δ = 1 (non-dimensional path), not for recipes built at the physical spacing.

Time marching (`suppOrderMarch.jl`, log `suppOrderMarch.log`, table
`../paper_figures/table_supplementaryOrder_march.{tex,csv}`): periodic grid, recipe built at the
physical Δx, t+1 slice solved by sparse LU, u exact at the first two steps, 5 periods,
Δt = 0.18 Δx/c, absolute RMS error of u at the end (raw). Cases: free plane wave (homogeneous,
f = 0: pure dispersion), forced manufactured solution (homogeneous) and heterogeneous
(`same_wave_phase0`). s = 2 / s = 0 error ratio: 1.000–1.008 in every case at 5, 10 and 20 ppw.
Observed orders ≈ 4.0 (1-D all cases, 2-D homogeneous) and 2.9 (2-D heterogeneous), the same for
both s. The free-wave error agrees with the von Neumann phase error (1-D, 20 ppw:
2π·5·2.0e-5/√2 ≈ 4.5e-4 vs 4.52e-4 measured).

**Verdict:** s = 2 kills no extra error. Built at the physical spacing it gives the same solution
as s = 0 (within 1 %); built at Δ = 1 it is slightly worse (phase error ×1.8–2.7 at 20 ppw).
Keep s = 0: it is the GT98/TG2000 operator exactly and does not depend on the grid spacing.

Side finding: in 2-D (2DacousticTime) the Float64 recipe build fails at Δx = 0.01
(Δt ≈ 9e-4) for both s = 0 and s = 2: "hierarchical Taylor constraints were not preserved"
(src/motorsOPT/others.jl). The Δ = 1 + rescale path avoids it. Not touched (src/).
