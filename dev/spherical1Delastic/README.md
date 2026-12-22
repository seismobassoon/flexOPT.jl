# dev/spherical1Delastic — spherically symmetric Earth (DSM-type, radial grid × spherical harmonics)

Stages in `stages/` (run with `run.jl`), versions in `codeVersions.jl`. Benchmarks of the CMAME paper (Section "Spherically-symmetric
planet"): moment tensor (Mrr, Mθθ, Mφφ, Mrθ, Mrφ, Mθφ) = (1.0, −0.3, −0.7, 0.6, −0.8, 0.4) × 1e25 dyn·cm (1e18 N m), PREM
(Dziewonski and Anderson 1981), f ≤ 0.05 Hz.

## Planned (N. Fuji, 22 Dec 2026): source next to a discontinuity
Out of scope for the CMAME paper, to be developed next. The source redistribution Γ is centred on the node; when its stencil
straddles a discontinuity (e.g. a source at 590 km, 10 km above the 600 km discontinuity of PREM), the accuracy drops
(paper, Section 4, source at 590 km). To do: an off-centred (one-sided) redistribution, i.e. the moments of the source on each side
of the discontinuity with the stencil of the material where the source lies, as for the cut-cell rows; check against the exact
δ / δ' tests of stage p6 and against TIPSV/TISH in quadruple precision, for sources at 0.1 to 2 grid spacings from 600 km.

## Order of the moment tensor (N. Fuji, 22 Dec 2026)
`pointSource(M=...)` reads by default the diagonal first, (Mrr, Mθθ, Mφφ, Mrθ, Mrφ, Mθφ), as in the DSM codes;
`order=:upper` keeps the former order (Mrr, Mrθ, Mrφ, Mθθ, Mθφ, Mφφ) for those used to it (the SGT code of
spherical1DelasticKernel and VsQsCMBglobal passes it, its rotated tensors being row-wise; stage literals are read by `momentTensor(...)`). Check: the same source given in
both orders gives identical pole coefficients (l ≤ 5).
`momentTensor(M; order)` does the reading (also for the stage literals k1, k3, k4, k5, v1). Bitwise check (22 Dec 2026,
`checkMomentOrder.jl`, PREM, source 500 km, DSMconv h = 20 km, f ≤ 0.01 Hz): the spectra ur, uθ, uφ (33 frequencies × 17
stations) of the old code (old order) and of the new one (new order) are identical bit for bit.
Full check (22 Dec 2026, `checkMomentOrderFull.jl`): p8 example (PREM, 500 km, OPT5 h = 10 km, Γ source, lmax = ωR/2.5 + 250,
i.e. 411 at 0.01 Hz), old order (`order=:rowwise`, old tuple) and new default in the same pass: max |old − new| = 0 on ur, uθ, uφ
(33 frequencies × 17 stations), bitwise identical.

## Stiffness and mass recipes: ω² out of the recipe (N. Fuji, 22 Dec 2026)
The node ω²ρr² of the full equations is a product of two recipe variables, not affine, so the numerical (affine) recipe
could not be built. Now (`lib/stiffnessMass1D.jl`) every zone kind (SH, P-SV, fluid) has two famousEquation entries
without ω: the stiffness K (the terms at ω = 0) and the mass M (ρr²·u; κr²·q for the fluid), each affine in its own
materials, so both recipes are numerical end to end. `flexOPTZoneBasis` builds T from M and H0, Hk, HΛ from K (same
near-boundary rows); the operator is assembled per frequency as in the DSM, A(Ω, l) = Ω²T + H0 + k Hk + Λ HΛ
(`elasticOperator`, unchanged). The full entries with ω stay, symbolic, as the reference, for the SH-only legacy stages
(step2/3/3b, p7) and for the source recipe Γ (`1DsphericalSH_TI_Freq_src`, whose LHS is not used); `shRecipe` picks
`recipeForm` by equation (`OMEGA_EQUATIONS`); the SPH_RECIPE_FORM workaround is gone.
src: one line only (with N. Fuji's OK), a clear error in `makeOPTrecette.jl` when affine and non-affine weak-form terms are
added (formerly a MethodError Num + AffineCoefficientRecipe).
Checks (`checkStiffnessMass.jl`):
* recipes: K + Ω²M vs the cached symbolic full recipe, random materials and Ω (3 draws each), SH, P-SV, fluid × OPT3, OPT5,
  interior and near-boundary recipes: max relative difference 6.3e-16;
* basis matrices T, H0, Hk, HΛ of every PREM zone (h = 10 km), OPT3 and OPT5, new vs former (`lib/oldZoneBasis.jl`): 6.5e-16;
* spectra of the 500 km example (OPT5 h = 10 km, Γ source, full l, f ≤ 0.01 Hz, 17 stations): max |former − new| / max|u|
  = 3.5e-12 (ur), 1.8e-12 (uθ), 8.6e-13 (uφ): round-off of the bases amplified by the solves (not bitwise: the affine
  coefficients sum in another order than the symbolic ones);
* dev/numericRecipe (2-D elastic OPT3, OPT5): affine = symbolic to 2.2e-16 (unchanged).
