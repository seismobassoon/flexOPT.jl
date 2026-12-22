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
Spherical recipes: `recipeForm` = :symbolic by default (SPH_RECIPE_FORM), because the numerical default of da70aee fails on the
spherical weak form (makeOPTrecette.jl:296 adds a symbolic term to an affine one). The src fix awaits N. Fuji's OK.
Planned (N. Fuji, 22 Dec 2026): the src fix of makeOPTrecette.jl:296 (mixed symbolic/affine weak-form terms) this afternoon,
after the submission; until then the dev workaround (symbolic spherical recipes) stays.
