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
`order=:rowwise` keeps the former order (Mrr, Mrθ, Mrφ, Mθθ, Mθφ, Mφφ) for those used to it (the SGT code of
spherical1DelasticKernel and VsQsCMBglobal passes it, its rotated tensors being row-wise). Check: the same source given in
both orders gives identical pole coefficients (l ≤ 5).
