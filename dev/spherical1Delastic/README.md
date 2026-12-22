# dev/spherical1Delastic — spherically symmetric Earth (DSM-type, radial grid × spherical harmonics)

Stages in `stages/` (run with `run.jl`), versions in `codeVersions.jl`. Benchmarks of the CMAME paper (Section "Spherically-symmetric
planet"): moment tensor (Mrr, Mrθ, Mrφ, Mθθ, Mθφ, Mφφ) = (1.0, 0.6, −0.8, −0.3, 0.4, −0.7) × 1e25 dyn·cm (1e18 N m), PREM
(Dziewonski and Anderson 1981), f ≤ 0.05 Hz.

## Planned (N. Fuji, 22 Dec 2026): source next to a discontinuity
Out of scope for the CMAME paper, to be developed next. The source redistribution Γ is centred on the node; when its stencil
straddles a discontinuity (e.g. a source at 590 km, next to the 660 km discontinuity at the grid spacings used), the accuracy drops
(paper, Section 4, source at 590 km). To do: an off-centred (one-sided) redistribution, i.e. the moments of the source on each side
of the discontinuity with the stencil of the material where the source lies, as for the cut-cell rows; check against the exact
δ / δ' tests of stage p6 and against TIPSV/TISH in quadruple precision, for sources at 0.1 to 2 grid spacings from 660 km.
