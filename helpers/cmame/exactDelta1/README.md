# exactDelta1 — exact-fraction recipes on the dimensionless grid (16 Dec 2026)

Plan: revive the purely symbolic option of `makeOPTsemiSymbolic` now that Δ is
non-dimensionalised (owner's request of 13 Dec, approved for src/ on 16 Dec).

## What changed in src/ (commit "makeOPTsemiSymbolic: opt-in exactRational mode")
* `src/motorsOPT/makeOPTrecette.jl`: keyword `"exactRational" => true` (default
  false). Requires Δ = 1 in every coordinate and
  `taylorInverseMode = :hierarchical_constrained`; forces the CPU backend and does
  the contraction (`windowContraction!`) in `Rational{BigInt}`.
* `src/motorsOPT/others.jl`: `TaylorCoefInversion` gains an `"exact_rational"`
  branch: `exactTaylorCoefInversion`, `exactHierarchicalTaylorPseudoInverse`
  (same exact-row selection as the Float64 version, Moore–Penrose inverse through
  an exact rank factorisation, supplementary fit with the orthogonal projector onto
  null(A_exact), which equals the minimum-norm SVD correction), `exactPseudoInverse`,
  `exactRationalFromFloat`.
* The 1-D integrals ∫W Y Y K K come from Symbolics with floating constants, so they
  are turned into fractions by rational reconstruction (`exactRationalFromFloat`:
  smallest-denominator fraction within 1e-11 relative, accepted only if the
  denominator is ≤ 1e5; it is then unique, hence exact). Everything after that is
  exact arithmetic.
* Default path untouched: the Float64 recipes of 24 cases (FD3/FD5, OPT3/5/7, the
  OPT5/OPT7 hat components of the mixed test functions, 1-D Poisson and 1-D SH
  frequency heterogeneous, 2-D acoustic time, GT95/GT98/TG2000 homogeneous) are
  bit-identical before/after (`recipeSnapshot.jl`, `snapshot_compare.log`).
* Cost: exact GT recipes take 0.3–22 s (first one includes compilation).

## Results (`gtExactTable.jl`, log `gt_exact.log`, table `../paper_figures/table_GT_exact.tex`)
3 points in space (and time), hat test functions, Δ = 1. Exact values converted to
Float64 agree with the Float64 recipes to ≤ 2.2e-15.

| operator | equation | supplementaryOrder 0 | supplementaryOrder 2 |
|---|---|---|---|
| GT95 | 1DsismoFreqHomo | identical: mass ρω²(1,10,1)/12, stiffness μ(1,−2,1) | identical |
| GT98 Eq. (18) | 1DsismoTimeHomo | identical: (1,10,1)/12 ⊗ (1,−2,1) | **not** identical (e.g. 361/4350 instead of 1/12, 1814/2175 instead of 5/6) |
| TG2000 Eqs. (23)–(25) | 2DacousticHomoTime | identical: (1,10,1)⊗(1,10,1)⊗(1,−2,1)/144 etc. | not run |

So the identity with GT98 needs supplementaryOrder = 0 (the old paper text was
right; `scripts/compareTakeuchiGellerRecette.jl` also passes 0 to GT98 and TG2000 —
only its default argument is 2). With 2, the extra Taylor terms of the
space–time stencil (x²t, xt², x²t², …) are fitted by least squares and change the
mixed coefficients. GT95 (space only, 3 points) has no such extra freedom.

Note: the GT95 reference is Geller & Takeuchi (1995) eq. (3.31), confirmed by the
owner on 16 Dec. Fractions: mass ρω²Δx(1,10,1)/12, stiffness μ(1,−2,1)/Δx, shown at
Δx = 1. The normalisation as written in GT95 eq. 3.31 is still to be cross-checked by
the author (comment line in table_GT_exact.tex).
