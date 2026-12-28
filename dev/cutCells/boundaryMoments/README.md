# dev/cutCells/boundaryMoments — Γ terms from the boundary moments of the recipe (20 Dec 2026)

Plan (Nobu, 20 Dec, via the project thread): build the interface terms (Nitsche consistency, symmetry, penalty)
with the SAME weights as the OPT cut rows, so that they cancel exactly the boundary term the cut rows leave out;
test in 1-D (two welded layers, convergence order), then 2.5-D (670/400/220) against the joint ghost fit and node
sampling; write the derivation as a stand-alone LaTeX draft for Nobu (boundaryMoments_note.tex). Nothing in src/.

* `boundaryMoments.jl`: `boundaryScheme(params, :flux | :value | :testgrad; axis)` (blocks of the recipe's
  weak-form groups via flexOPT._cutCellBlock with the test order lowered / raised), `boundaryRows` (contraction
  with per-cell boundary moments through flexOPT._cutCellRowsWithMoments), `cellBoundaryMoments2D` /
  `boundaryMoments2D` (moments on Γ_h = zero set of φ linear on the Kuhn triangles, i.e. the same Γ_h as the
  volume moments).
* `bar1D.jl`: 1-D OPT5 frequency bar a u − (b u')' = 0, two layers, exact solution.
  - single-side completion (cut rows − ∮ W F n) on a linear field: 9e-17 (cut rows alone 1.6e-2);
  - two layers, linear field with continuous flux: ≤ 8e-16 near Γ for γ = 2…50, Γ at 0.05/0.37/0.93 of a cell,
    with or without the symmetric term;
  - convergence (b_B/b_A = 3, ρ_B/ρ_A = 1.5): order 4.6–5.2, 7e-5 at 32 points per wavelength (γ = 10), against
    order ~1 (1.3e-2) for node-sampled materials. The symmetric term changes nothing measurable.
* 2.5-D (`dev/spherical25D_dec2026`, `build25DLayered(…; weld = :bm)`, SPH25_WELD=bm): consistency + penalty
  (no symmetric term yet). Static exact test (lame_check.jl, SPH25_KEEPKAPPA=1: same κ, μ jumps, u = α x):
  with the default ghost band (3 cells) both the boundary-moment terms and the joint fit stay at 1e-5–2e-4 near
  Γ; with SPH25_BAND=5: 1e-15 median, 1e-13 at 90 % (a few rows at 1e-5). **The default band of
  flexOPT.GhostFit (3) is too narrow for OPT5 rows in 2-D** (a row node can be √2 outside the material and its
  stencil reaches 2 more cells in each direction, i.e. up to 3√2 ≈ 4.2); this concerns every ghost map built
  with the default (free surface, CMB, Paul's buildUChiSystem). Changing the default is a src/ change: not done.
* Ghost (continuation) degree, 1-D (bar1D.jl BM_Q): q = 4 → order 4.6–5.2; q = 3 → 2e-4 at 32 ppw; q = 2 → order
  ~3 and WORSE than node sampling up to ~20 ppw (1.0e-1 vs 3.5e-2 at 12 ppw). The 2.5-D runs so far used q = 2
  (GhostFit default): that alone explains why the cuts did not beat node sampling there.
* 2.5-D, ghost degree 4 (radius 5, σ 3, band 5) at dx 25: boundary terms 8.1 / 13.3 % and even the UNCUT run
  gets worse (6.0 / 10.5 % vs 5.7 / 5.8 % with q = 2): the raw degree-4 2-D fit degrades the free-surface and CMB
  ghosts as well (ill-conditioned extrapolation). Next: q = 3, and q = 4 with a wider radius.

## Fluid pocket in a solid, u–p, 1-D (up1D.jl, 20 Dec 2026)
solid u | fluid p | solid u, each with its own field, cut rows and LS continuation (degree 4); coupling by the
natural terms only: solid rows + ∮ W p n_s, fluid rows − ω² ∮ W u n_f, both with the recipe's value pieces and the
boundary (point) moments; no penalty needed. Interfaces at 0.37 / 0.71 of a cell, pocket two fluid wavelengths,
exact solution by transfer of (u, σ). Max error over the free nodes, ppw counted in the fluid:

| ppw_f | soft (Z_f/Z_s 0.32) u / p | water in granite (Z 0.09) u / p | air in granite (Z 2.6e-5) u / p |
|---|---|---|---|
| 12 | 1.5e-3 / 1.1e-2 | 2.9e-3 / 1.4e-2 | 8.4e-7 / 1.1e-2 |
| 16 | 7.1e-4 / 2.1e-3 | 1.5e-3 / 6.1e-3 | 4.9e-7 / 4.5e-3 |
| 24 | 2.1e-4 / 4.8e-4 | 6.2e-4 / 1.7e-3 | 2.8e-7 / 1.2e-3 |
| 32 | 8.0e-5 / 1.7e-4 | 2.6e-4 / 6.2e-4 | 1.3e-7 / 3.8e-4 |

Order 3–4 in p (the solid is oversampled since v_f < v_s); at 8 ppw a bump (near a resonance of the pocket).
Air: the solid barely feels it (free-surface-like), p converges as in the other cases; no conditioning problem in
1-D with a direct solver.

## Fluid inclusion in a solid, 2-D frequency, OPT5 (inclusion2D.jl, 20 Dec 2026)
P-SV solid (2DsismoFreqIsoHetero, u) around a circular fluid inclusion (2DacousticFreq, p), plane P wave, exact
Bessel/Hankel solution, exact total field on a 6-node rim; each side its own cut rows (side −) and plain LS
continuation (degree 3, radius 4.5, σ 2.5, band 5), transposed test side; coupling: solid rows − ∮ W p n_f
(value rows of the fluid recipe with the boundary moments B1, B2), fluid rows − ω² ∮ W u·n_f. NB rows of a vector
operator come in residual ordering (node − 1) NF + f: permute them before E' D (…) E.
* static exact test (INC_STATIC=1: ω = 0, p = 1, u = −x / 2(λ+μ)): coupled rows 4.6e-14 near Γ (0.48 without the
  coupling): the coupling is exact.
* k_f a = 6, max error / max |field|, ppw in the fluid:
  - air in granite: u 1.2e-2 / 2.2e-3 / 9.5e-4 / 2.1e-4, p 2.5e-2 / 6.7e-3 / 3.4e-3 / 1.7e-3 (8 / 12 / 16 / 24);
  - soft (ρ_f 0.6, c_f 0.7): u 2.0e-1 / 1.0e-2 / 6.9e-3 / 1.5e-3;
  - water in granite: erratic, 0.2 % … 290 %: sweeping k_f a at fixed ppw shows narrow peaks (k_f a 5.9 at 8 ppw,
    6.0 at 16 ppw) while the exact solution is smooth there → spurious eigenmodes of the discrete cut system near
    ω, moving with the position of the circle in the grid. Not the extension (degree 2/3/4, radius 3.5–6 all show
    it). Needs a stabilisation (ghost penalty or other) — theory decision for Nobu.

### Water spikes: the closed test box, not the cut cells (20 Dec 2026)
* Aggregation (INC_AGG = δ: nodes with |φ| < δ on either side become dependent — LS value from the deeper nodes,
  row added to theirs through the transposed test side): the k_f a = 5.9 spike at 8 ppw stays (96 % / 72 % with
  δ = 0.3 / 0.5). Not a small-cell effect.
* Same k_f a = 5.9, 8 ppw, box size 4a / 4.5a / 5a / 5.5a / 6a: u error 2.9 % / 44 % / 286 % / 7.5 % / 3.0 %. The
  exact total field imposed on the rim makes the box a closed cavity; near one of its eigenfrequencies the
  discretisation error is amplified. Test artefact. (Exact solution: physical n = 5 resonance of the water
  cylinder at k_f a = 6.066, broad, Q ≈ 30 — not the cause.)
* Fix of the test: complex frequency ω (1 + iε) in both the discrete system and the Bessel solution (INC_EPS).
  ε = 0.02: 8 ppw, k_f a 5.6 … 6.4: u 1.3–2.2 %, p 2–5 %, no spike.
* Bessel functions: integer orders through |n| (Amos overflows on negative orders of complex arguments); no
  Hankel evaluation within 2 cells of the centre.

### sliverAggregation, tilted case of `run.jl geometry` (pre-existing failure, src/cutCells/aggregation.jl)
`node CartesianIndex(40, 26) has no node on side minus within 2 steps`: the 20° plane, h = 0.5; the node (x 9.5,
z 4.5) is within Chebyshev distance `reach` = 1 of a cut node but 1.96 cells from the plane, i.e. 2.09 cells along
the vertical, and the diagonal leaves the grid. The default `maxSteps = reach + 1` is too short for a tilted
interface (a candidate can be up to (reach + 1)/cos θ grid steps away along the best grid direction). Fix (src, needs
Nobu's OK): default `maxSteps = reach + 2` (3-D already passes reach + 3), or grow the search until a node is found.

### Convergence with ε = 0.02 (k_f a = 6), max error / max |field|, 8 / 12 / 16 / 24 ppw in the fluid
| case | aggregation | u | p |
|---|---|---|---|
| water | none | 2.2e-2 / 4.7e-3 / 3.3e-3 / 8.6e-4 | 5.5e-2 / 6.1e-3 / 8.4e-3 / 2.1e-3 |
| water | δ = 0.3 | 1.7e-2 / 5.7e-3 / 2.8e-3 / 5.2e-4 | 2.4e-2 / 1.7e-2 / 5.1e-3 / 1.2e-3 |
| air | none | 1.2e-2 / 2.2e-3 / 9.2e-4 / 2.1e-4 | 2.4e-2 / 6.8e-3 / 3.5e-3 / 1.7e-3 |
| air | δ = 0.3 | 8.4e-3 / 2.3e-3 / 1.5e-3 / 1.8e-4 | 2.8e-2 / 6.4e-3 / 4.2e-3 / 1.5e-3 |
| soft | none | 6.6e-2 / 9.4e-3 / 4.9e-3 / 1.1e-3 | 3.4e-2 / 6.3e-3 / 4.8e-3 / 1.3e-3 |
| soft | δ = 0.3 | 5.6e-2 / 9.7e-3 / 3.1e-3 / 8.6e-4 | 2.6e-2 / 6.4e-3 / 3.0e-3 / 1.1e-3 |
Order ~3 on u, ~2–3 on p; the largest errors sit next to Γ. Aggregation (δ = 0.3) gains 20–40 % at 24 ppw, not
more: with LS ghosts + transposed test side + exact boundary-moment coupling the cut system is already stable.
