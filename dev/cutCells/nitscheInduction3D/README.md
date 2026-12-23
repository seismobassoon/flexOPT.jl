# Nitsche-OPT for 3-D induction (A-Ψ): prototype, flat and tilted interface

Entry `3DinductionAPsiFreq` (src), conductivity jump x320 on a plane (sea over rock) that cuts the cells anywhere.
Each side keeps its own A, Ψ and σ; the interface terms are built with boundary moments as in `boundaryMoments/` of the
working copy `intelligent-elgamal-3cf525`. Nothing in `src/` changes.

| File | Role |
|---|---|
| `nitscheInduction.jl` | interface terms, the two corrections below, assembly for a flat interface |
| `tilted.jl` | same for a plane tilted in x-z (nothing varies along y), exact 2-D solution; `julia tilted.jl 15 "9 17"` |
| `saut.jl`, `recup.jl` | flat interface against exact solutions; sea current when A_z and ∂_zΨ cancel |
| `adjoint.jl` | derivative with respect to σ of each side: adjoint against finite differences (flat interface) |
| `test.jl` | cut rows = volume rows when nothing is cut; static current in balance |
| `cutCellOperators_freq.jl` | copy of `src/cutCells/cutCellOperators.jl` of that working copy (accepts frequency recipes, main does not yet), loaded over the module here only |
| `resultats.txt` | outputs |

## Two corrections for the cancellation of A and ∇Ψ

In the sea m (A + ∇Ψ) can be much smaller than its two parts. OPT reads A and ∇Ψ with different errors, which the ratio
amplifies (64 in the main test).

1. `matchGradient`: on every conduction row, a small correction of the A_d column (5 nodes along d) so that the row reads
   A_d = t^p and Ψ = t^(p+1)/(p+1) alike up to p = 3.
2. `follow`: across the interface Ψ is not extended by itself; Ψ + ∫A·dl is extended, then ∫A·dl removed.

Sea current error, flat interface, N = 9 / 17 / 25 nodes: 330 / 111 / 51 % without, 50 / 2.8 / 0.8 % with both.

## Tilted interface, largest current error, m_sea |A| = 64

| Tilt | Side | σ at the nodes, N = 17 | Nitsche, N = 17 | Nitsche, N = 25 |
|---|---|---|---|---|
| 0° | rock / sea | 20 / 320 % | 7.0 / 24 % | 2.8 / 12 % |
| 15° | rock / sea | 54 / 423 % | 7.9 / 23 % | 5.6 / 7.0 % |
| 30° | rock / sea | 45 / 284 % | 6.1 / 18 % | 3.8 / 6.4 % |
| 45° | rock / sea | 26 / 61 % | 0.8 / 27 % | not run |

These are maxima over all edges, with currents varying in x and z; this exact solution is harder than the 1-D one.
With σ at the nodes the errors hardly change from N = 17 to 25 (0, 15 and 30°): 17-58 % in the rock, 270-650 % in the sea.

## Limits

- N = 9 is too coarse for the tilted case (up to 55 % in the rock).
- Flat interface, horizontal current: 2.2 / 0.12 / 0.02 % (N = 9 / 17 / 25).
- The matrix is not symmetric (26 % with the corrections, 10 % without): use its transpose for the adjoint. Checked
  against finite differences to 2e-7 for the flat interface only.
- Not done: curved floor, tilt in two directions, σ varying inside a side for the tilted case, adjoint of the tilted case,
  comparison with a known induction code, solution without LU.
