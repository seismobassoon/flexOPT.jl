# crossTermOPT3 — fourth-order cross terms for the elastic OPT3 operator, 2-D P-SV and 3-D (Claude, Jan 2027)

Status: tested in `dev/`; `src/` is not modified. Proposed change of `src/`: last section, waiting for N. Fuji.

## Use
```julia
C = CrossTermOPT3.correction((ρ, λ, μ), h)          # values at the nodes, h = (Δx, Δz) or (Δx, Δy, Δz)
M .+= C.M;  K .+= C.K                               # per unit volume: (-ω² M + K) ũ = Γ f'
f' = CrossTermOPT3.source(C, f);  u = CrossTermOPT3.field(C, ũ)
```
Same lines in frequency and in time. The last line is part of the scheme: with K and M alone the velocities are of order 4, but
an error of order h² stays in the amplitudes.

| file | content |
|---|---|
| `crossTermOPT3.jl` | the correction, no dependence on flexOPT |
| `opt3.jl` | K, M, Γ of plain OPT3 from the recipe of `src/` (read only), for the tests |
| `test.jl [dim] [supplementaryOrder]` | all the tests (about one minute) |
| `march.jl` | 2-D traces at Vp/Vs = 4.33 against the exact ones |

## The error, in terms of Taylor coefficients
With a = λ+2μ, b = λ+μ, c = μ, L = K - ω²M the exact symbol and X = Σ k_d² h_d²: every term of OPT3 comes out as itself times
(1 - X/12), except the cross term between u_i and u_l, which has (k_i² h_i² + k_l² h_l²)/6 for its two directions. What is left is
E_il = -b k_i k_l (k_i² h_i² + k_l² h_l²)/12: order 2.

On the points -1, 0, 1 the monomial x³ equals x. So xz, x³z and xz³ have the same nodal values, and the only 3 × 3 stencil that is odd in
x and in z is the four corners; consistency fixes its weight. **As long as the Taylor coefficients of u_i are read from the nodal
values of u_i alone, no order of priority in the inverse, and no test function, can separate them.** (Same conclusion on 23 Dec in
`hetero/crossTerm/README.md`.) One more freedom is needed: the other component.

## The correction as a choice of priorities
Let the Taylor expansion of u_i, and the test function of equation i, also use the nodal values of the other components:
u = (1 + Sᵀ) ũ, weights (1 + S), S_il = α_il k_i k_l (i ≠ l). To order h² the operator becomes L + Q L + L Qᵀ with Q = -X/24 + S. Then:
1. first, as now: consistency, all the monomials of the derivatives of the equation;
2. second, as now: the common factor 1 - X/12 (Geller & Takeuchi);
3. third, new: the monomials that 3 points cannot hold, k_i³ k_l and k_i k_l³, must vanish. Two equations, two unknowns per pair:
   c α_il + a α_li = -b h_i²/12,  a α_il + c α_li = -b h_l²/12, hence α_il = [-b (h_i² + h_l²)/(a + c) + h_i² - h_l²]/24;
4. last: what this choice produces on monomials that do fit on 3 points is simply added to the operator:
   - K_ii: 2 α_io b k_i² k_o² for each o ≠ i;
   - K_il: k_i k_l k_o² [b (α_io + α_lo) + c (α_il + α_li)] (3-D, o the third direction);
   - M_il: ρ (α_il + α_li) k_i k_l.

What is given up: the nodal unknown is ũ, not u (they differ by h², `field` gives u), and the coefficients depend on λ/μ, so they are not one
fixed table at Δ = 1 times the moduli. In a recipe this means extra material fields (α b, α c, α ρ), or the separate step used here.
The building of the recipe itself has NOT been rewritten this way. Checked with sympy, 2-D and 3-D, unequal spacings: E + (terms of 4) = Q L + L Qᵀ exactly.

The terms are written per cell of 2^D nodes, medium uniform in the cell: symmetric for any medium, and nothing to add at the edge of the grid.

## Results (recipe of `src/` itself, `test.jl`: 2-D 55 + 36, 3-D 55 + 36 tests pass)
Vp/Vs = 4.33, homogeneous, 10 / 20 / 40 nodes per S wavelength, `supplementaryOrder = 0`, worst direction:
| | OPT3 | corrected |
|---|---|---|
| 2-D, S velocity | 13.7 / 3.6 / 0.91 % | 0.039 / 0.0025 / 0.00016 % (order 4) |
| 3-D, S velocity | 13.7 / 3.6 / 0.91 % | 0.157 / 0.010 / 0.00063 % (order 4) |
| 2-D, response to a force, at 10 | 41 % | 0.25 % (3.2 %, order 2, without `source` and `field`) |

- Same orders at Vp/Vs = √3, 3, 6 and with unequal spacings, (1, 0.6) and (1, 0.8, 0.6).
- `supplementaryOrder = 2` (the usual setting): a small error of order 2, which depends on Δt, is left: 2-D 13.7 → 0.061 % at 10 nodes, order about 2.4.
- 2-D traces, 42 cells of propagation, 10 nodes per S wavelength, raw L2 misfit: 72.4 % → 2.4 % (explicit march with 2 corrections: 2.4 %).
- Smoothly variable medium: **order 2 remains** in 2-D, error 8 to 11 times smaller (n = 16, 32, 64: 7.1 / 2.0 / 0.52 % → 0.91 / 0.19 / 0.047 %).
  3-D (n = 8, 12, 16): 29 / 16 / 10 % → 17 / 4.3 / 1.6 %; these grids are too coarse to give an order.
- M stays positive (smallest eigenvalue over the largest of ρ: 2-D 0.45, 3-D 0.33). The time-step limit is not reduced.

## Limits
- Jumps of μ by 20 between two nodes: no better than plain OPT3, which itself is slightly non-symmetric there. In 3-D, layer with
  Vp/Vs = 6, the correction adds a growth (imaginary part 2e-2 of ω_max, plain OPT3 2e-8); jumps by 4 show none. Such jumps belong to cut
  cells with Nitsche: give `active = cell -> false` there.
- Not tested: free surface, cut cells, Nitsche, absorbing edges, GPU, attenuation, anisotropy, long marches, OPT5.

## Against the prototypes of 23-24 Dec (`dev/matrixFree3D/hetero/`, worktree `recursing-cray`, not in git)
- Same K and M coefficients as `surface/crossFix.jl`, `surface/crossCells.jl` and `srcProposal/crossTerms` (equal spacings, isotropic).
- New here: 2-D, unequal spacings, the source and the field inside the scheme, and the smallest moduli of the cell in K. With the mean
  moduli of the prototypes K becomes negative next to a jump of μ by 20 (2-D: growth 0.2 of ω_max).
- `autoCross/` is more general: it finds S from any equation (21 constants, Rayleigh-Bénard, induction), by a regularised fit.
  Its patch for `src/` must not be applied as it is: at Courant 0.3 it falls back to order 2, because of ε = 0.03 (its README); ε = 0.003 gives order 4 there,
  but its tests were not finished. Here α is solved exactly, without ε, for isotropic elasticity only.

## Proposed change of `src/` (NOT applied)
`srcProposal.patch`: one new file, `src/motorsOPT/crossTermOPT3.jl` (this module), and one `include` line in `src/flexOPT.jl`. Nothing calls it: every present
result is unchanged. Apply with `git apply dev/crossTermOPT3/srcProposal.patch`.
