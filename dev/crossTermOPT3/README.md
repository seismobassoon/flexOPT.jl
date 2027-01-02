# crossTermOPT3 — fourth-order cross terms for the elastic OPT3 operator, 2-D P-SV and 3-D (Claude, Jan 2027)

Status: in `src/motorsOPT/crossTermOPT3.jl` since 1 Jan 2027 (approved by N. Fuji), loaded by flexOPT, called by nothing: present results are unchanged.

**For a simulation use `helpers/cellOPT3.jl`** (2 Jan 2027): same operator, written as an energy cell by cell, with the free surface in cut
cells (ghosts σ·n = 0) and attenuation. K and M added to the OPT3 rows of `src/`, as below, grow over long marches: next section.

## Use
```julia
using flexOPT; const CrossTermOPT3 = flexOPT.CrossTermOPT3
C = CrossTermOPT3.correction((ρ, λ, μ), h)          # values at the nodes, h = (Δx, Δz) or (Δx, Δy, Δz)
M .+= C.M;  K .+= C.K                               # per unit volume: (-ω² M + K) ũ = Γ f'
f' = CrossTermOPT3.source(C, f);  u = CrossTermOPT3.field(C, ũ)
```
Same lines in frequency and in time. The last line is part of the scheme: with K and M alone the velocities are of order 4, but
an error of order h² stays in the amplitudes.

| file | content |
|---|---|
| `src/motorsOPT/crossTermOPT3.jl` | the correction; needs nothing else from flexOPT |
| `opt3.jl` | K, M, Γ of plain OPT3 from the recipe of `src/` (read only), for the tests |
| `test.jl [dim] [supplementaryOrder]` | all the tests (about one minute) |
| `helpers/cellOPT3.jl` | the cell form: free surface, attenuation, march |
| `growth.jl` | growth over long marches, rows of `src/` and cell form |
| `helpers/cellOPT3Interfaces.jl` | several bodies: solid-solid (Nitsche), solid-water (u-χ) |
| `interfaceCells.jl`, `contacts.jl` | its accuracy, its stability |
| `interface.jl` | oblique wave on an interface, solid or water, exact solution |
| `surface.jl` | Rayleigh packet, elastic or viscoelastic, exact solution |
| `hill3D.jl`, `figureHill.jl` | Gaussian hill against SPECFEM3D |
| `march.jl` | 2-D traces at Vp/Vs = 4.33 against the exact ones |

## Long marches, free surface, attenuation: `helpers/cellOPT3.jl`
```julia
include("helpers/cellOPT3.jl"); include("helpers/ghostFreeSurface.jl")          # the second one for _ghostFootPoint
s = CellOPT3.system((ρ, λ, μ), φ, (x, z); foot=(p, h) -> _ghostFootPoint(φ, p, h), relaxation=[(Δλ₁, Δμ₁), ...])   # φ <= 0: solid
CellOPT3.march(s, dt, steps; rates, source=m -> ricker(m * dt) .* s.force(f), each=(m, ũ) -> (u = s.field(ũ); ...))
```
Implicit march (conjugate gradients, 8 to 14 iterations per step at Courant 0.3), on the CPU only. Equal spacings. `cross=false`: plain OPT3.

**Why another form.** The OPT3 rows of `src/` are not exactly symmetric in a variable medium, nor in cut rows. Growth per step at Courant 0.4, from
the eigenvalues (`growth.jl rows`, 2-D / 3-D); reported first by the errorFWI project:
| medium | OPT3 rows | with `CrossTermOPT3` |
|---|---|---|
| smooth, Vp/Vs √3 | 1.5e-4 / 2.6e-5 | 1.4e-4 / 7.3e-5 |
| smooth, Vp/Vs 4.33 | 3.1e-4 / 1.1e-6 | 3.4e-4 / 1.7e-4 |
| random at every node, Vp/Vs 4.33 | 1.5e-3 / 1.6e-3 | 9.8e-4 / 1.4e-3 |
| water over soft sediment | 0 / 0 | **1.0e-3 / 2.8e-3** |

With a free surface in cut rows, Vp/Vs = 4.33, OPT3 itself already diverges within 3 wavelengths (tilt 20°), with or without the cross terms.

**What the cell form guarantees.** K and M are symmetric; K >= 0 and M > 0 in the 28 cases of `growth.jl cells calm`, with and without the cross terms (smooth, random, jump, water, box or tilted
surface, Vp/Vs √3 and 4.33), so nothing can grow below Courant 0.63 (0.74 without the cross terms; 2-D: 0.68 and 0.87). 12,000 steps from noise, 2-D and
3-D, relief and water: the energy of the last 1000 steps is below that of the first 1000 (`growth.jl march`).
In 2-D, M > 0 holds cell by cell. In 3-D above Vp/Vs = √3 it does not: next to a boundary or a contrast only part of the correction is kept (`correctedPart`; 55 % at 4.33).
The threshold of contrast (1.25) was tested, not proved.

**Accuracy.** Interior, homogeneous: the rows of `src/` to 1e-14, hence the orders below. Cells cut by the surface do not have the correction.
| raw difference | OPT3 | corrected |
|---|---|---|
| Rayleigh packet, Vp/Vs √3, 12 / 24 points, flat | 30.9 / 8.7 % | 20.5 / 5.6 % |
| same, tilt 20° | 33.6 / 9.1 % | 22.1 / 5.6 % |
| Vp/Vs 4.33, flat | 70 / 30 % | 16 / 4.4 % |
| Vp/Vs 4.33, tilt 20° | 107 / 41 % | 38 / 8.6 % |
| Vp/Vs √3, Q = 30, 12 points, flat / tilt 20° | 29.9 / 32.4 % | 19.7 / 21.0 % |
| 3-D Gaussian hill against SPECFEM3D, 500 m, receivers 4 / 1 km deep | 17.7 / 18.6 % | 5.4 / 7.5 % |
| same, Q = 50 | 16.7 / 17.6 % | 5.1 / 6.9 % |

(Rayleigh: 3 wavelengths, exact solution, `surface.jl`. Hill: `hill3D.jl`, `figureHill.jl`; with Q the SPECFEM3D record is continued to complex frequencies.)

**One single body across an interface is not enough.** `CellOPT3.system` takes the materials at the nodes, no interface condition. Oblique S wave on a plane interface, exact solution, 10 / 20 / 40 / 80 nodes per
shortest S wavelength, interface on a row of nodes (`interface.jl`, also between nodes, rows of `src/`, symmetrised rows):
| | rows of `src/` | cell form | cell form, corrected |
|---|---|---|---|
| no jump | 10.7 / 2.4 / 0.60 / 0.15 % | the same | 0.069 / 0.004 / < 0.001 % |
| solid, Vs 1 → 0.6 | 4.3 / 4.0 / 2.1 / 1.1 % | 4.5 / 4.1 / 2.2 / 1.1 % | 12.9 / 6.2 / 2.6 / 1.2 % |
| soft solid (Vp/Vs 4.25), then water | 123 / 79 / 60 / 47 % | 131 / 80 / 61 / 48 % | 108 / 72 / 62 / 48 % |
| rock, then water | 19 / 11 / 7.6 / 5.1 % | 20 / 10 / 6.2 / 3.2 % | 22 / 11 / 6.5 / 3.3 % |

Solid-solid: order 1 in all forms, and the cross terms bring nothing once the jump dominates. Soft solid-water: order 0.5 (still 25 % at 320 nodes), **not usable, whatever the
form**: nodes welded across the contact forbid the slip of the fluid. So give each body its own unknowns:

### Interfaces: `helpers/cellOPT3Interfaces.jl`
```julia
s = CellOPT3.coupled((x, z), [(; kind=:solid, material=(ρ1, λ1, μ1), level=φ), (; kind=:water, material=(ρ2, κ2), level=(p...) -> -φ(p...), surface=top)], [(1, 2, φ)])
CellOPT3.march(s, dt, steps; source=m -> ricker(m * dt) .* s.force(1, f), each=(m, x) -> (u, χ = s.fields(x); ...))
```
Cut cells on both sides. Solid-solid: symmetric Nitsche, put in the energy itself (not rows symmetrised afterwards, which loses the balance of the interface terms).
Solid-water: χ with ρ u = ∇χ, p = -χ̈, as in `src/cutCells`; the conditions are natural, no penalty. The cross terms are left out within one cell of the contact (`clear=1`):
up to the contact (an earlier try) the error is of order 1.

Same oblique wave, 10 / 20 / 40 nodes, error in the solid below / in the body above, worst of four interfaces (flat on a node, flat at 0.5, 7° and 20°), `interfaceCells.jl`:
| | plain OPT3 | with the cross terms |
|---|---|---|
| solid, Vs 1 → 0.6 | 5.1 / 1.5 / 0.37 %, 8.3 / 2.4 / 0.60 % | 2.1 / 0.44 / 0.10 %, 3.0 / 0.63 / 0.15 % |
| soft solid (Vp/Vs 4.25), then water | 137 / 38 / 9.5 %, 261 / 61 / 15 % | 9.6 / 1.5 / 0.16 %, 14 / 2.3 / 0.30 % |

Order 2 or better everywhere. Viscoelastic solid under water, 7°: 10.0 / 1.6 / 0.20 %.
`contacts.jl`: exact fields across a sloping plane are reproduced to rounding, 2-D and 3-D (this is the only accuracy test in 3-D); ω² real and >= 0 in 84 cases (2-D and 3-D, rock, soft
sediment, water, slopes, slivers, random materials), stable up to Courant 0.59 (welded, penalty 10) and 0.72 (water); 12,000 steps from noise without growth, 2-D and 3-D, relief and free surface.
Not written: attenuation at a welded contact (refused with an error), water with a sloping free surface, two contacts that meet.

**Limit: order 2 along a free surface**, so the gain on a pure Rayleigh wave is only 1.5 at Vp/Vs √3, and the cut rows of `src/` are then better on a short run (12 points: 17.7 %
flat, 15.4 % tilted, without the cross terms). The bulk error is corrected, a surface term of order h² is left. Not done: absorbing edges in a real case, GPU, explicit march.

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
- Not tested: absorbing edges, GPU, anisotropy, OPT5.

## Against the prototypes of 23-24 Dec (`dev/matrixFree3D/hetero/`, worktree `recursing-cray`, not in git)
- Same K and M coefficients as `surface/crossFix.jl`, `surface/crossCells.jl` and `srcProposal/crossTerms` (equal spacings, isotropic).
- New here: 2-D, unequal spacings, the source and the field inside the scheme, and the smallest moduli of the cell in K. With the mean
  moduli of the prototypes K becomes negative next to a jump of μ by 20 (2-D: growth 0.2 of ω_max).
- `autoCross/` is more general: it finds S from any equation (21 constants, Rayleigh-Bénard, induction), by a regularised fit.
  Its patch for `src/` must not be applied as it is: at Courant 0.3 it falls back to order 2, because of ε = 0.03 (its README); ε = 0.003 gives order 4 there,
  but its tests were not finished. Here α is solved exactly, without ε, for isotropic elasticity only.
