# opt2 — OPT2 on first-order equations (16 Dec 2026)

Owner's request (13 & 16 Dec): a first-order equation ("advection or so") to show OPT2, as the
Poisson equation does for the second-order case; external review §4 (Commentaires CMAME):
node-centred vs midpoint-centred test function. No src/ change.

## Files
* `opt2_equations.jl` — loads flexOPT and adds three first-order equations to the gallery by
  method extension of `flexOPT.famousEquation` (src/motorsOPT/famousEquations.jl untouched):
  `1DadvectionHomo` (u' = f), `1DadvectionHetero` ((a u)' = f), `1DacousticFirstFreq`
  (iωρv = −p', iωK⁻¹p = −v' written with q = i v as ωρq + p' = f₁, ωsp − q' = f₂, s = 1/K).
  `opt2_recipe(eq, P, :FD|:OPT; exact)` = makeOPTsemiSymbolic at Δ = 1, supplementaryOrder 0.
* `opt2_reference.jl` — independent exact-rational implementation of the 1-D OPT principle
  (Lagrange reconstruction of degree P−1 of u and a, products integrated exactly, box or hat
  test, hat centre and clipping free). It reproduces **every** flexOPT recipe used here
  (FD2, OPT2-ν, FD3, OPT3 × 3 equations, all coefficients identical as fractions; checked at
  each run, see `recipes.log`), and provides the two variants flexOPT cannot build without a
  src/ change (below).
* `opt2_study.jl` — recipes, periodic assembly (A(ωh) U = h Γ F), manufactured solutions,
  N = 16…1024 (= points per wavelength of the base field), residual and solution error
  (absolute, raw max norm), null spaces, homogeneous symbols / dispersion.
  Output `recipes.log`, `opt2_results.csv`, `opt2_dispersion.csv`. ≈ 2 min on the Mac.
* `opt2_figure.jl` — `../paper_figures/fig_opt2.{pdf,png}`, `table_opt2.{tex,csv}`.

Solution error: least-squares solve; where the periodic operator has a null space (u' = f:
constants; (a u)' = f: ≈ 1/a; plus the odd–even mode for 3-point central schemes) the
null-space component is fitted to the exact solution, i.e. the error is measured modulo the
null space. Residual = max|A u_exact − hΓf| / (h ΣΓ) (truncation error in units of f).

## Schemes (Δ = 1, offsets relative to the row node ν; A multiplies u, Γ multiplies f)
| scheme | test function | u' = f: A ; Γ | (a u)' = f: flux Dm[m,k] (u_m a_k) |
|---|---|---|---|
| FD2 (flexOPT strong, orderB = −1) | box on [ν, ν+1] | (−1, 1) ; (1/2, 1/2) | diag(−1, 1) |
| OPT2-ν (flexOPT, current) | hat on ν **clipped to [ν, ν+1]** | (1/2, 1/2) ; (1/3, 1/6) | [1/3 1/6; 1/6 1/3] |
| OPT2-ν full hat (reference) | hat on ν, support [ν−1, ν+1], extrapolated reconstruction | (−1, 1) ; (1, 0) | [−2 1; 1 0] |
| OPT2-μ (reference) | hat on μ = ν+½, support [ν−½, ν+3/2] | (−1, 1) ; (1/2, 1/2) | diag(−1, 1) |
| FD3 (flexOPT strong) | box on [ν−1, ν+1] | (−1, 0, 1) ; (1/3, 4/3, 1/3) | diag(−1, 0, 1) |
| OPT3 (flexOPT weak) | hat on ν | (−1/2, 0, 1/2) ; (1/12, 5/6, 1/12) | [−1/4 −1/4 0; −1/4 0 1/4; 0 1/4 1/4] |

Mass ∫W a u (acoustics), M[m,k]: FD2 [1/3 1/6; 1/6 1/3]; OPT2-ν [1/4 1/12; 1/12 1/12];
OPT2-ν full [7/6 −1/6; −1/6 1/6]; OPT2-μ [5/12 1/12; 1/12 5/12];
FD3 [4/15 2/15 −1/15; 2/15 16/15 2/15; −1/15 2/15 4/15];
OPT3 [7/120 1/20 −1/40; 1/20 11/15 1/20; −1/40 1/20 7/120]. (All in `recipes.log`.)

## Results (`recipes.log`, table_opt2, fig_opt2)
Observed order of the max nodal error between N = 256 and 1024:

| scheme | u' | (au)' same λ | (au)' λ/3 | acoustics hom. | acoustics het. | null space (adv.) | phase err. 5 / 10 ppw |
|---|---|---|---|---|---|---|---|
| FD2 | 2.00 | 2.00 | 2.00 | 2.00 | 2.00 | 1 | 1.6e-1 / 3.4e-2 |
| OPT2-ν (clipped, current) | — | — | — | — | — | 1 | inconsistent |
| OPT2-ν full hat | 1.00 | — (O(1) error) | 1.01 | 1.00 | 1.00 | 1 (0 hetero) | 6.0e-1 / 3.1e-1 |
| OPT2-μ | 2.00 | 2.00 | 2.00 | 2.00 | 2.00 | 1 | 1.6e-1 / 3.4e-2 |
| FD3 (box/Simpson) | 4.00 | 4.00 | 4.00 | 4.00 | 4.00 | **2** | 1.7e-2 / 9.0e-4 |
| OPT3 | 2.00 | 2.00 | 2.00 | 2.00 | 2.00 | **2** | 1.4e-1 / 3.4e-2 |

## Verdict
1. **External review §4 verified.** With linear reconstruction and a symmetric normalised hat:
   centred on the node, the scheme is (u_{j+1} − u_j)/h = f_j, first order (residual and error);
   centred on the midpoint, (u_{j+1} − u_j)/h = (f_j + f_{j+1})/2, second order. For (a u)' the
   midpoint hat gives the conservative flux difference (a_{j+1}u_{j+1} − a_j u_j)/h, again
   second order, also for the λ/3 coefficient. The node-centred full hat gives a
   non-conservative flux [(a_{j+1} − 2a_j)u_j + a_j u_{j+1}]/h whose discrete null space does not
   match the continuous one (1/a): the error stays O(1) for the smooth coefficient.
2. **The current flexOPT OPT2 (hat on ν clipped to the 2-point stencil, natural weak form,
   boundary flux dropped) is inconsistent for first-order equations:** A = (1/2, 1/2) is an
   average, not a derivative (A(θ=0) = 1); residual grows as 1/h and the error stays O(1).
   The clipped half-hat does not vanish at ν, so the dropped boundary term W(ν)u(ν) is the
   whole derivative. OPT2 must use the midpoint-centred hat (or keep the boundary term).
3. FD2 in flexOPT (strong form, orderB = −1) is not collocation: the "indicator" test is the
   box over the whole stencil (this is also what review §2.2 points at). On 2 points it is the
   box/trapezoid scheme; for u' and (a u)' it coincides with OPT2-μ; for the acoustic mass it
   differs (1/3, 1/6 vs 5/12, 1/12) but with the same order and the same homogeneous dispersion.
   On 3 points the box gives Simpson weights, i.e. the 4th-order compact (Padé) first derivative
   — hence FD3 is 4th order here.
4. **Odd–even modes.** 2-point schemes (FD2, OPT2-μ): A(π) = −2 ≠ 0, null space = constants
   only, no checkerboard; in acoustics M(π) = 0 so the π-mode is pushed to infinite frequency
   (ω̃h = 2 tan(θ/2), phase error θ²/12, the box-scheme dispersion), no spurious mode.
   3-point central schemes (FD3, OPT3): A(π) = 0 → a second null vector (the checkerboard) for
   u' = f and a spurious zero-frequency acoustic mode at θ = π, as expected for collocated
   central first derivatives.
5. OPT2-μ and OPT3 have the same order (2) and nearly the same dispersion for first-order
   equations; OPT2-μ uses a 2-point stencil and has no odd–even mode.

## What a flexOPT (src/) version of OPT2-μ would need — NOT done, owner's OK required
* A test-function centre at ν + ½ for even P: exactly `helpers/cmame/evenP/evenPointsTestCentre.patch`
  (src/motorsOPT/makeOPTrecette.jl, opt-in `evenPointsTestCentre`, default false), **plus** an
  unclipped integration support [ν−½, ν+3/2] (the patch keeps the clip to [ν, ν+1]; on 2 points
  the hat on ν+½ clipped to [ν, ν+1] is not the full hat). `testIntegrationBounds = (-0.5, 2.5)`
  in node units may already provide the unclipped support — to be checked once the centre option
  exists.
* Optionally the three first-order equations of `opt2_equations.jl` in src/motorsOPT/famousEquations.jl
  (currently added by method extension from this helper).

## Note on time marching (owner, 13 Dec): not done here; this is a frequency-domain/steady test.
