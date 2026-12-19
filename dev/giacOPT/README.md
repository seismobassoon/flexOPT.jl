# dev/giacOPT — the OPT recipe engine with Giac.jl instead of Symbolics.jl

Prototype, Claude-authored (18 Dec 2026), asked by T. Duretz. **src/ is not modified**:
everything lives here, in its own environment (`dev/giacOPT/Project.toml`, Giac.jl 0.14).

## Why

In `src/motorsOPT`, Symbolics.jl is used for (i) reading the PDE (`naturalWeakForm`,
`PDECoefFinder`), (ii) the 1-D moment integrals (`WYYKKIntegralPureSymbolic`:
symbolic antiderivatives, then Float64), (iii) optionally the final `Num` recipe. The
Taylor inverse and the contraction are numerical, partly because of the limitations of
Symbolics (slow symbolic inverse, no exact rationals by default, expression-tree
fragility: `Dx(Dy(u))` ≠ `Dy(Dx(u))`, coefficient extraction with `unique()` to avoid
double counting of products such as `c*κ`).

## What GiacOPT does (lib/GiacOPT.jl)

Paper equations (CMAME_v2_2026-12-17b) → code:

| step | paper | GiacOPT | exact? |
|---|---|---|---|
| PDE input | eq. 10 (flux form) | `FluxPDE`: Φ_js and R_j as Giac strings (`equations.jl`) | — |
| coefficients ϕ_m, r_m | eq. 10, 37 | `coefficientOf`: u_i := K_m in the text, evaluate at the centre (∂^m' K_m(0) = δ). The outer divergence is never expanded, so no ∇ϕ term | Giac |
| Taylor inverse C⋆ | eq. 23–29 | `hierarchicalInverse`: port of src `exactHierarchicalTaylorPseudoInverse`; exact pseudo-inverse via rref rank factorisation (`gpinv`, Giac has no `pinv`) | Giac, rational |
| test functions W | Sec. 3, eq. 38 | `bspline` (Cox–de Boor), `hat`, `dirac` (finite differences), `mixture` (weights may be **symbols**, e.g. `["1-w","w"]`) | Giac |
| reconstruction domains | Sec. 2.1.5, 2.3 | `Segment1D(a, b, nodes)`: the support of W split into parts, each reconstructed from its own local stencil (P1/Q1 elements → Galerkin; one clipped segment → boundary row); `nu` places W on any stencil node | — |
| moments ⟨W^(δ), K_p' K_p⟩ | eq. 54, 60 | `moments1D` from exact antiderivatives (separable per coordinate) | Giac, rational |
| contraction w = C M Cᵀ | eq. 57 | Julia `Rational{BigInt}` matrices (pure numbers), one per combination of segments and of test-function components; the symbolic component coefficients cᵢ(w) enter only the final assembly, so A, Γ are polynomial in w | rational |
| A, Γ | eq. 57–58 | Giac expressions in the nodal material symbols (`rho_2_1`, …) | Giac |

Same conventions as src: nodes 1..P, ν = (P-1)÷2+1 (time P-1), single centre μ = μ' =
(P+1)/2, orders 0..P-1+supplementaryOrder, D0 = total degree ≤ min(P_d-1),
`:hierarchical_constrained`, Δ = 1 (dimensionless, paper eq. 30–31). Materials that do
not depend on a coordinate are collapsed to index 1 along it (as `varMmaker`).

## Running

```sh
# reference recipes from src (root environment, Symbolics, exactRational=true):
julia --project=. dev/giacOPT/reference.jl            # -> outputs/ref_<case>.txt
#   if the root manifest is out of sync: GIACOPT_REF_ENV=<instantiated copy of the root env>
# Giac recipes + exact comparison with the reference:
julia --project=dev/giacOPT dev/giacOPT/run.jl [case ...]
julia --project=dev/giacOPT dev/giacOPT/run.jl show elastic2D_OPT3   # print A and Γ
```

Cases (`cases.jl`): GT95 (+ supp 2), GT98, TG2000, 1-D Poisson hetero OPT3 (+ supp 2) /
OPT5, 1-D SH freq hetero OPT3, 1-D SH time hetero OPT5 (supp 2), 2-D P-SV hetero OPT3.
The comparison is exact (`==` on Rational{BigInt}) at two deterministic sets of nodal
material values.

## Status (18 Dec 2026)

`run.jl` vs `reference.jl` (src, Julia 1.12.7), all ten cases agree:

| case | src reference | Giac | result |
|---|---|---|---|
| GT95, GT95_s2, GT98, TG2000 | exactRational | 0.1–1.6 s | identical (12/12/36/108 coefficients) |
| poisson1D OPT3, OPT3_s2, OPT5 | exactRational | < 0.1 s | identical |
| SHfreq1D_OPT3 | exactRational | < 0.1 s | identical |
| SHtime1D_OPT5_s2 | **Float64** (exactRational fails, see below) | 0.2 s | agree to 1.6e-14 |
| elastic2D_OPT3 (P-SV hetero, 3×3×3) | exactRational, 15 s | 0.5 s | identical (432 coefficients) |

Exact Giac recipes, larger 2-D P-SV: 3×3×3 supp 2: 4.9 s; 5×5×3 supp 0: 7.9 s;
5×5×3 supp 2: 48 s (85 % in the Rational{BigInt} contraction + assembly, not optimised).

**Finding (src, exactRational):** the moment integrals leave Symbolics as Float64 and
are rebuilt as fractions by `exactRationalFromFloat` (denominator ≤ 1e5). With OPT5
and supplementaryOrder 2 (Taylor orders up to 6) one integral is 8.768e-7, whose
denominator exceeds 1e5: the reconstruction gives 1/1 140 467 and src stops with an
error. Giac integrates exactly,
so there is no such ceiling.

**Environment note:** on Julia 1.13 the root environment does not load (Symbolics not
installed from the manifest; DIVAnd fails to precompile: "cannot define function
include"). The reference was run with Julia 1.12.7 and an instantiated *copy* of
Project.toml + Manifest-v1.12.toml (`GIACOPT_REF_ENV=<copy> julia +1.12.7 ...`); the
tracked manifests were not touched.

## Notebooks (notebooks/giacOPT/, executed, outputs saved)

Sources are the percent-format `.jl` files next to them (`python3 jl2ipynb.py *.jl`,
then `jupyter nbconvert --execute --inplace`, kernel julia-1.13). Every claim is an
exact check (✓/✗) and each notebook ends with an assertion.

| notebook | shows | checks |
|---|---|---|
| `01_FDM_from_Dirac` | Dirac W → central FD of orders 2/4/6 for u'' and u' (vs Vandermonde weights), variable-κ collocation, leapfrog (Dirac × Dirac), truncation orders | 14/14 |
| `02_GT95_GT98_TG2000` | published GT95, GT98, TG2000 operators exactly; FD / P1 Galerkin / OPT from one engine, OPT mass = (FD + FEM)/2; dispersion O(θ²) vs O(θ⁴); space–time GT98 O(θ⁴) for any Courant number | 12/12 |
| `03_Galerkin_FEM` | P1 segments = P1 Galerkin (variable ρ, μ) and Q1 = bilinear FEM (variable κ), vs independent shape-function assembly; nodal exactness of P1 with exact load | 9/9 |
| `04_SBP_SAT` | P1 boundary rows → 2nd-order narrow SBP operator (A = −M symmetric NSD, H = row sums of Γ, D2 = textbook in every row), natural BC = SAT (τ = 1), OPT-P1 (lumped) system = SBP-SAT system; convergence; OPT3 boundary rows are not SBP | 15/15 |
| `05_mixture_weight_symbolic` | recipe symbolic in w; h⁴ error = (11 − 15w)(k₁t₅ − k₅t₁)/720 for generic κ, T → w = 11/15; OPT7 → 191/231; equal to src's moment theory; periodic convergence order 4 (hat) vs 6 (w = 11/15) | 14/14 |
| `06_Burgers_shocks` | Burgers (u > 0): OPT stencils with ν on the downwind node = upwind; any consistent OPT stencil on nodal fluxes F_j = u_j²/2 telescopes (conservative); Riemann u_L = 2, u_R = 1: non-conservative upwind converges to x_s ≈ 0.6825 (speed ≈ 1.44, not 1.5), conservative upwind and van Leer (φ-blend of the OPT upwind and central stencils) exact position, widths 9 vs 2 nodes, TV = 1; linear high-order OPT (central Dirac, OPT3/OPT5 hat) ring, TV grows with N; smooth: orders 1/2/2/4, OPT hat ≈ 2× smaller error than FD of the same order; van Leer-limited OPT5 flux only 2nd order and not TVD; **OPT5 + a-posteriori MOOD** (van Leer only in cells where the OPT5 candidate breaks a relaxed maximum principle, Γ of the hat lumped symmetrically there to stay conservative): exact shock position, 2 nodes, no oscillation, 4th order on smooth solutions with no cell flagged; on a breaking sine wave the flags appear just before 1/π and then follow the shock; **sign changes** (§8): Godunov flux (= OPT upwind for u > 0), van Leer with Godunov base; Murman–Roe and OPT5 + MOOD with the maximum-principle check alone keep the entropy-violating expansion shock −1 \| 1 (invisible to the DMP), an entropy-production check E_i > max(κ\|Δu\|³/h, 10⁻²) opens the fan; transonic shock exact; unlimited OPT5 blows up there; order 4 on a smooth sign-changing wave (no flags for N ≥ 320); **MOOD cascade** (§9, per-cell level, interface = lower-order neighbour, hat Γ entries from the lower-order level with unit row sums, conservative): OPT5 → OPT3 → Godunov is correct but diffusive (OPT3 is linear and fails at the jump too; and a domino effect: a Godunov interface next to a central OPT one makes the neighbour fail the DMP, so after breaking > 50 % of the domain drops to Godunov; Riemann shock 9 nodes); OPT5 → OPT3 → van Leer → Godunov: 2 nodes, Godunov never used, best coarse-grid error (Dirac); the entropy check must act only on the linear levels, and its entropy flux Ψ uses the pointwise OPT5 (Dirac) weights also for the hat (the hat weights give ≈ Γψ_x, an O(h²) error) | 95/95 |
| `07_Burgers_2D` | 2-D Burgers u_t + (u²/2)_x + (u²/2)_y = 0: GiacOPT's 2-D recipes are exact tensor products (A_F = d⊗γ, A_H = γ⊗d, Γ = γ⊗γ), so the scheme on nodal fluxes is conservative with face fluxes γ-weighted across the face; oblique planar shock + rarefaction (exact solution): non-conservative upwind puts the shock at the wrong place, Godunov/cascade at the right one; smooth wave: cascade = OPT5, order 4 (hat 2× smaller error than Dirac); four-quadrant Riemann problem with sign changes: unlimited OPT5 blows up, cascade OPT5 → OPT3 → van Leer → Godunov L¹ 5.1·10⁻³ vs Godunov 1.5·10⁻², entropy check not needed there; breaking wave: cascade 25 % below OPT5's error; finding: in 2-D ≈ ⅓ of the cells leave OPT5 at N = 100 (shock tails, smeared fan kinks), share ∝ N^{-1/2}; hat mass matrix solved by Jacobi-CG when levels mix | 28/28 |
| `08_Stokes_staggered` | Stokes on a staggered grid = OPT recipes on the h/2 lattice, one recipe per term (Dirac K = 2 is MAC exactly, Dirac K = 4 the 4th-order staggered scheme, hat = 4 MAC ⊗ γ); boundary nodes in the stencils, no ghosts; Donea (no slip) and SolKz (free slip, η × 10⁶): orders 2 and 4 in vx, vy, p, fields and error fields; Donea on a mapped grid (node count from the derivative count); UMFPACK needs full pivoting; free surface over a Gaussian bump (FSG model) two ways: mapped grid (orders 2 / 4) and Cartesian cut cells (orders 2 / ≈ 3, same solution); Schmid & Podladchikov inclusion, not meshed: hat K = 2 order 1, p not in L∞, K = 4 and Dirac no better; **interface-aware reconstruction** (jump conditions as linear rows on both sides' Taylor coefficients, η-weighted fit, extension of η v): order 2 in L1, ≈ 1.5 in L∞(p), hat and Dirac, contrast 10²–10⁶ | 71/71 |
| `09_Stokes_annulus` | Stokes in polar components as a flux form on the (θ, r) lattice (recipes of notebook 8 unchanged), blocks periodic in θ with angular refinement; coarse/fine circle by ghost interpolation (K + 2 points) and constrained coarse v_r; manufactured solutions: orders 2 and 4, no error excess at the circle; angular structure at the outer rim: two blocks ≈ uniformly fine grid with 3/4 of the unknowns; three levels converge (not more efficient for an angular wavenumber constant in r) | 9/9 |

Two things learnt on the way (both in the notebooks): Galerkin needs the flux form (with
the strong form μu'' a P1 reconstruction has no second derivative and the stiffness
vanishes); P1 rows with the interpolated source Γf are 2nd order even for constant κ,
the nodal exactness of 1-D FEM requires the exact load ⟨φ, f⟩.

## Open questions / next steps

* Not ported: multi-centre μ / Y_μ (frozen in src), `nuGeometryMode=:all`, clipped
  supports (`testIntegrationBounds`, cut cells), hierarchical / half-shifted test
  functions, `:weak_operator_optimized` (weighted + ridge, not exact by construction),
  strong-form material derivatives (n' ≠ 0, absent from the flux form on purpose).
* Symbolic knots (as opposed to symbolic weights) are not supported: the components of
  W must be numeric piecewise polynomials.
* The boundary rows with the OPT3 (quadratic, one-sided) reconstruction are not SBP
  (Γ and, for variable κ, A are not symmetric; notebook 4); P1 boundary rows are.
* Symbolic Δ (closed forms in h) would only need `taylorMatrix`/`moments1D` in Giac;
  not done since the owner's decision is Δ = 1 (dev/numericRecipe/README.md).
* Shocks (notebook 6): OPT gives the linear building blocks (upwind, central, hat with
  mass matrix), all conservative on nodal fluxes; a linear OPT scheme of order > 1 rings
  (Godunov), and van Leer's φ applied everywhere caps the order at 2. OPT5 + a-posteriori
  MOOD (fallback to the Godunov-based van Leer flux only in troubled cells, detected by
  a relaxed maximum principle and, for sign changes, an entropy-production check) keeps
  4th order and captures shocks and transonic rarefactions, in 1-D. Open: the entropy
  threshold (κ = 10⁻², floor 10⁻²) is empirical and flags the still-smooth steep wave on
  coarse grids (N ≤ 80; Ψ must use pointwise (Dirac) weights, also for the hat recipes).
  2-D (notebook 7): same picture, but far more cells leave OPT5 (≈ ⅓ at N = 100, falling
  like N^{-1/2}: shock tails and smeared fan kinks fail the relaxed DMP), so the MOOD
  rounds dominate the cost; open: a detector tolerant to smeared kinks (e.g. compare with
  the fallback solution), and cheaper hat mass solves when levels mix. Cascade (§9): a limited level (van Leer, ≈ central
  flux in smooth flow) is needed before Godunov, against the domino effect; OPT5 → OPT3 → van Leer → Godunov is the best variant tested.
* Whether to bring Giac into src/ is Nobuaki Fuji's decision (CLAUDE.md).

## Stokes on a staggered grid (lib/StaggeredStokes.jl, notebook 8)

Plan: Stokes with OPT recipes on a staggered grid, accuracy against exact solutions
(ExactFieldSolutions.jl 0.2.3, added to this sub-project's environment), then a free
surface, then discontinuous viscosity.

Status (18 Dec 2026):
* Staggered = recipes on the fine lattice of spacing h/2 (vx at (even, odd), vy at
  (odd, even), p at (odd, odd)), one recipe per term, built from the nodes of that field.
  Dirac K = 2 is MAC, Dirac K = 4 the 4th-order staggered scheme; the hat adds γ ⊗ MAC.
* Boundaries are stencil nodes (one-sided reconstruction, no ghosts: ghosts capped K = 4 at
  order 2). Traction-free sides: hat clipped there (natural BC), strong traction row with
  the Dirac. Mean pressure by a Lagrange multiplier when no side is free.
* Donea (no slip) and SolKz (free slip, η over 10⁶): orders 2 and 4 in vx, vy and p, all four
  variants (Dirac/hat × K = 2/4). Donea on a mapped grid: 2 and 4.
* Free surface over a Gaussian topography (FSG model, no-slip walls), two ways:
  (a) mapped (terrain-following) grid, flux form with the metric products as materials:
  self-convergence of order 2 and 4, crest vy ≈ −0.20173, in line with the FEM result;
  (b) Cartesian grid with cut cells as in src/cutCells (weak form over the material part of
  the support, by quadrature; void nodes extended, slivers aggregated): same solution,
  order ≈ 2 for K = 2 but ≈ 3 for K = 4.

Decisions:
* Node count per term from the number of derivatives along each direction (`nodeCount`);
  OPT's default (K + 1 co-located, K staggered) fails on mapped grids.
* UMFPACK with pivot tolerance 1 (full partial pivoting) and a residual check: the default
  threshold pivoting returned garbage on these saddle-point matrices (hat K = 4, N ≈ 28–36).

Open:
* Cut cells with K = 4 lose one order (3 instead of 4): extension, aggregation or the
  small cut supports? To be found.
* Hat K = 4 p converges slowly (1e-5 level) when the free surface meets no-slip walls
  (singular corners); fine with free-slip sides.
* Discontinuous viscosity, baseline in notebook 8 §8 (Schmid & Podladchikov 2003 inclusion,
  η 1/100, not meshed): hat K = 2 order 1 in L1 (p not converging in L∞), K = 4 no better,
  Dirac not converging (it differentiates the reconstructed η across the jump); the
  Moutzouris inclusion gave the same picture. Lowering the order locally near Γ (as the
  MOOD cascade does for shocks) was tried and dropped (18 Dec 2026): elliptic problem, the
  O(h) interface error pollutes the whole domain, K = 4 away from Γ changes nothing.

Interface-aware reconstruction (notebook 8 §9, `solveStokesInterface`; decided with the user
18 Dec 2026 to go for it directly; StagFDTools branch `iim-discontinuous-viscosity` used as
reference, docs/IIM_plan.md, IIM_notes, xGFM_notes):
* Each row uses its side's η (constant over the stencil); stencil nodes across Γ are
  extended: z_m → z_m + (Z_row − Z_other)(x_m − x_Γ), z = η v for velocities, z = p.
* Z± (degree 2 in v, 1 in p) about the foot point x_Γ of the row node: the jump conditions
  are linear rows on the 30 Taylor coefficients (Stokes equations on each side; [v], [∂s v],
  [∂ss v], [σn], [∂s(σn)] = 0, with curvature): 20 rows, a 10-parameter family, fitted by
  least squares to the nodes within 2.5 h, each side weighted by its η. This is the OPT
  form of flexOPT's stage-3 transfer (Ovcharenko eq. 37–38): conditions generated, not
  derived by hand.
* Result (Schmid, η 100): order 2 in L1 (vx, vy, p) and ≈ 1.5 in L∞(p), hat and Dirac;
  N = 128: L∞(p) 0.033 (400× below the baseline), the same for contrasts 10²–10⁶ and with
  the grid shifted. Soft inclusion (10⁻³) converges with a larger constant.
* Essential: extending η v (extending v multiplies the soft side's Taylor remainder by the
  contrast in the stiff rows) and the η-weighted fit (unweighted: inner Hessian polluted,
  [∇p] wrong by η_in × that).
* Open: degree 2 caps the order at 2 (K = 4 needs degree 4 conditions); general level set
  (normals, curvature from φ); two crossings in a stencil (thin layers); soft-inclusion
  constant; density jumps (one more row); moving to the free-surface cut cells (void side).

## Annulus with angular refinement (lib/AnnulusStokes.jl, notebook 9; branch opt-annulus)

Plan (agreed 19 Dec 2026): towards AMR for annulus models, first a static refinement whose
only new ingredient is the coarse/fine interface; dynamic AMR (forest of quadtrees, P4est.jl
as in Trixi.jl's `P4estMesh`) afterwards. Trixi's DG mortars do not carry over to a staggered
OPT scheme; its mesh infrastructure could.

Status (19 Dec 2026):
* Stokes in polar components in flux form on the logical (θ, r) lattice (r-row × r, θ-row ×
  r², continuity × r): all terms are ∂s(m ∂D u) or m ∂D u with m(η, r), recipes unchanged.
  Blocks stacked in r, periodic in θ, each with its own Nθ.
* Coarse/fine circle: stencils read ghosts beyond the circle on their own lattice, filled by
  Lagrange interpolation (K + 2 points) of the neighbouring block; v_r on the circle: fine
  block's nodes carry the rows, coarse block's are constrained to their interpolant.
* Manufactured solutions (stream function, variable η): orders 2 and 4 with two blocks
  (6N | 12N); error near the circle ≤ 1.3× elsewhere. Angular structure near the outer rim:
  two blocks within 1.2× (K = 2) / 2.2× (K = 4) of the uniformly fine grid with 3/4 of its
  unknowns, the coarse grid 4–15× worse. Three levels (3N | 6N | 12N on [0.5, 2]) converge at
  orders 2 and 4 but are not more efficient there (the inner block under-resolves the same
  angular wavenumber).

Open: refinement in r too (non-aligned ghosts); mass conservation across the coarse/fine
circle (coarse face flux = interpolated, not summed, fine fluxes); dynamic refinement;
free-slip rims; combination with the interface-aware reconstruction (notebook 8 §9).
