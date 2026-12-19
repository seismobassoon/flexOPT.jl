# Interface-aware OPT reconstruction for a viscosity jump

Code: `dev/giacOPT/lib/StaggeredStokes.jl` (`Interface`, `interfaceConditions`,
`interfaceFit`, `solveStokesInterface`). Results: `notebooks/giacOPT/08_Stokes_staggered`, §9.

## Is it IIM?

It belongs to the IIM / ghost-fluid family. Rows near Γ read a correction of the nodes across Γ,
built from Taylor expansions about a point on Γ. Two ingredients come from the StagFDTools IIM
work (`iim-discontinuous-viscosity`):

* extending z = ηv, not v;
* weighting the fit towards the stiff side.

**What differs is how the jumps are obtained.** IIM first traces interface quantities with
one-sided fits (v_Γ, ∂s v_Γ, ∂ss v_Γ). It then inserts them into jump formulas derived by hand
([z], [∇z], [∇∇z], [p], [∇p], curvature terms). Here, nothing is derived by hand: the jump
conditions are linear conditions on Taylor coefficients, and one constrained fit gives both
sides at once. This is the transfer flexOPT planned for `src/cutCells` stage 3 (Ovcharenko
2015, eqs. 37–38), written in OPT's Taylor language.

## The scheme (per row whose stencil crosses Γ)

1. **Foot point.** x_Γ is the point of Γ nearest the row node; n is the normal (side 1 → side 2),
   t = (−n_y, n_x), and κ the curvature.

2. **Unknown polynomials.** On each side s, there are Taylor polynomials about x_Γ:
   vx, vy of degree 2 (6 coefficients each) and p of degree 1 (3 coefficients).
   That makes 30 coefficients c = [c₁; c₂].

3. **Conditions B c = r** (`interfaceConditions`), all linear in c, 20 rows:
   * **Stokes equations on each side** (η_s constant), 5 rows per side:
     * the two momentum equations, η_s(∇²v + ∇(∇·v)) − ∇p = g_s;
     * ∇·v = 0 and its gradient, ∂x(∇·v) = ∂y(∇·v) = 0.
   * **Continuity along Γ** (side 2 − side 1), 10 rows:
     * [v] = 0;
     * [∂s v] = 0;
     * [∂ss v] = [tᵀ(∇∇v)t − κ n·∇v] = 0;
     * [σn] = 0;
     * [∂s(σn)] = [(t·∇σ)n + κ σt] = 0;
     * with σ = −pI + η(∇v + ∇vᵀ).

   B has rank 20, so c = c₀ + Nθ with a null space N of dimension 10. A new physical condition
   (a density jump, a slip law) is one more row.

4. **Fit θ** (`interfaceFit`). Weighted least squares on all unknown nodes of vx, vy and p
   within 2.5h of x_Γ, each evaluated with the polynomial of its own side:
   * velocity rows are weighted by η_s, so the stiff side dominates;
   * pressure rows are weighted by h.

   The result is c = c₀′ + G u, linear in the nodal unknowns u.

5. **Row assembly** (`solveStokesInterface`). Each row uses the OPT recipe unchanged (hat or
   Dirac, K = 2), with the viscosity of its own side, constant over the stencil. A stencil
   node m on the other side enters through the extension of the row side's field:

       z_m → z_m + (Z_row − Z_other)(x_m − x_Γ),   z = ηv (velocities), z = p
       i.e. v_m → (η_o/η_r) v_m + (P_row − (η_o/η_r) P_other)(x_m − x_Γ)

   This adds a few entries per crossing row (the fit nodes) and an affine term from g.

## Why the two ingredients matter (Schmid, N = 64)

| variant | L∞(p) |
|---|---|
| as above | 0.10 |
| extend v instead of ηv | 1.3 |
| unweighted fit | 15 |

* **v instead of ηv:** an inner (stiff) row multiplies the Taylor remainder of the outer
  solution by η_in.
* **Unweighted fit:** the inner Hessian picks up the outer remainder, and
  ∇p_in = η_in ∇²v_in amplifies it.

## Results (Schmid & Podladchikov 2003, r = 0.2, η_in/η_out = 100, box [−0.5, 0.5]²)

| N = 128 | L1(vx) | L1(p) | L∞(p) | orders (L1, L∞(p)) |
|---|---|---|---|---|
| hat, no interface treatment | 1.7e-3 | 0.15 | 13 | 1, none |
| hat, interface-aware | 3.2e-5 | 1.5e-3 | 0.033 | ≈ 2.5, ≈ 1.5 |
| Dirac, interface-aware | 3.5e-5 | 1.3e-3 | 0.026 | ≈ 2.7, ≈ 1.5 |

* **Contrast:** the same errors for contrasts of 10², 10³ and 10⁶.
* **Grid position:** the same errors with the grid shifted off the circle's centre.
* **Soft inclusion (10⁻³):** it converges, with a larger constant.
* **Comparison:** the second-order IIM of StagFDTools reaches L∞(p) = 0.055 at nc = 160.

## Limits

* Degree 2 in v caps the order at 2. K = 4 would need degree-4 polynomials, which means more
  tangential derivatives of the conditions.
* Γ is a circle: the foot point, n and κ are analytic. A level set is needed in general.
* Each stencil is assumed to cross Γ once: no thin layers, and Γ away from the walls.
* One foot point per row. IIM instead takes one crossing per stencil member; this has not been
  compared.
