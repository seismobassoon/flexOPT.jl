# dev/regionalAnisotropy — 3-D (visco)elastic operators, one fixed symmetry axis per region (28 Dec 2026)

Asked by N. Fuji for the inversion under the Caroline plate. Library: `helpers/regionalAnisotropy.jl`. Nothing in `src/` is changed.

## What it is

* A medium made of regions stacked from top to bottom. Each has its own fixed symmetry axis (any direction) and ρ, A, C, F, L, N
  given at every node. A = ρVph², C = ρVpv², L = ρVsv², N = ρVsh², F = η(A − 2L).
* The regions meet on surfaces that cut the cells anywhere: Nitsche terms with the OPT weights, exact normals, no averaging of
  materials across. The free surface σ·n = 0 is cut the same way.
* Viscoelastic: memory variables with relaxation tensors D^l of the same axis; the linear system keeps the size of the elastic one.
* With a fixed axis the rows are linear in A, C, F, L, N, ρ: these are the unknowns of the inversion, not the 21 c_IJ.
* The OPT rows come from 10 scalar kernels that do not depend on the medium (0.2 MB; the 21-constant recipe takes 1.4 GB).

## Use

```julia
include("dev/regionalAnisotropy/env.jl")                    # src, helpers
k = kernels(3)                                              # 3: OPT3, 5: OPT5 (kept in outputs/)
s = (Δt / h)^2                                              # the grid is Δ = 1: moduli × s, rates × Δt
rates = relaxationRates(2, fmin, fmax)                      # rad/s; D^l = y_l M with y = relaxationWeights(Q, rates, fmin, fmax)
top    = tiRegion(shape, axis1; A=s.*A1, C=s.*C1, F=s.*F1, L=s.*L1, N=s.*N1, ρ=ρ1, yields=[(A=…, C=…, F=…, L=…, N=…), …])
bottom = tiRegion(shape, axis2; …)
surfaces = [Surface(φ0, foot0), Surface(φ1, foot1)]         # free surface (or nothing), then the interface; planes: Surface(x0, n)
sys = regionalSystem(k, [top, bottom], surfaces, rates .* Δt; imposed)      # yields=[] and no rates: elastic

S, S_fixed, X, K = harmonicOperator(sys, exp(im * ω * Δt), free)            # one frequency
regionalMarch(sys, steps; solve=A -> (F = lu(A); b -> F \ b), source=n -> force, each=(n, U) -> …)     # time

g = harmonicGradient(sys, λ, a, u)                          # Sᵀ a = ∂J/∂u; g.C, g.D, g.ρ at every node
directional(g, [materialChange(shape, axis1; L=s .* δL, …), …])             # derivative along a change of materials
```

The arrays of a region cover the whole grid: outside the region they are its smooth continuation (`extendLinearly`, not covered by the checks: the test media are known everywhere).

## Limits

* Surfaces must stay a few cells apart: no triple junction, no region that pinches out. No fluid layer (ocean) in this library yet.
* Time march: implicit only. The derivatives are written for one frequency (elastic and viscoelastic); no time-domain adjoint yet.
* Matrices are assembled: tests on boxes of 23³ to 35³ nodes. A production grid needs the matrix-free operator of
  `src/numSolvers/matrixFree` and an iterative solver; not done.
* Tested on planes, tilted in both directions; curved surfaces are accepted (`foot`) but not tested.

## Checks (cloud, Julia 1.12)

Exact solution: a medium layered along a tilted normal (0.31, 0.17, 0.93), two different generic axes (0.3, 0.5, 0.81) and
(0.75, −0.4, 0.53), constant or variable (±20 %) along the normal; three waves; relative L2 error of the displacement on the free
nodes of a box of one S wavelength with imposed sides. Points per slowest S wavelength (vertical L) in the first column.

| steady state | points | elastic | viscoelastic, 2 mechanisms | viscoelastic + variable |
|---|---|---|---|---|
| OPT3, interface | 8 | 1.9–3.3 % | 2.3–4.1 % | 3.2–5.4 % |
| OPT3, interface | 12 | 0.6–1.1 % | 0.8–1.4 % | 1.1–1.8 % |
| OPT3, interface + free surface 0.6 wavelength above | 8 | 4.5–8.6 % | | 4.5–9.5 % |
| OPT3, interface + free surface | 12 | 1.4–2.9 % | | 1.9–4.3 % |
| OPT5, interface | 6 | 0.7–1.4 % | | |
| OPT5, interface | 9 | 0.17–0.29 % | | |
| OPT5, interface + free surface | 6 | 3.3–5.1 % | | 2.9–7.8 % |
| OPT5, interface + free surface | 9 | 1.5–2.3 % | | 1.6–2.6 % |

Order: OPT3 2.0–3.2, OPT5 3.6–3.9 at the interface but only about 2 to 3 with the free surface: the continuation there is of
degree 2, and the layer is only 3.6 to 5.4 cells thick in this test. Other degrees were not tried.

* `check_kernels.jl`: rows from the 10 kernels = rows of the src recipe `3DelasticTimeAnisoHetero`, random materials: 8e-15
  (run on f596d7d; on main bb2f571 the kernels are the same to 1e-15).
* `check_march.jl`: the march follows the steady state to 1–2e-14 over 4 periods: OPT3 and OPT5, elastic with the interface,
  viscoelastic with interface and free surface (6 points per wavelength).
* Free march from random values: viscoelastic decays (OPT3 2.0 → 0.006, OPT5 2.1 → 0.008 between steps 500 and 3000).
  **Elastic without attenuation grows slowly**: 26 → 46 between steps 2000 and 12 000 (OPT3, interface only), i.e. about
  7e-4 Vs/h. OPT5: 24 → 28 between steps 500 and 3000. Cause not studied; use attenuation for long marches.
* `check_gradient.jl`: derivative of aᵀSu against finite differences of the whole operator, variable viscoelastic medium with
  interface and free surface (OPT3): 8e-11 to 1e-9 for L, A and F together, ρ, yields of L. Leaving out the part due to the
  continuation across the surfaces would cost 0.5 to 11 %.
* Cost of building (4 cores): OPT3 27³ nodes about 20 s; OPT5 25³ to 28³ about 2 min, up to 13 GB with the harmonic operator.
