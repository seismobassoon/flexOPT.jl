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

## Matrix-free form (28 Dec 2026, evening): `helpers/regionalMatrixFree.jl`

Asked by N. Fuji for Caroline, starting from the prototype `dev/matrixFree3D/hetero` (worktree recursing-cray): parity basis,
generated row, start by extrapolation, material taken to degree 2 in the row. New: five constants and a fixed axis per region,
anisotropic Nitsche interfaces and the cut free surface of this folder, OPT5, an iterative solver. The prototype is not modified.

* Inside a region nothing is stored but the constants of the node (6 numbers elastic, 11 viscoelastic). The rows near a surface
  and the continuation across it are stored as 3×3 blocks. `Xᵀ K X` is applied piece by piece.
* March: implicit; BiCGStab with the lumped mass as only preconditioner, from 2uⁿ − uⁿ⁻¹. Tolerance 1e-6 of the inertia.
* Viscoelastic: D^l = y_l D, D variable in space, y_l the same everywhere (`relaxationWeights` gives such weights).
* KernelAbstractions: run on the CPU only until now, in Float64 and Float32. **Never run on Metal or CUDA.**

```julia
include("helpers/regionalMatrixFree.jl"); using .RegionalMatrixFree           # after env.jl
regions = [TIConstants(axis1; A, C, F, L, N, ρ, D=(A=…, C=…, F=…, L=…, N=…)), TIConstants(axis2; …)]      # arrays or numbers
op = matrixFreeOperator(k, regions, surfaces, rates .* Δt, y; shape, imposed, T=Float32, degree=2)
m  = matrixFreeMarch(op, steps; source=(node, direction, values=[f(n + l - 2) …]), sponge, each=(n, U) -> …)
```
`backend` chooses the device; `degree=-1` takes every nodal value of the material (exact row, 2.6 times more coefficients in OPT3).
The source must be a few nodes away from the surfaces. `layered.jl` is a complete example (three regions, free surface).

Checks (`check_matrixfree.jl`, `check_long.jl`, `cost_matrixfree.jl`; cloud, 4 cores):

| | result |
|---|---|
| product against the assembled operator, OPT3: elastic; viscoelastic + variable + free surface | 1e-15 (K₊ + M), 2e-14 (Ks) |
| the same, OPT5: elastic; viscoelastic + free surface | 2e-14, 1e-12; 3e-15, 8e-14 |
| degree 2 and Float32, variable ±20 % over one wavelength (6 points) | 4e-5 (K₊ + M), 1.5e-4 (Ks) |
| march against the steady state, 118 steps, elastic, tolerance 1e-12 / 1e-6 | 4e-11 / 1.6e-4, 9 / 2 iterations per step |
| the same, viscoelastic (D/C about 10 %), variable, free surface | 4.7e-5 / 9.4e-5, 10 / 3 iterations |
| free march from noise, 3 surfaces, Float32, 3000 steps | viscoelastic 90 → 20; elastic 90 → 100 (slow growth, as before) |
| OPT5, viscoelastic + free surface, march, tolerance 1e-12 / 1e-6 | 1.6e-5 / 1.4e-4, 11 / 3 iterations |
| continuation radius 2.5 instead of 3.5, steady state, OPT3, 8 points | 2.4/2.1/3.4 % (was 2.4/1.9/3.3); with free surface 7.1/3.9/7.2 % (8.6/4.5/6.8) |

The 4.7e-5 is the memory of the continuation, kept to second order in D; it should be smaller with the attenuation of the mantle.

Cost, OPT3, Float32, viscoelastic, 48×48×110 nodes, 3 surfaces: building 18 ms per column of nodes and per surface; stored blocks 48 kB
per column and surface; 53 B per node for the medium, about 150 B per node for the fields. March 0.3 M nodes·steps/s on 4 cores (5 iterations; short wavelet).

Estimate for the 14 km box of the prototype at 30 s (259×101×276 = 7.2 M nodes; free surface, 410 and 660 cut): 3.8 GB of blocks,
1.5 GB for the nodes, building about 25 min on 4 cores like these. Not run. The liquid core was added on 29 Dec (above), not in this estimate.

## Fluid regions: ocean, liquid core (29 Dec 2026), in 1-D, 2-D and 3-D

Asked by N. Fuji ("fluid-this solid interfaces in 1-3d"). Same library, same call: a region can be a fluid.

* Unknown of the fluid: one scalar φ, with u = (1/ρ) ∇φ and p = −∂²φ/∂t² (the χ of `fluidSolidUChi2D` times ρ, so ρ may vary).
  Equation (1/κ) ∂²φ/∂t² = ∇·((1/ρ) ∇φ), rows from the same OPT kernels.
* On the surface: σ·n = −p n in the solid rows and u·n = (1/ρ) ∂φ/∂n in the fluid rows, as ∮ W n (·) with the OPT boundary moments
  (the natural coupling of `nitscheFluidSolidBlocks`, no penalty), valid in time and in frequency. The exact normal is used; the solid is free to slip.
* Continuation: solid under zero tangential traction (viscoelastic memory included), fluid by a plain fit. OPT3: degree 2, radius 3.5 (default).
  OPT5: `Options(qWet=3, rWet=4.5)`.
* Surface above a fluid: p = 0, symmetric Nitsche terms and penalty. Above a solid: σ·n = 0 as before.
* 1-D and 2-D: grids (n, 1, 1) and (n, m, 1) with `kernels(points, dim)`. The displacement keeps its three components, so a tilted axis
  couples P-SV and SH as it should. Axis and normals are given along (grid axis 1, grid axis 2, the invariant direction).
* Two surfaces may now lie in the support of one row (thin ocean).

```julia
k = kernels(3, 2)                                                   # points, dimension
ocean = fluidRegion(shape; κ=s .* κw, ρ=ρw, mechanisms=length(rates))
sys = regionalSystem(k, [ocean, crust], [seaSurface, seaFloor], rates .* Δt)
S, S_fixed, X, K = harmonicOperator(sys, λ, free)                   # free ⊂ activeUnknowns(sys): a fluid node has one unknown, not three
fluidConstants(κ=s .* κw, ρ=ρw)                                     # the same for matrixFreeOperator (3-D)
```
φ is in grid units: p × (Δt/h)² = −(second difference of φ in time); φ(physical) = h φ.

Errors against the exact solution (tilted plane, water: ρ 0.4, c 0.95 Vs of the crust, over the solid `lower`; core: ρ 1.8, c 1.2 Vs,
under the solid `upper`), three waves, displacement in the solid / φ in the fluid, points per wavelength Vs:

| | points | fluid above | fluid below | above, with sea surface, visco, variable | below, with free surface, visco, variable |
|---|---|---|---|---|---|
| 1-D OPT3 | 12 | 0.7–1.1 % / 3.2–3.6 % | 0.8 % / 0.4–0.5 % | 0.9–3.5 % / 6–8 % | 1.8 % / 0.7 % |
| 1-D OPT5 | 9 | 0.3 % / 0.1–1.5 % | 0.4–0.5 % / 0.2–0.3 % | | |
| 2-D OPT3 | 12 | 0.7–1.8 % / 0.8–1.8 % | 1.0–2.2 % / 0.6–2.4 % | 0.6–1.9 % / 3–8 % | 3.2–4.9 % / 1.7–2.7 % |
| 2-D OPT5 | 9 | 0.2–0.3 % / 0.4–0.8 % | 0.3–0.5 % / 0.2–0.4 % | 0.3–0.7 % / 2.7–3.0 % | 1.4–2.9 % / 0.7–1.6 % |
| 3-D OPT3 | 8 | 0.8–2.0 % / 2.8–4.5 % | 3.0–4.2 % / 2.2–5.3 % | 0.5–1.1 % / 7.8–8.4 % | 5.6–14 % / 2.9–14 % |
| 3-D OPT3 | 12 | 0.2–0.6 % / 0.8–2.7 % | 0.9–1.5 % / 0.6–2.0 % | elastic, constant: 0.1–0.2 % / 1.6–3.6 % | elastic, constant: 2.3–7.8 % / 1.7–7.2 % |
| 3-D OPT5 | 9 | 0.16–0.25 % / 0.5–0.6 % | 0.3 % / 0.2–0.3 % | not run | not run |

Halving the step divides the errors by about 4 in OPT3 and 6 to 13 in OPT5 (2-D, 12 → 24 and 9 → 18 points). The relative error of φ is
larger under a sea surface because φ is small there. Water is slightly slower than the solid: its own wavelength has 0.95 of the points quoted.

* March = steady state to 1e-13 in 1-D and 2-D (`check_fluid_march.jl`), OPT3 and OPT5, elastic and viscoelastic.
* Matrix-free = assembled to 1e-13 (`check_fluid_matrixfree.jl`, OPT3); its march against the steady state: 6e-11 elastic; at worst 2e-4 in Float64 and 4e-4 in Float32
  viscoelastic with surface and variable medium; 4 to 6 iterations per step at tolerance 1e-6 (2 to 3 without fluid).
* Long run, ocean + two solids + liquid core, 20×20×44, from noise: viscoelastic solids (Q about 100) |u| 73 → 56 and |p| 7.6 → 4.9 between steps 20 and 1600;
  elastic |u| 87 → 98 between steps 500 and 1600, |p| 6.6 → 5.9. 13 to 14 iterations per step from such a noise (`check_long.jl 3 visco 1600 1e-6 fluids`).
* **Without attenuation the march still grows slowly**, about 2e-3 Vs/h (OPT3) and 2 to 6e-3 (OPT5) in 2-D (`fluid_stability.jl`, eigenvalues).
  The cause is now known: the cut rows are not symmetric. With symmetric matrices no mode grows at all, but the error stops
  converging at 2 to 8 %, so this is not used. OPT5 with degree 3 and radius 3.5 grows ten times faster: do not use it.
* A solid layer between a free surface and the core converges slowly in 3-D OPT3 (12 % then 8 % for the worst wave at 8 and 12 points).

## Limits

* No triple junction, no region that pinches out. A coast (water, rock and air at one point) is such a junction: not possible yet.
* Fluid regions: not tested on curved surfaces, nor their derivatives with respect to the materials; the damping sides are not written.
* Time march: implicit only. The derivatives are written for one frequency (elastic and viscoelastic); no time-domain adjoint yet.
* `regionalSystem` assembles matrices: boxes of 23³ to 35³ nodes. For larger grids, the matrix-free form above; its largest run is 48×48×110.
* Thin crust: at 14 km the Moho and the free surface are in the same cell, which this method does not accept. The prototype averages the
  cut cell there; not joined to this library.
* No absorbing layer in the matrix-free march, only a sponge (not tested). The prototype has absorbing layers, to be joined.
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

* `check_kernels.jl` (not run again on 29 Dec; same errors to three digits in `check_interface.jl`): rows from the 10 kernels = rows of the src recipe `3DelasticTimeAnisoHetero`, random materials: 8e-15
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
