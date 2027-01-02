# dev/enzyme_jan2027 — Enzyme.jl with the OPT recipes

Claude-authored, asked by N. Fuji on 1 Jan 2027 ("enzyme j'ai pas testé"). Scope: numerical assembly and non-linear PDEs
(water entering a mountain); the symbolic part is left alone. `src/` is not touched.

```sh
julia --project=. -t4 dev/enzyme_jan2027/run.jl          # Richards: checks, Jacobians, Newton/Picard, adjoint gradient
julia --project=. -t4 dev/enzyme_jan2027/assembly.jl 2   # assembly time, 2-D (3 for 3-D)
julia --project=. dev/enzyme_jan2027/figure.jl           # after run.jl
```

## Method

Richards equation, mass-conservative, implicit Euler: ∂θ(h)/∂t = ∇·(K(h)∇(h+z)). The recipe `1D/2DpoissonStaticHetero` (OPT3) is affine
in κ: it becomes a table of products w·κ_m·u_j (9 in 1-D, 81 in 2-D), used with κ = K(h) at the nodes. No Symbolics after the recipe.
* Newton: J = A(K) + Σ w K'(h_m) H_j + Γ θ'/Δt. Only θ' and K' are needed from Enzyme; the tables give the rest.
* Gradient: adjoint in time by hand (one transposed solve per step); Enzyme gives λᵀ∂R/∂h_old and λᵀ∂R/∂Ks.
* Walls: no flow by mirror symmetry; rain = surface load; fixed head at the bottom.

## Results (cloud, Linux x86_64, 4 threads, Julia 1.13.6, Enzyme 0.13.220)

* Exact steady infiltration (Gardner soil, 1-D): order 2.00, 3.9e-5 m at 81 points over 2 m.
* Jacobian, 201 × 201: by hand 7.9 ms; tables + Enzyme on the soil laws 8.1 ms; flexOPT `sparseJacobian!` (ForwardDiff, colors, 1 thread) 37.5 ms;
  ForwardDiff on the local residual 43.6 ms; the same colors with Enzyme (1 thread) 46.9 ms; Enzyme reverse on the local residual 59.8 ms.
  All equal to 4e-16 (7e-11 since the Mualem law was rewritten for h near 0; the hand derivative keeps the old form). Sparse LU of J: 121 ms, so the solve dominates in every case.
* 61 × 61, 40 steps of 0.1 h: Newton 193 iterations, 2.5 s (tolerance 1e-10), 138, 1.8 s (1e-4);
  Picard (without line search) 2533, 31 s and 905, 11 s. With steps 5 times shorter this Picard stopped converging (500 iterations); not studied.
* Water balance: 1e-6 of the rain.
* Gradient for 3721 values of log Ks: 0.6 s, forward 2.3 s; equal to finite differences to 1e-8 or better at ε = 1e-4 (3 directions).
* Assembly (elastic, `numericalOperatorConstruction`): 2-D 200² 1.06 s, 3-D 24³ 1.64 s. The recipes are affine in the materials, so this is
  already a plain contraction: nothing for Enzyme to differentiate. Allocating the concatenated chunks once (`reduce(vcat, [...])`, lines 617-620 of
  makeCostFunctions.jl) and `maskingField::Array{Float64}` (line 1236): 0.64 s and 0.98 s, same numbers bit for bit. Tried on a copy in memory.

N. Fuji's OK on 1 Jan 2027 to put these corrections in `src/` on a branch (claude/assembly-allocations, control benchmarks full: 63/63,
Julia 1.13.6, Linux). `assembly.jl` compares on the commit before, 4ddc1f1.

## Rain on a real slope (cut cells), 1 Jan 2027

N. Fuji's OK on 1 Jan 2027; no mountain was named, Karakuni-dake (Kirishima) was chosen: 1.1 km from the summit towards azimuth 240°,
slopes up to 32° (`lib/karakuni_az240.csv`, AWS Terrain Tiles, smoothed over 15 m). `src/` is not touched, its cut-cell functions are called.

```sh
julia --project=. -t4 dev/enzyme_jan2027/slopeCheck.jl                 # exact solutions under this relief
SLOPE_DX=5 julia --project=. -t4 dev/enzyme_jan2027/slopeRun.jl        # steady state, 48 h of rain, 10 days (2.5 m: 8 min)
julia --project=. dev/enzyme_jan2027/slopeFigure.jl 50
```

Method (`lib/slope.jl`): OPT3 rows cut by the surface (`cutCellRows`; linear in κ, so 9 colourings give all the products K_m H_j), flux through
the surface as a line integral ∫_Γ W (rain n_z - κ max(ψ, 0)) ds, the last term letting the water out of saturated ground. Newton with Enzyme on
the soil laws. Choices that matter in the ghosts:
* head: polynomial of degree 2, no boundary condition imposed in it (the flux is in the line integral);
* K: ψ extrapolated linearly, limited to a slope of 1 from the local mean; θ and the test side: local mean with positive weights.
  With polynomials everywhere, Newton does not converge at the start of the storm.
* water balance: the OPT rows do not sum exactly to zero in the cut band. D_a = K_a Σ_c s_ac H_c is given back to the ground nodes around (`balance=true`).

Results (cloud, 2 threads, Julia 1.13.6):
* Exact steady solutions (Gardner soil, same relief at 1/100), Δ from L/22 to L/176: without the balance correction order 1.9-2.0 (rms);
  with it 1.5-1.6 in rms and 0.5 in maximum between the two finest grids (7e-4 m, along the surface).
* Storm, 20 mm/h for 48 h after a steady state at 0.5 mm/h, Ks = 1e-5 m/s, van Genuchten α = 0.1 /m, n = 2, porosity 0.35:

| Δ | balance error / rain | outflow at 48 h | water added at 48 h | Newton, 48 h + 10 days |
|---|---|---|---|---|
| 10 m | 2.3e-5 (8.3e-2 without correction) | 7.02 m²/h | 759 m² | 404 iterations |
| 5 m | 8.3e-6 (3.9e-2) | 6.71 m²/h | 765 m² | 414 |
| 2.5 m | 9.2e-6 | 6.59 m²/h | 770 m² | 422 |

  Rain is 22 m²/h. The saturated part of the surface grows from x > 915 m to x > 785 m (2.5 m grid); the wet layer on the slope is about 8-10 m thick (vertical).
* At 5 m, four points of the surface at the summit exceed saturation at 48 h (1.6 % of the outflow); not at 10 m nor 2.5 m.

Limits: 2-D section with a closed bottom and closed ends, one homogeneous ground with illustrative values, no runoff routing (the water that leaves
does not enter again below). The order of the transient was not measured against an exact solution.

## Not done

3-D, GPU, real soil data, Mac. `2DgroundwaterTimeHetero` of famousEquations (Picard) was not used nor compared.

## Open questions (N. Fuji)

* Which soil values for Kirishima, and is Karakuni-dake the right place?
* Is the water balance correction acceptable, or should the OPT rows be made conservative in the cut band?
