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
  All equal to 4e-16. Sparse LU of J: 121 ms, so the solve dominates in every case.
* 61 × 61, 40 steps of 0.1 h: Newton 193 iterations, 2.5 s (tolerance 1e-10), 138, 1.8 s (1e-4);
  Picard (without line search) 2533, 31 s and 905, 11 s. With steps 5 times shorter this Picard stopped converging (500 iterations); not studied.
* Water balance: 1e-6 of the rain.
* Gradient for 3721 values of log Ks: 0.6 s, forward 2.3 s; equal to finite differences to 1e-8 or better at ε = 1e-4 (3 directions).
* Assembly (elastic, `numericalOperatorConstruction`): 2-D 200² 1.06 s, 3-D 24³ 1.64 s. The recipes are affine in the materials, so this is
  already a plain contraction: nothing for Enzyme to differentiate. Allocating the concatenated chunks once (`reduce(vcat, [...])`, lines 617-620 of
  makeCostFunctions.jl) and `maskingField::Array{Float64}` (line 1236): 0.64 s and 0.98 s, same numbers bit for bit. Tried on a copy in memory.

N. Fuji's OK on 1 Jan 2027 to put these corrections in `src/` on a branch (claude/assembly-allocations, control benchmarks full: 63/63,
Julia 1.13.6, Linux). `assembly.jl` compares on the commit before, 4ddc1f1.

## Not done

Topography (cut cells), 3-D, GPU, real soil data, Mac. `2DgroundwaterTimeHetero` of famousEquations (Picard) was not used nor compared.

## Open questions (N. Fuji)

* Which soil law and which mountain first?
