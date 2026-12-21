# dev/cutCells/nitsche3D — Nitsche-OPT for a welded interface in 3-D (21 Dec 2026)

Asked by N. Fuji (20 Dec 2026, 21:12Z): "Nitsche-OPT n'existe pas encore en 3D → important aussi pour le futur Rawil". Time domain,
elastic, OPT3 / OPT5, matrix-free, CPU and GPU. Nothing in `src/` is changed.

* `nitsche3D.jl` — boundary blocks of the recipe (flux, value, test gradient), 3-D boundary moments on the Kuhn tetrahedra (same Γ_h as
  the volume moments), continuation of each field across Γ, assembly of the interface rows and of the transposed rows, insertion in
  `flexOPT.MFOperator` (cut-row slots and ghost slots: the marches of `src/numSolvers/matrixFree` run unchanged).
* `test3D.jl` — exactness (static piecewise-linear field, continuous traction) and long marches in a small box.
* `compareLayer.jl` — misfits of layer3D runs against SPECFEM3D (set `ph`).
* In `run3D.jl`: `FLEXOPT_NITSCHE=1` with `layer3D` (options `FLEXOPT_NITSCHE_GAMMA` 10, `_SYM` 1, `_Q` 2, `_CONT` joint).

## Result 1: the continuation decides the stability
Each side needs values of its field beyond Γ (up to 2 cells for OPT3, 3–4 for OPT5).
* `:own` = one-sided least squares as in the 1-D test of 20 Dec (bar1D.jl). Exact (1e-13), but the weights reach Σ|w| = 17 and the 3-level
  scheme is **unstable in time**, even implicit, for γ = 0, 3, 10, 30 (12³ box, OPT3); centre predictor ρ(I − QA) = 2.4–27.
* `:joint` (default) = u_s(J) = u(J) + (p_s − p_o)(J), with (p_A, p_B) fitted to the nodes of both sides under the jump conditions
  [u] = 0, [σ·n] = 0 and [∇·σ/ρ] = 0. It is for the interface what the σ·n = 0 ghosts are for the free surface; equal materials give
  back the standard rows. Exact (1.7e-14 near Γ) with the Nitsche terms, 3.5e-5 without them. ρ(I − QA) = 0.68 with the plain centre
  predictor, implicit and explicit (k = 2, 4) marches of 2000 steps bounded (|u₂₀₀₀|/|u₁₀₀| = 0.99–1.07; interface at 0 and 0.37 of a cell).
* Tilted plane, normal (0.3, 0.2, 1), OPT3: exact (1.5e-14, 8 nodes), ρ = 0.68, 2000 steps bounded (1.02–1.03).
* Curved interface (`NI_RADIUS=10`, sphere): test written, **no result yet**.

## Result 2: layer3D, set `ph` (1 Hz), relative L2 misfit to SPECFEM3D 0.5 km, deep line (4 km) / shallow line (1 km)
| run | harmonic average | Nitsche-OPT |
|---|---|---|
| OPT3 500 m | 23.8 / 40.8 % | 23.4 / 39.8 % |
| OPT3 375 m | 14.9 / 28.0 % | 14.2 / 27.9 % |
| OPT5 500 m, near27, k = 2 | 9.8 / 20.5 % | **64.8 / 79.8 %** (corrections not converged) |
| OPT5 500 m, implicit | not run | 8.9 / 20.9 % |

* OPT3: dispersion of the volume scheme dominates; the interface treatment changes the misfit by about 1 point or less.
* **OPT5, cause found (21 Dec): the predictor, not the rows.** Small box (layer3D --small, 3.5 s), raw traces, 12 receivers:
  | OPT5 march with the Nitsche rows | ρ(I − QA) | difference |
  |---|---|---|
  | implicit (BiCGStab) | – | 3.4–6.2 % from the harmonic average (implicit) |
  | explicit k = 2, near27 | 0.91 | 47–74 % from the implicit march |
  | explicit k = 2, near27 + SPAI band 3 Δx, 3³ around Γ_I (`FLEXOPT_P27_SPAI=3,1`) | 0.27 | 0.5–1.0 % from the implicit march |
  Hence: implicit, or SPAI at the interface; never near27 alone. SPAI is CPU and small boxes only (assembled operator). SPAI: 20 s for 5445 nodes.
* SPAI band 2 Δx, 3³ (asked by N. Fuji): ρ = 0.28, 0.4–0.7 % from the implicit march, 12 s for 3267 nodes: enough.
* Exactness OPT5, q = 2: horizontal 4.7e-13, tilted (0.3, 0.2, 1) 2.6e-12 (27 nodes each). Largest weights Σ|w| 14 and 39: round-off level,
  but the long march of OPT5 on a tilted interface is not tested.
* Boundary moments: Gauss rule with positive weights instead of Grundmann–Möller (OPT5: 2 ms instead of 12 s per cell, and the old rule had
  round-off errors up to 1e-9).
* Cost: the interface rows take 216 s (OPT3) and 1284 s (OPT5) at 500 m on a loaded machine; kept on disk by `run3D.jl`.
* With the general recipe (`../cutRowsRecipe.jl`, default here) the boundary and volume blocks take seconds; the remaining time is the two-sided fit and the assembly.
* Layer misfit is mostly dispersion, not the interface (21 Dec, `layerWaveforms.jl`): the late arrivals at 1 km depth come too early and the
  error grows with offset; Nitsche and harmonic average nearly coincide. Mean misfit deep/shallow, harmonic average, layer:
  OPT3 500 m 23.8/40.8, 250 m 6.9/13.8, 187.5 m 4.2/8.7 %; OPT5 500 m 9.8/20.5, 375 m 3.7/9.4 %. No layer: OPT5 5.7/11.0, 1.8/5.1 %.
