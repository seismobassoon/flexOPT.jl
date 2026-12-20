# src/cutCells/legacy — archived cut-cell boundary treatment (do not use in new projects)

Rule of N. Fuji, 20 Dec 2026:

1. the **σ·n = 0 ghosts** (`../ghostBoundaries.jl`: `ghostMapElastic`, `ghostMapScalar`, transposed test,
   `GhostFit(band = 5)` by default: provisional default, no consensus yet; tunable via FLEXOPT_GHOST_BAND; 2-D and 3-D) are the only default path for the free surface;
   **Nitsche-OPT** (boundary moments, CMAME §2) is the path for interfaces;
2. the old sliver aggregation + extrapolation (constant, linear, cubic, along the grid columns) is here, **not
   included and not exported**: only an explicit call reaches it,
   ```julia
   L = flexOPT.legacyCutCells()        # warns "deprecated, unstable for long runs", loads CutCellsLegacy.jl once
   agg = L.sliverAggregation(geom; extension=:linear, reach=1)
   sys = L.applyAggregation(system, agg)
   ```
3. callers in dev/ and helpers/ use that explicit call; the list below says which cannot be migrated yet.

Why archived: the extrapolated near-surface operator is not symmetric; on the 2-D Gaussian hill (OPT5, Δx 500 m,
CFL 0.6, no sponge) max|u| is bounded to 36 s then grows ×25 every 9 s (2.7e7 at 90 s), whereas the ghosts
(band 5) stay bounded over 90 s with k = 2 and k = 4. (On the 3-D hill, OPT3 500 m, the legacy march stayed
bounded over 60 s.)

## Callers still on the legacy path (20 Dec 2026)

| file | why not migrated yet |
|---|---|
| dev/cutCells/run3D.jl (without `FLEXOPT_GHOST=1`) | 3-D curved surfaces: the ghosts with the transposed test make the explicit 2-correction march diverge (the lumped predictor; implicit march stable). Flat / layered 3-D runs use the ghosts. |
| helpers/cmame/paper_figures/hill3DField.jl | 3-D hill wavefield figure: same reason (assembled sparse path, no ghost version) |
| helpers/cmame/paper_figures/hillField.jl | 2-D hill snapshots of the CMAME figure: to be rerun with `FLEXOPT_GHOST=1` |
| dev/cutCells/tiltedPlane.jl (without `FLEXOPT_GHOST=1`) | earlier CMAME 2-D results; the ghost path is the one to use |
| dev/cutCells/freeEnd1D.jl, paper1D.jl, dev/stencilKernel/lumping1D.jl | 1-D free end: no 1-D ghost map yet |
| dev/cutCells/run.jl | unit checks of the legacy functions |
| dev/asama_dec2026/stages/cutcells.jl | Asama project (3-D topography): needs the 3-D curved-surface ghosts (see above) |
| helpers/cutCellElastic3D.jl, helpers/cutCellElasticFreq3D.jl | 3-D helpers (time / frequency): same |

Material values across an interface: the cell-averaged moduli (arithmetic ρ, harmonic μ and λ + 2μ) of the
CMAME layered tests are in dev/cutCells/geometryCases3D.jl (`case3DModuli`), not in src; they are to be replaced
by Nitsche-OPT interfaces (2-D/3-D under way).
