# InverseLab — M2 « Problème inverse » (IPGP, janvier 2027)

Two versions of the same lab (simulation, reciprocity, Fréchet kernels, travel-time kernels, inverse problems):

| | what | for whom |
|---|---|---|
| [`web/`](web/) | the whole lab in the browser (its own small JavaScript solver, no installation) — online at <https://seismobassoon.github.io/lab/> | everybody |
| [`pluto/`](pluto/) | one Pluto notebook per task (00 Bayes … 09 SeLFiE, plus 10 « Mon équation »), with the **real OPT recipes of flexOPT** (`helpers/famousOperators.jl`) assembled as sparse matrices, exact discrete adjoint | motivated students |

## Pluto version: install and open

1. Install Julia (1.13 recommended, 1.12 works) and the flexOPT environment as in [`application/README.md`](../README.md#1-install-once-1530-min-the-first-time)
   (`git clone https://github.com/seismobassoon/flexOPT.jl flexOPT`, then `julia --project=. -e 'using Pkg; Pkg.instantiate()'`).
2. Install Pluto once, in your default environment: `julia -e 'using Pkg; Pkg.add("Pluto")'`.
3. From the repository root: `julia -e 'using Pluto; Pluto.run()'`, then open a notebook of
   `application/InverseLab/pluto/` (`00_Bayes.jl` … `10_MonEquation.jl`, see [`pluto/README.md`](pluto/README.md))
   in the page that appears. 00, 01 and 08 are self-contained (no flexOPT needed).

The first opening installs PlutoUI and Plots in `pluto/plotenv/` (git-ignored, a few minutes).
The operators are read from `helpers/famousOperators/` (committed): nothing is rebuilt.
To rebuild or check them: `julia --project=. dev/inverseLab_jan2027/run.jl operators` / `verify` / `check`.

Nothing in `src/` was changed for this folder.
