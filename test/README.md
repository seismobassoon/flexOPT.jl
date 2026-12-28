# Control benchmarks of flexOPT.jl

Does this copy of flexOPT compute what it should? Every benchmark has an exact solution. The error of flexOPT is
compared with the reference value in `reference.toml`, and, where the theory gives one, with the expected order
of convergence. Nothing is plotted, nothing is read from `data/` (recipes are always rebuilt), and `src/` is not modified.

## Run

From the root of the repository, with Julia 1.12:

```bash
julia --project=. test/runtests.jl                    # quick level
julia --project=. test/runtests.jl full               # everything
julia --project=. test/runtests.jl orders1D march1D   # only these files
```

The last line is `RESULT: PASSED` or `RESULT: FAILED` followed by the names of the benchmarks concerned
(the exit code is 0 or 1).

| file | level | what is checked | reference |
|---|---|---|---|
| `moments` | quick | moments of the test function, predicted orders, optimal weights (4/15, 11/15) | exact rationals |
| `orders1D` | quick | 1-D Poisson and SH, FD3 / OPT3 / OPT5mix, homogeneous and heterogeneous: solution error, order 2 / 4 / 6 | values of the paper |
| `orders2D` | quick | 2-D Poisson, acoustic, elastic P-SV, FD3 / OPT3: residual on 16 × 16 points | values of the paper |
| `dispersion1D` | quick | phase velocity error at 5 and 10 points per wavelength | values of the paper |
| `march1D` | quick | recipe, numerical operator, time marching, seismogram against the exact one (raw traces) | measured here |
| `nitscheBar1D` | full | welded interface between two nodes, Nitsche-OPT, OPT5 | value of `dev/famousReorg_dec2026` |
| `freeSurface2D` | full | σ·n = 0 on a plane tilted by 20° (cut cells + ghosts), incident P and SV | measured here, order 2 |
| `gallery` | full | every entry of `famousEquations` builds | – |

"Values of the paper": `helpers/cmame/outputs/*.csv`, computed on an Apple M1 Max. "Measured here": Linux x86_64,
Julia 1.12.7, `main` bb2f571, 28 December 2026.

Not covered: GPU, 3-D, spherical 1-D, viscoelasticity, fluid–solid coupling, long-time stability, neutrinos,
reading of planetary models.

## If a benchmark fails

* You did not change the code: please [open an issue](https://github.com/seismobassoon/flexOPT.jl/issues) with the
  whole output (it contains the Julia version and the machine).
* You changed the code: `FAILED (larger)` is an error that grew. `CHANGED (smaller)` also fails on purpose: the
  numerics changed, and that has to be seen even when it is an improvement.

On a machine without a screen, GLMakie and GMT may fail to compile. flexOPT is then loaded without them; the
benchmarks do not need them.

## For developers

* Run the quick level before every merge into `main`, and `full` after a change of `src/cutCells` or `famousEquations`.
* When a change of the numerics is wanted: copy the new values from `test/last_run.toml` (written by each run, not in
  git) into `reference.toml`, and explain why in the commit message. A new value needs N. Fuji's approval, like `src/`.
* New development, new benchmark: write `benchmarks/<name>.jl` with an exact solution, call
  `check("name", error)` (and `checkOrder`, `checkSmall`), add the name to `QUICK_FILES` or `FULL_FILES` in
  `runtests.jl`, and its value to `reference.toml`.
