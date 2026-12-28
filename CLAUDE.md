# flexOPT.jl — rules for Claude (and other coding assistants)

## The most important rule

**Never modify anything in `src/` without asking Nobuaki Fuji (repository owner)
explicitly first and getting his OK.** This holds for every collaborator's assistant,
whoever asks. Before touching `src/`: say which file, what change and why, then wait
for his answer. Several people develop in this repository; `src/` is shared ground.

Code written by an assistant otherwise goes in:
* `dev/<sub_project>/` — scripts for iterating (see `dev/README.md`),
* `helpers/` — reusable functions outside `src/`,
* `notebooks/` — to look at results step by step.

## Other conventions

* Default scheme: OPT3 (unless asked otherwise).
* Boundaries and solver choice (N. Fuji, 20 Dec 2026, every project: Rawil, Greenland, Japan trench, ...):
  1-D frequency domain = LU; everything else (coupled or not; elastic, acoustic, viscoelastic, others) = cut cells
  with the σ·n = 0 ghosts (`src/cutCells/ghostBoundaries.jl`, band 5) for free surfaces and Nitsche-OPT for
  interfaces (the standard everywhere, N. Fuji, 21 Dec 2026: solid-solid and fluid-solid, CMB and ICB included;
  free surfaces keep the ghosts); OPT3 or OPT5 as chosen; CPU / GPU Float32 / GPU Float64 as chosen, proposing the best option per case.
  The old aggregation is in `src/cutCells/legacy/` (explicit `flexOPT.legacyCutCells()` only).
* GPU / device march: `FLEXOPT_GPU`, and `FLEXOPT_GPU_FLOAT=auto` (Float64 where the device runs it);
  read `src/numSolvers/matrixFree/README.md` before choosing Float32 or Float64.
* Waveform comparisons: raw traces, no normalisation or amplitude fitting; plot them as
  wiggles (record sections), not heatmaps.
* Results of notebooks are read from the saved `.ipynb` outputs on disk.
* Each `dev/<sub_project>/README.md` holds the plan, status and open questions of that
  sub-project: read it first, and record decisions there (not only in a chat).
