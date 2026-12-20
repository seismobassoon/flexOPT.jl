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
* GPU / device march: `FLEXOPT_GPU`, and `FLEXOPT_GPU_FLOAT=auto` (Float64 where the device runs it);
  read `src/numSolvers/matrixFree/README.md` before choosing Float32 or Float64.
* Waveform comparisons: raw traces, no normalisation or amplitude fitting; plot them as
  wiggles (record sections), not heatmaps.
* Results of notebooks are read from the saved `.ipynb` outputs on disk.
* Each `dev/<sub_project>/README.md` holds the plan, status and open questions of that
  sub-project: read it first, and record decisions there (not only in a chat).
