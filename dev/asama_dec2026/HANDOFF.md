# Asama example: handoff (11 Dec 2026)

`dev/asama_dec2026` is a complete 3-D flexOPT application on Asama volcano, prepared for you to learn the 3-D tools.
**Your 2-D paper comes first.** This example is here for when you are ready for 3-D. It builds on your 2-D work
and does not replace it (see the foreword of the guide).
Read in this order:

1. `guide/asama_flexOPT_guide.pdf`: the commands, step by step, with figures. Rebuild it with
   `cd dev/asama_dec2026/guide && xelatex asama_flexOPT_guide.tex` (twice). The PDF itself is not in git.
2. `README.md`: the decisions, the results and the open questions. Write yours there too.
3. The repository rules in `CLAUDE.md`. Above all: **never change `src/` without asking Nobuaki first.**
   Your scripts go in `dev/<your_project>/`, reusable functions in `helpers/`.

## First day

```sh
julia --project=. -t auto dev/asama_dec2026/run.jl model tiny        # minutes (GMT, CRUST1.0, NIED downloads once)
julia --project=. -t auto dev/asama_dec2026/run.jl stations tiny     # seconds
FLEXOPT_CPU_RECIPE=1 julia --project=. -t auto dev/asama_dec2026/run.jl cutcells tiny   # ~45 min the first time (OPT5 moments)
```

Then read the figures in `outputs/<step>_tiny/`. `wave` takes 1–2 h the first time (the volume operator
is built and cached in `data/operators/`, then the cut rows take ~20 min). `specfem` needs SPECFEM3D_Cartesian
in `../othersPackages/specfem3d` (see `stages/specfem.jl`). `freq` takes ~15 min, and `injection` ~3–4 h.

On stella: `sbatch dev/asama_dec2026/slurm_asama.sh <step> tiny` (compute nodes only; see §11 of the guide).

Everything expensive is cached by its parameters. If a figure fails with `SystemError: close: Operation timed out`
(file sync of the Documents folder), just rerun the step.

## What works and what is open

| Topic | Status |
|---|---|
| Box from p0, models A/B/C, Hi-net normals and ZNE | done |
| OPT3 cut cells on the true surface | done; vs SPECFEM3D: misfit P 0.4, S 0.25 |
| Absorbing layer | velocity sponge, the src default since 10 Dec |
| OPT5 3-D cut cells | geometry only; the 3-D OPT5 recipe build is too slow on the Mac |
| Visco-elastic time marching | in progress in flexOPT; use the frequency domain (`freq`) for small boxes |
| Frequency-domain LU | the bottleneck: 59 k unknowns → 16 GB. Try MUMPS/STRUMPACK or an iterative solver |
| Incoming-wave prediction (`injection`) | first test 10 Dec, see the README and §9 of the guide |
| `fine` case (dx 500 m) | configured, not run |

## Good next steps

* Run `injection` with S and ScS-like incidences (`INJ` in `stages/injection.jl`). Also try more stations:
  enlarge the box, or add Hi-net stations just outside it.
* Replace the synthetic data by real Hi-net first arrivals for one teleseismic event. You need a NIED login
  for the waveforms.
* Couple `injection` with `freq`: re-estimate the injection at every FWI iteration. That is the plan of §10 of
  the guide: first arrivals → injection, later coda → local waveform inversion, many phases.
