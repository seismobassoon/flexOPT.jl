# flexOPT.jl

> [!IMPORTANT]
> **Using flexOPT.jl? Please cite it, and come and talk to us.**
>
> Any article, thesis, report, talk or product that uses flexOPT.jl, its results, or ideas taken from its code is expected to cite **all three**:
>
> 1. the code: https://github.com/seismobassoon/flexOPT.jl
> 2. the archived software: https://doi.org/10.5281/zenodo.25457075
> 3. the theory: Fuji & Duretz, https://arxiv.org/abs/2505.02320 (until the peer-reviewed article is published)
>
> If you redistribute flexOPT.jl or build on its code, even in part, modified or translated to another language, the [licence](LICENSE) (GPL-3.0-or-later, with an attribution term under section 7(b)) **requires** you to keep the attribution to Nobuaki Fuji and to pass your version on under the same licence, with its source code.
>
> **Nobuaki Fuji is happy to collaborate**: if flexOPT.jl is useful for your project, please get in touch, for example by [opening an issue](https://github.com/seismobassoon/flexOPT.jl/issues).

Ready-to-paste sentence and BibTeX: [How to cite flexOPT.jl](#how-to-cite-flexoptjl).

flexOPT.jl is implemented in Julia. For a long time, it has been a hand-made code but from July 2026, I allowed myself to use Codex-chatGPT to prepare notebooks, to debug and to harmonise the codes.
Actually flexOPT.jl can read various types of Earth and planet 1D models, pictures and propose optimally accurate operators (Fuji & Duretz 2025) for any (linear) partial differential equations with boundary conditions, and compute neutrino oscillation using realistic flux and detector effects.

The notebooks in `notebooks/` provide demos and exploratory workflows.

The neutrino oscillation module (`src/Neurthino/`) is adapted from [Neurthino.jl](https://github.com/KM3NeT/Neurthino.jl) by Johannes Schumann and Tamas Gal (MIT License, see [`LICENSES/Neurthino-MIT.md`](LICENSES/Neurthino-MIT.md)).

To ask a question, report a problem or propose a change, see [`CONTRIBUTING.md`](CONTRIBUTING.md).

## How to cite flexOPT.jl

If you use flexOPT.jl in any work (article, thesis, report, poster, talk), please include the following sentence in your methods section, completing the bracket with what you computed, and cite both references below:

> For the computation of [*e.g. synthetic seismograms / the Poisson problem / neutrino oscillation probabilities / …*], we used flexOPT.jl (Fuji & Duretz, 2025; https://github.com/seismobassoon/flexOPT.jl; https://doi.org/10.5281/zenodo.25457075), an open-source Julia package that automatically derives optimally accurate operators for arbitrary linear partial differential equations with boundary conditions, and couples them with 1-D, 2-D and 3-D Earth and planetary models, seismic waveform modelling and neutrino oscillation computations.

Please also state the commit hash you used (`git rev-parse --short HEAD`) so that results can be reproduced.

```bibtex
@misc{fuji2025optimally,
  author        = {Fuji, Nobuaki and Duretz, Thibault},
  title         = {Optimally accurate operators for partial differential equations},
  year          = {2025},
  eprint        = {2505.02320},
  archivePrefix = {arXiv},
  primaryClass  = {physics.geo-ph},
  doi           = {10.48550/arXiv.2505.02320},
  url           = {https://arxiv.org/abs/2505.02320}
}

@misc{flexOPTjl,
  author       = {Fuji, Nobuaki and contributors},
  title        = {flexOPT.jl: a Julia platform for optimally accurate operators applied to Earth and planetary sciences},
  year         = {2026},
  howpublished = {\url{https://github.com/seismobassoon/flexOPT.jl}},
  doi          = {10.5281/zenodo.25457075},
  note         = {Commit <hash>}
}
```

This section will be updated once the peer-reviewed article is published.

## Reproducing the figures and tables of the paper (Fuji & Duretz, submitted to CMAME)

Everything is in `helpers/cmame/`; the header of each script says what it reads and writes.
The code version used for the submitted manuscript is the release tagged `beforeSubmission`
(archived on Zenodo: version used for the manuscript https://doi.org/10.5281/zenodo.25457076, all versions https://doi.org/10.5281/zenodo.25457075).

1. **Figures and tables from the saved results (no computation, minutes):**

   ```bash
   julia --project=. helpers/cmame/paper_figures/make.jl            # 1-D, dispersion, 2-D convergence, 2-D cost, spherical
   julia --project=. helpers/cmame/paper_figures/make_hf3D.jl       # 3-D table and waveforms
   ```
   The other `helpers/cmame/paper_figures/make_*.jl` scripts draw the schematic figures, the wavefield
   snapshots and the 3-D hill. They read the tables and logs kept in git
   (`helpers/cmame/outputs/**/*.csv`, `helpers/cmame/paper_figures/data/`, `helpers/cmame/paper_figures/*.csv`).
   The raw results (`*.jld2`: traces, timings) are not in git; `costAnalysis.jl` and
   `paper_figures/costSplit.jl`, which rebuild those tables, need them (step 2).

2. **Recomputing the results (hours):**
   * 2-D topography and cost benchmark (flat free surface, Gaussian hill, cut cells):
     `helpers/cmame/costFlexOPT.jl` driven by the queue scripts `helpers/cmame/run*Queue.sh`;
     then `helpers/cmame/costAnalysis.jl` (errors against SPECFEM2D);
   * 3-D benchmarks: `dev/cutCells/run3D.jl` (queues `helpers/cmame/runCost3DMF.sh`,
     `runLayer3D*.sh`), then `helpers/cmame/cost3DAnalysis.jl`;
   * spherically symmetric Earth: `dev/spherical1Delastic/run.jl` (stage `p8`);
   * stability spectra: `helpers/cmame/stability/spectrum.jl`.

   The march can run on a GPU: `FLEXOPT_GPU=metal` or `cuda`, with `FLEXOPT_GPU_FLOAT=auto`
   (see `src/numSolvers/matrixFree/README.md` for the choice between Float32 and Float64).
   Timings in the paper: Apple M1 Max, construction on 8 Julia threads (`julia -t 8`).

3. **Reference solutions from other codes** (SPECFEM2D, SPECFEM3D_Cartesian, the classic DSM codes
   TISH/TIPSV and DSM-TI) are not distributed here; their input files and the patches applied are
   described in the scripts that read them, and their outputs are compared as raw traces.

## Reproducible setup

Install Julia 1.13 with [juliaup](https://github.com/JuliaLang/juliaup) (`juliaup add 1.13`), clone this repository, and run this command from the clone:

```bash
julia +1.13 scripts/install_notebook_kernel.jl
```

The installer:

- activates the cloned repository rather than a user-global Julia environment;
- instantiates the versions recorded in `Manifest.toml`;
- precompiles with one task to avoid IJulia precompile-task failures;
- installs a Jupyter kernel named **flexOPT 8 threads 1.13**;
- embeds the absolute path of that user’s clone in their local kernelspec.

After installation, reload VS Code, open a notebook, and choose **Select Kernel → Jupyter Kernel → flexOPT 8 threads 1.13**.

To choose another thread count, set `FLEXOPT_THREADS` while installing. For example:

```bash
FLEXOPT_THREADS=4 julia scripts/install_notebook_kernel.jl
```

The committed notebooks expect the default 8-thread kernel. A different thread count can still be selected manually.

### If you still use Julia 1.12

flexOPT is moving to Julia 1.13. Julia 1.12 still works for now, with its own `Manifest-v1.12.toml`, but it will no longer be supported. After `git pull`:

```bash
julia scripts/update_julia.jl --dry-run    # shows the steps, does nothing
julia scripts/update_julia.jl              # does them, after asking you (--yes for a batch job on a cluster)
```

The script installs Julia 1.13 beside your present version, installs the recorded package versions, and runs the control benchmarks. It never removes Julia 1.12, modifies no file of the repository, and leaves your default `julia` as it is unless you add `--set-default`. Add `--kernel` for the Jupyter kernel.

On a cluster, if flexOPT stops while loading with `could not load library ... libmpifort.so ... undefined symbol`, the MPI library of a module loaded at login (Intel MPI, for example) is taken instead of the one Julia installs. Put `unset LD_LIBRARY_PATH` before `julia` in the job script.

## Check your installation (control benchmarks)

After a new download, or before you build on a modified version, check that your copy of flexOPT computes what it should:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'   # once, if you did not run the installer above
julia --project=. test/runtests.jl                    # quick level
julia --project=. test/runtests.jl full               # + tilted free surface, welded interface, all the equations
```

The benchmarks have exact solutions: 1-D and 2-D Poisson, SH, acoustic and elastic waves, numerical dispersion, and a complete seismogram. Their errors are compared with reference values, most of them those of the paper, and with the theoretical orders of convergence (2 for conventional finite differences, 4 for OPT3 in a homogeneous medium, 6 for OPT5 with the mixed test function).

The last line must be `RESULT: PASSED`. The quick level takes about 7 minutes on a 4-core machine, `full` about 12. The very first run also compiles flexOPT and its dependencies, which takes about 20 more minutes. If a benchmark fails although you did not change the code, please [open an issue](https://github.com/seismobassoon/flexOPT.jl/issues) with the whole output.

Details, list of what is and is not covered, and how to add a benchmark for a new development: [`test/README.md`](test/README.md).

## Notebooks outside the repository

A notebook may be stored anywhere. Select the installed flexOPT kernel. If it is launched with another kernel, set the clone location before running the notebook bootstrap:

```julia
ENV["FLEXOPT_ROOT"] = "/absolute/path/to/flexOPT"
```

The project files control package versions; thread count and clone path belong to each user’s local kernelspec and therefore are intentionally not stored in `Project.toml`.
