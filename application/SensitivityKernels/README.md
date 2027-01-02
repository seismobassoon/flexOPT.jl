# SensitivityKernels: finite-frequency kernels from strain Green's tensors

Sensitivity of body-wave **delays** and **waveforms** to Vp, Vsv, Vsh, density and attenuation, in a spherical 1-D Earth
(transversely isotropic, attenuating), for a real moment tensor. Everything comes from two sets of strain Green's tensors (SGT) computed
with the OPT5 operators of flexOPT:

* **source side**: 20 radial functions, from which the strain of any moment tensor follows;
* **station side**: 10 radial functions, for unit forces (Z, R, T) at the station.

These are the 20 + 10 functions of Zhao & Chevrot (2011). The kernel at a point is the product of the two strains with the derivative of the
elastic moduli. SH and P-SV waves and their cross terms are all kept, on the three components.

Status: **new** (December 2026 and January 2027, Claude-authored at N. Fuji's request). Runs with Julia 1.12 and 1.13. `src/` is only called, never changed.

## Run

From the repository root. On a cluster: inside `srun` or `sbatch`, never on the login node.

```sh
julia -t 4 --project=. application/SensitivityKernels/run.jl check
julia -t 4 --project=. application/SensitivityKernels/run.jl delay comp=T distance=60 azimuth=37 depth=150 t1=1040 t2=1170 period=50
julia -t 4 --project=. application/SensitivityKernels/run.jl waveforms data=application/SensitivityKernels/example events=1 period=50
```

Results go to `outputs/<task>/` (ignored by git), or to `out=folder`.

| option | default | meaning |
|---|---|---|
| `period` | 50 | shortest period (s). Filter: 0 below 3.5 mHz, 1 from 5 mHz to 1/period, 0 above 1.25/period |
| `model` | `prem` | `prem` (anisotropic from 24.4 to 220 km, no ocean) or `premiso` |
| `h` | 10 | node spacing of the radial solver (km) |
| `lat lon depth M` | 10, 140, 150, a test tensor | source of `delay`; `M=[Mrr,Mtt,Mpp,Mrt,Mrp,Mtp]` in 1e18 N m |
| `distance azimuth comp t1 t2` | 60, 37, T, 1040, 1170 | station, component (Z, R, T) and time window of `delay` |
| `cell` | 5 | size of the output cells of `delay` (degrees) |
| `data events every part` | `example/`, all, 6, all | tables, events, time step (s) of `waveforms`; `part=SH` or `PSV` to keep one type of wave |

## Outputs

**`delay`**
* `kernel.csv`: one line per cell and layer, with the delay (s) per unit dlnVp, dlnVsv, dlnVsh, dlnρ (speeds fixed) and d(1/Qμ). The numbers are
  already integrated over the volume of the cell, so δt is the plain sum of kernel × perturbation. **Positive = late.**
* `trace.csv`: the filtered seismogram in the window.

**`waveforms`** reads four tables in `data` (see `example/`): `events.csv`, `traces.csv`, `windows.csv` (component and time window of each trace) and
`blocks.csv` (limits of the blocks in degrees). Moments are in N m. **Latitudes are geocentric** everywhere: convert the geographic ones first. For each event `e` it writes little-endian Float32 arrays, first index fastest:
* `derivatives_e.f32`: [parameter (ln Vsh, ln Vsv, ln 1/Qμ, ln Vp); layer (16); block; sample], displacement in m;
* `samples_e.csv`: trace, window, component and time of each sample;
* `synthetics_e.f32`: [time (2048 samples, every 2 s from the origin time); Z, R, T; trace], displacement in m.

R points away from the source and T = up at the source × direction of the station: it points to the **left** when looking along the path.
The usual convention of data centres (T clockwise from R) has the opposite sign: change the sign of T data, or of these arrays, before comparing.
Finished events are skipped, so an interrupted run can simply be started again. Independent events can run as independent jobs.

From Julia: `include("application/SensitivityKernels/env.jl")`, `include(".../tasks.jl")`, then `delayKernel(; ...)` or `waveformKernel(...)`. Other radial
models: `premModel(; perturb, interfaces, vti, bulkQ)` in `lib/model.jl`; other layers: `LAYERS` in `lib/setup.jl`.

## Checks (`run.jl check`)

Period 50 s, default options, about 6 minutes with 3 threads (1 January 2027):

| check | difference |
|---|---|
| Reciprocity: source strain of a station force against the seismogram, 4 paths, Z R T | 0.4 % at worst |
| One scatterer off the source-station plane, against Cartesian strains differentiated from the displacement, 8 positions, Z R T, Vsv and Vsh | 0.2 % median, 0.4 % worst (78 % median with the wrong sign of the SH / P-SV cross terms) |
| S on T at 60°: kernels summed over the globe against two perturbed Earths, Vsv and Vsh at 530-660 and 1000-1200 km | 0.0 to 0.4 % |
| Same, density and 1/Qμ at 100-200 km | 0.5 % and 1.0 % |

The first two checks matter because a perturbed 1-D Earth cannot see the sign of the SH / P-SV cross terms: they cancel. In a wider set of windows
(S, SS, ScS, SKS, 50 and 30 s), the sums over the globe agree with perturbed Earths within about 1 % below 530 km and 1 to 5 % above 300 km.

Two traps met on the way, now handled in the code:
* the filter must act after the damping exp(-ηt) is removed. Applied to the damped spectrum it costs 5 to 15 % in late windows;
* above 300 km the depth points must be split at the discontinuities of PREM and at the source depth. Without this the error reaches 15 % for Vs and 32 % for Vp.

**A T window is not sensitive to Vsh alone**: with the full source (20 functions) Vsv takes a large share in the upper mantle, because P-SV waves
and the non-axial part of the SH scattering also reach the T component. Look at both columns before giving a T delay to Vsh.

## Limits

* First order (Born) and 1-D reference model only. Not compared with a 3-D simulation.
* Kernels tested at 50 and 30 s; at 20 s only the seismograms. Memory and time grow quickly with 1/period. With 4 threads, 30 s takes 3 to 5 minutes of tables per event, then about
  10 s per trace, and about 8 GB.
* Weak derivatives are less accurate in relative terms (up to 30 % where the signal is close to zero).
* Density kernels hold Vp, Vsv and Vsh fixed. Discontinuity depths are not included.

## Files

| file | content |
|---|---|
| `run.jl`, `tasks.jl`, `check.jl` | command line, the two products, the checks |
| `env.jl` | loads `src/` and the 1-D spherical solver of `dev/spherical1Delastic` and `dev/spherical1DelasticKernel` |
| `lib/setup.jl` | frequency band, filter, depth points, source and station tables |
| `lib/delayKernels.jl`, `lib/waveformKernels.jl` | SGT tables and kernels |
| `lib/model.jl` | PREM and perturbed PREM |
| `lib/sgt/` | radial functions of the SGT. Copy of three files of `dev/cmbSGT` (branch `claude/project-thread-aoyf86`, not yet in `main`) so that this folder works alone. Once that branch is merged, `env.jl` can load them from there |

Reference: Zhao, L. & Chevrot, S. (2011), *Geophys. J. Int.* **185**, 922 and 939.
