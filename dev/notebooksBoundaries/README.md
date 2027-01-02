# Boundary conditions of the older notebooks

Asked by N. Fuji, 30 Dec 2026: the older notebooks still used old boundary conditions. Rule applied
(CLAUDE.md, 20-21 Dec 2026): free surface = cut cells with the σ·n = 0 ghosts
(`src/cutCells/ghostBoundaries.jl`), Nitsche-OPT for interfaces. `src/` is not modified.

## What changed

* `helpers/ghostFreeSurface.jl`: one call, `ghostFreeSurface(recipe, parameters, models, φ, axes; ...)`, in 2-D and
  3-D. φ <= 0 in the solid. It returns a full-size prepared system that `propagateLinearSystem` marches as before.
* `helpers/surfaceTopography.jl`: `boxSurfaceHeight(boxGrids)`, the height of the ground (not the stair-step mask),
  read from the same GMT grid as `getParamsAndTopo`.

| notebook | before | now |
|---|---|---|
| propagateInside_run | mirror patches | `free_surface = :none / :ghost`, surface between nodes, optional relief |
| HomogeneousElastic2DBenchmark, _DC, HeterogeneousElastic2DBenchmark, Elastic2DtopoBenchmark_oct2026 | pinned void / clipped rows (option) | ghosts (option `applyFreeSurface = true`) |
| HomogeneousElastic2DBenchmark_FreeSurface | clipped, shifted and Takeuchi variants | ghosts for OPT3, OPT5 and convFD3 |
| Elastic2DtopoBenchmark_sep2026, KirishimaElastic2DBenchmark | stair steps | ghosts on the true height, also given to SPECFEM2D |
| SimuKirishima | stair steps, 2-D and 3-D | ghosts on the true height, 2-D and 3-D |
| SimuAso | height guessed from the mask | true height |
| ElasticLHSOperatorAudit | - | `variationalForm = :strong` for the collocation recipe |

The ordinary three-point FD (FD3, src/) keeps a stair-step free surface, corrected on 31 Dec 2026: see the last section.

## Limits

* The march must be implicit (`scheme = :direct`, or BiCGStab in 3-D). The explicit march needs SPAI in the band.
* No ghost free surface for OPT4 (even stencil).
* Acoustic: the ghosts carry ∂u/∂n = 0, a rigid wall if u is a pressure, a free surface if it is a potential of
  SH type. A pressure-release surface (u = 0) is not provided.
* Water (Vs = 0) counts as void: the surface is the sea floor, without fluid coupling.
* None of these notebooks cuts an interface: the inclusions of HeterogeneousElastic2DBenchmark are smooth, and the
  layers of the NIED / planet1D models of Kirishima and Aso are still interpolated by the recipe. Nitsche-OPT would
  need the depth of each interface as a surface: open question for N. Fuji.

## Checks (`check2D.jl`)

Homogeneous half-space, force normal to the surface, 8 H below the surface, raw differences at four receivers with the run whose
flat surface lies on the nodes. H = Δx at 12 points per S wavelength (`RES=1`), 2 Δx at 24 (`RES=2`).

| scheme | points per S wavelength | tilted 20° | flat, 0.37 Δx off the nodes |
|---|---|---|---|
| OPT3 | 12 | 5.1 / 7.0 / 9.2 / 6.7 % | 5.6 / 9.1 / 4.8 / 3.6 % (with sponge, 500 Δx/vs) |
| OPT3 | 24 | 1.4 / 1.4 / 2.1 / 2.0 % | 1.2 / 0.7 / 0.6 / 0.2 % |
| OPT5 | 12 | 2.5 / 4.0 / 1.9 / 1.3 % | - |
| OPT5 | 24 | 0.6 / 1.0 / 0.5 / 2.5 % | 0.7 / 1.2 / 0.6 / 0.4 % |
| convFD3 | 24 | 1.2 / 1.5 / 1.5 / 0.8 % | 1.0 / 0.7 / 1.0 / 0.5 % |

Long march, 1000 Δx/vs in a closed box: OPT3 and OPT5 bounded for the three surfaces (the maximum by quarter does not
grow). With the Cerjan sponge the field decays from 50 to 0.24 in 500 Δx/vs.

### Against an exact solution (`rayleigh2D.jl`)

Rayleigh wave packet of a homogeneous half-space, exact at two time levels, then marched over 3 wavelengths. Raw
difference with the exact packet, down to one wavelength:

| scheme | points per wavelength | flat | tilted 20° | flat, 0.37 Δx off the nodes |
|---|---|---|---|---|
| OPT3 | 12 | 17.7 % | 15.4 % | 5.4 % |
| OPT3 | 24 | 2.2 % | 3.7 % | 2.5 % |
| OPT5 | 12 | 7.5 % | 2.9 % | 4.8 % |
| convFD3 | 24 | 4.1 % | 3.8 % | - |
| FD3 (its own free surface) | 12 | 54.7 % | - | - |
| FD3 (its own free surface) | 24 | 61.4 % | - | - |

### OPT7 and the slope of the surface (1 Jan 2027, `rayleigh2D.jl`, `ghostFitScan.jl`)

Trial of OPT7 (7 points, `SCHEME=OPT7`) in 2-D with the cut surface: it runs with the recipe, cut rows and ghosts of `src/` as they are.
Same packet, 12 points per wavelength, surface 0.3 Δx off the nodes:

| slope | OPT3 | OPT5 | OPT7 |
|---|---|---|---|
| 0° | 3.7 % | 3.7 % | 2.1 % |
| 10° | 12.0 % | 5.0 % | 4.4 % |
| 20° | 15.6 % | 2.8 % | 2.1 % |
| 35° | 24.3 % | 3.4 % | 3.2 % |
| 45° | 25.7 % | 1.6 % | 1.2 % |

* Flat, 24 points: 2.2 / 1.7 / 1.1 %, about first order for the three schemes; halving the time step changes nothing. The surface limits
  OPT5 and OPT7: OPT5 is worth its cost on a relief, OPT7 adds little as long as the ghosts are what they are.
* Fit of the ghosts (degree, radius, Gaussian width in cells; default 2, 3.5, 2). Width 1 or 1.5 is better on the flat surface (OPT3 2.0 %,
  OPT5 2.0 % with 1) but worse at 20° (OPT5 2.9 % with 2, 26 % with 1.5, 6.0 % with 1). Degree 3 with width 2 is worse on the flat surface
  and unstable with width 1. The default stays.
* Growth of the free modes of a small disk (`GROWTH=1`), default fit: 2.4e-3 (OPT3), 2.8e-3 (OPT5), 2.8e-3 vs/Δx (OPT7), at angular
  frequencies above 3 vs/Δx, i.e. at 2 points per S wavelength or less.

## Notebooks run in the cloud (30-31 Dec 2026, Julia 1.13, Linux CPU)

Shortened (1 to 3 s of signal, smaller boxes) and with a synthetic relief instead of GMT / NIED, so these runs show that
the cells work together, not that the full-size results are right.

* Run to the end, except the SPECFEM2D cells: propagateInside_run, ElasticLHSOperatorAudit,
  HomogeneousElastic2DBenchmark_FreeSurface, HomogeneousElastic2DBenchmark_DC and HeterogeneousElastic2DBenchmark (both
  with `applyFreeSurface = true`), Elastic2DtopoBenchmark_sep2026 (flat stage with `quickRun = true`, then flat and
  topographic Kirishima), Elastic2DtopoBenchmark_oct2026 (default, no free surface: its box does not reach z = 0, and
  the option stops with "φ must change sign inside the grid"), SimuKirishima 2-D and 3-D (small box).
* Partly: HomogeneousElastic2DBenchmark (up to the propagation, default options).
* Not run: SimuAso, KirishimaElastic2DBenchmark, every SPECFEM2D cell, the real GMT / NIED data, Metal.
* Memory: the flat stage of Elastic2DtopoBenchmark_sep2026 at full size (three operators, 721 x 721 nodes)
  was killed at 14 GB.

## Corrected after the runs on the Mac (31 Dec 2026)

The Julia-upgrade thread ran the notebooks on the Mac with SPECFEM2D and the real GMT / NIED data. Errors of the notebooks
themselves (all older than this work except the frequency of SimuKirishima), corrected without touching `src/`:

* **ElasticLHSOperatorAudit**: on Metal (Float32) OPT4 misses the λ/μ threshold (3.1e-6 for 2.4e-6), and the file was then not
  written for any scheme. Now one verdict per scheme, always written; a notebook refuses only the schemes it uses that
  failed. The threshold is unchanged.
* **HomogeneousElastic2DBenchmark_DC**: the OPT source had the opposite sign. The entry in `famousEquations` has the source
  +∇·m, while the force equivalent to a moment tensor is -∇·(M δ): m = -M δ.
* **HeterogeneousElastic2DBenchmark**: OPT had velocity anomalies half as strong as FD3 and SPECFEM2D. Same numbers now.
* **SimuKirishima 2-D / KirishimaElastic2DBenchmark**: SPECFEM2D used its own Ricker (another delay, no common time
  origin) while OPT used a Ricker cut at t = 0; receivers were all at the mean height; the velocity came from
  displacements sampled every 0.1 s, i.e. three samples per period. Now the same whole Ricker, the same receivers, the same
  time difference for all, samples every 0.05 s. The frequency is ten points per median S wavelength of the solvers' grid
  (200 m) instead of the model grid (100 m), so half of what it was. Bundles must be exported again, and SPECFEM2D runs
  again in a new folder (`..._sameSource`).
* **Elastic2DtopoBenchmark_sep2026**: same whole Ricker (it was cut at t = 0).

Checked in the cloud with shortened runs on a 500 m grid, corrected FD3 as the comparison: _DC OPT3-FD3 correlation +0.995
(it was -1); at 10 km the S peak is 1.46 for OPT3, 1.16 for FD3, and 1.61 for FD3 refined to 62.5 m.
HeterogeneousElastic2DBenchmark: correlation 0.999, raw difference 3 to 5 %. SimuKirishima 2-D runs to the end, **but OPT3
and convFD3 still differ by 60 to 116 % at the surface** (synthetic relief, 1.6 Hz, 200 m, 10 s): ten points per median S
wavelength are too few next to the slow surface. See the next section for OPT5 against SPECFEM2D on the Mac.

## Runs on the Mac against SPECFEM2D (31 Dec 2026)

Julia 1.13.4, Metal, real GMT / NIED data, version dd7bd09, full-size notebooks run from top to bottom. Raw traces, no
amplitude fitting; correlation / RMS difference relative to SPECFEM2D.

| Notebook | OPT5 | OPT3 | convFD3 | FD3 (corrected) |
|---|---|---|---|---|
| HomogeneousElastic2DBenchmark_DC | | 0.9985-0.9997 / 2.8-6.3 % | 3-10 % | 4.6-6.9 % |
| HeterogeneousElastic2DBenchmark, uz, mean | | 0.998 / 7.7 % | 0.997 / 8.9 % | 0.997 / 8.3 % |
| ..._FreeSurface, uz, z = 0 | 1.7 % | 2.3-6.5 % | 5.5-10.9 % | |
| ..._FreeSurface, uz, 10 km deep | 0.9996 / 3.0 % | 0.974 / 22.9 % | 0.944 / 32.3 % | |
| KirishimaElastic2DBenchmark (flat), vz, mean | 0.968 / 26 % | 0.847 / 76 % | 0.341 / 154 % | |
| the same, above the source | 5.8 % | 8 % | 21 % | |

* ElasticLHSOperatorAudit: OPT3, OPT5 and convFD3 accepted, OPT4 refused (3.1e-6, Float32).
* FreeSurface: the error of OPT3 is not largest at the surface (mean 5 % at z = 0, 39 % at 5 km, 7 % at 15 km).
* Heterogeneous, x = 0 km: 16 %, a peak too strong. It is the grid: FD3 gives 0.01100, 0.01033, 0.01008 at 250, 125, 62.5 m,
  SPECFEM2D 0.01026.
* Kirishima, 1.85 Hz, 8 to 9 points per S wavelength at the surface: use OPT5 or a lower frequency. Propagation: SPECFEM2D
  233 s, convFD3 475 s, OPT3 480 s, OPT5 1283 s. After 13 s OPT3 and OPT5 share arrivals that SPECFEM2D does not have
  (probably the absorbing edges); SPECFEM2D has small arrivals at 6-11 s that OPT does not have (see the density below).
* Elastic2DtopoBenchmark_sep2026, stage 1 (homogeneous, flat free surface, 14 s, 86 min, 38 GB), uz, 56 receivers from the
  surface to 25 km: OPT5 0.9999 / 1.4 %, OPT3 0.996 / 7.7 %, convFD3 0.992 / 11.6 %. At the surface, 30 km from the
  epicentre: 2.3, 15.7 and 18.7 %. These numbers are taken at the stored times; `waveform_metrics` interpolates between them and
  gives 2.2, 8.0 and 11.6 %, so the small OPT5 errors of the table above are probably a little too high.
* The same notebook used to stop at stage 2: its loading cells included the same modules a second time and every exported name
  became ambiguous. Those cells now load a module only if it is missing (checked on the Mac after stage 1).
* Stage 2 (Kirishima, flat then with topography) at its size (100 m, 30 s, 34 253 steps, three schemes) would take 14 to 22 h on
  the Mac (estimate). On 200 m (1.86 Hz, 2 h 38, 41 GB), uz, mean of 5 receivers, before the correction of the edges below:
  flat OPT5 0.86 / 67 %, OPT3 0.73 / 103 %, convFD3 0.42 / 152 %; topography OPT5 0.80 / 83 %, OPT3 0.78 / 86 %,
  convFD3 0.34 / 164 %. P waves alone, OPT5: 12 % flat, 22 % with topography.
* Kirishima gives the same traces in Julia 1.12.6 and 1.13.4 (1e-12 of the maximum): the version is not the cause.
* Elastic2DtopoBenchmark_oct2026 (no free surface, 0.83 Hz, 6.4 s), uz, mean of 5 receivers, homogeneous / Kirishima model: OPT5
  2.9 / 2.7 %, OPT3 4.4 / 4.1 %, FD3 6.1 / 5.6 %, convFD3 8.6 / 7.3 %. The notebook stops convFD3 at 5.85 s in the
  Kirishima model on purpose, before the edges reflect (`runConvFDBeyondBoundarySafeTime`). 52 min, 38 GB.
* Not run: SimuAso. Not compared with SPECFEM2D: SimuKirishima with topography and in 3-D.

## Absorbing edges of the Kirishima runs (1 Jan 2027, `spongeReflection.jl`)

The velocity sponge of `CerjanBoundarySpec` multiplies the velocity by exp(-damping dist²) at **every step**, so its strength per
second grows as 1/dt. With the usual 0.0053 and the small steps of these notebooks it is a wall: an exact Rayleigh packet
(OPT3, ghosts, 12 points per wavelength, 24 cells of sponge) comes back with 27 % of its velocity, and a thicker layer does not help.

| damping, 24 cells | 5.3e-3 | 5e-4 | 1e-4 | 5.6e-5 (`spongeDamping`) | 2e-5 | 1e-5 |
|---|---|---|---|---|---|---|
| velocity sent back | 26.9 % | 6.2 % | 1.0 % | 0.6 % | 7.1 % | 23.2 % |

`spongeDamping(width, Vs dt / h)` in `helpers/ghostFreeSurface.jl` gives the damping from the width and the time step
(two-way amplitude 1e-3); the notebooks use it for OPT wherever a sponge can be switched on. SimuKirishima 2-D also had only
6 cells of 200 m, now 24. Not changed: the default 0.0053 of `src/`, the sponge of the FD3 solvers (`elasticWave2D.jl`,
`elasticWave3D.jl`: it damps the displacement, also at every step), and the 3 cells of SimuKirishima 3-D OPT, which are too
few. Runs of other projects that use 0.0053 with a small step should be checked.

### Kirishima with these edges, then at half the frequency

Correlation / RMS difference with SPECFEM2D, **full 30 s**, 200 m grid, mean of 5 receivers. (The 26 / 76 / 154 % of the table above
stop before any wave can come back from the edges: 5.6 to 8.9 s, often before the surface wave arrives. The edges do not
change them.)

| vz, flat (KirishimaElastic2DBenchmark) | OPT5 | OPT3 | convFD3 |
|---|---|---|---|
| 1.85 Hz, old edges | 0.84 / 66 % | 0.76 / 118 % | 0.23 / 220 % |
| 1.85 Hz, new edges | 0.94 / 35 % | 0.80 / 101 % | 0.23 / 205 % |
| 0.92 Hz, new edges (48 cells) | 0.997 / 8 % | 0.989 / 15 % | 0.89 / 48 % |

| uz at 1.86 Hz (Elastic2DtopoBenchmark_sep2026, stage 2) | OPT5 | OPT3 | convFD3 |
|---|---|---|---|
| flat, old / new edges | 67 / 46 % | 103 / 91 % | 152 / 144 % |
| topography, old / new edges | 83 / 68 % | 86 / 73 % | 164 / 157 % |

So what was left on the flat model was the grid: 8.7 points per S wavelength at the surface at 1.85 Hz, 17.5 at 0.92 Hz. Both Kirishima
notebooks now take 20 points per median S wavelength and 48 cells of sponge. SPECFEM2D had small late arrivals that OPT did not have: the constant density of the OPT model (corrected below).
KirishimaElastic2DBenchmark now puts the frequency in the name of the SPECFEM2D folder, so old traces are not read again.

With topography (Elastic2DtopoBenchmark_sep2026, stage 2b, 200 m grid, 0.93 Hz, 30 s, mean of 5 receivers), for three element sizes of SPECFEM2D:

| | 800 m | 400 m | 200 m |
|---|---|---|---|
| ux OPT5 / OPT3 / convFD3 | 23 / 21 / 32 % | 18 / 17 / 30 % | 17 / 16 / 31 % |
| uz OPT5 / OPT3 / convFD3 | 15 / 15 / 56 % | 14 / 14 / 57 % | 14 / 15 / 58 % |

SPECFEM2D itself changes by 11 % (ux) from 800 to 200 m, and by 4 % from 400 to 200 m: the notebook now uses elements of two cells
(400 m here) instead of four, because straight 800 m elements cut the relief by up to 85 m.

**Force and density (corrected after these runs).** OPT5 and OPT3 were 7 to 13 % too strong at every receiver. ρ, λ and μ
are divided by a reference density, so the force must be divided by the same density; both Kirishima notebooks divided it by the
density at the source, which is lower. SimuKirishima 2-D also had a constant density. Both are corrected; the numbers above are from before.
With the force corrected (the stored traces times 2600 / 2900, both read in the model, nothing fitted), against the 200 m elements:

| | OPT5 | OPT3 | convFD3 |
|---|---|---|---|
| ux | 0.994 / 10.7 % | 0.993 / 10.7 % | 0.940 / 29.2 % |
| uz | 0.998 / 6.6 % | 0.996 / 8.9 % | 0.848 / 52.7 % |

The amplitude of OPT5 is then within 1 % of SPECFEM2D on average. The corrected notebook itself was not run again at this size.

KirishimaElastic2DBenchmark (flat, 0.92 Hz, 30 s), run again with the real density: vz OPT5 0.998 / 6 %, OPT3 0.990 / 14 %, convFD3
0.894 / 47 %; vx (without the receiver above the source, where it is almost zero) 6, 14 and 35 %. The small late arrivals are there now.
What is left grows with the distance to the source, more for OPT3 and convFD3, as dispersion does.

## Three dimensions: Kirishima and Aso against SPECFEM3D (1 Jan 2027, `volcano3D.jl`)

Model and relief of SimuKirishima and SimuAso (NIED / planet1D, GMT) around the summit, one vertical force 4 cells below it, 11 receivers
2 to 3 cells under the ground. OPT3 with the ghost free surface on the real relief and an implicit march; SPECFEM3D
(`helpers/specfem3DVolume.jl`) reads the same nodal model as a tomography file. Raw displacements, all receivers together,
correlation / RMS difference / amplitude:

| | grid, frequency, duration | ux | uy | uz |
|---|---|---|---|---|
| Kirishima OPT3 | 41 x 41 x 26 nodes of 400 m, 0.396 Hz, 12.3 s | 0.989 / 14.9 % / 0.956 | 0.988 / 15.4 % / 0.965 | 0.999 / 4.6 % / 0.992 |
| Aso OPT3 | 41 x 41 x 27 nodes of 250 m, 0.640 Hz, 7.4 s | 0.991 / 13.4 % / 0.991 | 0.991 / 13.8 % / 0.966 | 0.997 / 7.9 % / 1.027 |
| Kirishima FD3 (`src/elasticWave3D.jl`) | same | 253 % | 340 % | 57 % |
| Aso FD3 | same | diverges | diverges | diverges |

* uz is 10 to 20 times larger than ux and uy. For Kirishima most of the difference in ux and uy is at the end of the traces; for Aso half of
  it is in the main arrival, mostly above the source. Not separated: the grid, the 20 cells of sponge (one median S wavelength; about
  4 to 6 % of a Rayleigh wave comes back in 2-D with 12 cells at 12 points per wavelength), and SPECFEM3D itself (one element size only, 2 cells).
* **Edges and mesh of SPECFEM3D** (Kirishima, later on 1 Jan 2027). The same OPT3 run against other SPECFEM3D runs, RMS ux / uy / uz:

  | SPECFEM3D | RMS | of which the end of the traces |
  |---|---|---|
  | margin 8 km, elements of 800 m (table above) | 14.9 / 15.4 / 4.6 % | 12.3 / 11.7 / 2.8 % |
  | margin 16 km, 800 m | 11.9 / 12.8 / 4.5 % | 8.4 / 7.9 / 2.8 % |
  | margin 16 km, 400 m | 11.9 / 11.5 / 4.5 % | 8.2 / 8.0 / 2.8 % |

  The first reference had its edges too close for the end of the traces. SPECFEM3D itself changes by 3.9 / 4.2 / 0.7 % from 800 to 400 m.
  Use `MARGIN=16000`; the sponge of OPT3 is not tested yet.
* **convFD3** (Kirishima, against the first SPECFEM3D): 24.1 / 44.0 / 9.7 %, mostly in the main arrival; stable.
* 20 points per median S wavelength, as in 2-D. About 33 min and 37 GB per case on an M1 Max; SPECFEM3D takes 50 s.
* FD3 has a zero normal gradient on a stair-step instead of σ·n = 0. On a small synthetic relief its first vertical arrivals agree with OPT3,
  not its horizontal ones. Why it grows on Aso was not looked into; `src/` is unchanged.
* SimuAso had no wave propagation. The 3-D part of SimuKirishima is only an illustration: 2 Hz on a 1 km grid, 3 cells of sponge, each
  result normalised by its own peak.

**Towards 1 % (1 Jan 2027, N. Fuji: elastic Kirishima is accepted when OPT5 is under 1 % of a SPECFEM3D in a wider medium).**

* *SPECFEM3D as a reference.* Kirishima, 400 m elements: 16 instead of 32 km of margin changes 0.16 / 0.20 / 0.11 %, a model file four times
  finer 0.1 %. Small synthetic relief: 400 against 267 m elements 0.40 / 0.38 / 0.23 %, 800 m about 3 %. So 400 m and 16 km are enough to judge
  1 % on that relief; 200 m on Kirishima still to do.
* *OPT on that relief*, source 10 cells under the summit, RMS ux / uy / uz:

  | | first 5 s | whole trace (8 s) |
  |---|---|---|
  | OPT5, 20 cells of sponge | 0.47 / 0.51 / 0.30 % | 4.3 / 4.7 / 4.0 % |
  | OPT5, 12 cells | - | 16.3 / 17.6 / 11.5 % |
  | OPT3, 20 cells | 2.8 / 2.8 / 1.9 % | 6.3 / 6.7 / 4.5 % |

  OPT5 is under 1 % until the sponge matters. The rest grows when the traces with 12 and 20 cells separate; a wider sponge has to confirm it.
* *Sponge.* `spongeDamping` with `reflection=5e-2` instead of 1e-3 (`REFLECTION`): too stiff a sponge sends waves back. That relief, 8 s: OPT5
  2.0 / 2.2 / 2.2 % with 20 cells, 1.0 / 1.1 / 0.9 % with 32; OPT3 4.5 / 4.7 / 2.1 % with 32.
* *Kirishima*, source 4 km under the summit (10 cells), 400 m, 12.3 s, against SPECFEM3D with 200 m elements:

  | | first 5 s | first 8 s | whole trace | memory, time |
  |---|---|---|---|---|
  | SPECFEM3D, 400 m | 0.21 / 0.28 / 0.21 % | 0.39 / 0.46 / 0.20 % | 0.41 / 0.49 / 0.20 % | |
  | OPT5, 30 cells of sponge | 1.86 / 0.98 / 0.96 % | 2.19 / 1.55 / 1.21 % | 2.99 / 3.01 / 1.90 % | 289 GB, 2 h 36 |
  | OPT3, 40 cells of sponge | 4.30 / 3.52 / 2.02 % | 6.56 / 6.16 / 1.97 % | 6.60 / 6.22 / 2.07 % | 133 GB, 1 h 07 |

  Not under 1 %. Most of the early error of OPT5 is at the receiver under the summit (without it 0.7 / 0.7 / 0.2 % over 5 s); 30 points per wavelength
  instead of 20 help OPT3, not clearly OPT5.
* *Where the rest comes from: the fine relief.* Same set-up, OPT5 with 20 cells of sponge, SPECFEM3D 400 m, all receivers, before the edges matter:

  | | first 4 s | first 5 s | first 6 s |
  |---|---|---|---|
  | Kirishima | 1.51 / 0.98 / 0.79 % | 1.72 / 1.15 / 0.98 % | 2.08 / 1.62 / 1.03 % |
  | one rock everywhere (`UNIFORM=1`) | 1.52 / 0.91 / 0.90 % | 1.76 / 1.11 / 1.10 % | 2.12 / 1.60 / 1.11 % |
  | relief smoothed over 1.5 cells (`SMOOTH=1.5`) | 0.17 / 0.17 / 0.10 % | 0.33 / 0.34 / 0.11 % | 0.98 / 0.95 / 0.38 % |
  | both | 0.18 / 0.18 / 0.11 % | 0.33 / 0.33 / 0.09 % | 0.94 / 0.91 / 0.37 % |

  The rock plays no part. The smoothing takes up to 253 m off (summit 1451 instead of 1662 m), so this is no longer the real volcano: it says what a
  grid of 400 m can follow. It lowers slopes and curvatures together; which of the two matters is not known
  (steepest cell 32° before, 17° after; largest change of step between neighbouring cells, x and y added, 615 m before, 112 m after). Whole trace with the smoothed relief: running.
* *Source.* With the source 4 cells deep, receivers 2 or 3 cells away are wrong by several % in amplitude: the grid does not resolve a point force there.
* `helpers/cutRowsVariable.jl`: cut rows in a variable material without the full Taylor matrices, equal to `flexOPT.cutCellRows` to 4e-15
  (`cutRowsVariableCheck.jl`). OPT5 on 7618 cut nodes: 35 min in all with 32 cores requested, 92 GB.

**Rows of void (`voidRows.jl`).** The first Kirishima run gave half the amplitude (uz 60 %): the box stops 338 m above the summit, one
row of 400 m. The cut test functions of the first void row need the row above it too. With one row less than needed the equations are
incomplete and nothing said so. Needed above the highest solid node: 2 rows for OPT3, 3 for OPT5; more changes nothing (difference 0).
`ghostFreeSurface` now refuses less, and the box of SimuKirishima goes up to 3 km (its 3-D OPT grid of 1 km had one row; its 2-D OPT5
at 200 m had two: 6e-4 on the equations in a small test, against 5e-2 for OPT3 with one). The model of SimuKirishima is computed again at its next run.

## Found on the way: the ordinary FD3 (`src/elasticWave2D.jl`)

**Corrected in `src/elasticWave2D.jl` on 31 Dec 2026 with N. Fuji's OK**: change and tests in `fd3Proposal/`. What follows, and
the FD3 lines of the table above, describe the version before.

1. **Free surface.** At a surface node the stress is computed with a centred difference that reads u = 0 in the void
   above. The error does not decrease when the grid is refined (table above).
2. **Odd-even decoupling.** Stress and divergence both use differences over 2 Δx, so a force on one node only excites
   one node out of two in each direction. In SimuKirishima 2-D the amplitudes of FD3 were then 3 to 5 times those of
   OPT3; the source spread over several nodes in the benchmarks hides it.

That FD3 was therefore not a reference near a free surface, nor for a force on one node. Since then the notebooks with a
free surface (HomogeneousElastic2DBenchmark_FreeSurface, Elastic2DtopoBenchmark_sep2026, SimuKirishima 2-D, and through
its bundles KirishimaElastic2DBenchmark) compare OPT with **convFD3 and the same ghosts** instead, on the same grid. So
do `scripts/run_flat_free_surface_convergence.jl` and `scripts/plot_flat_free_surface_diagnostics.jl`; their older
products are ignored and must be computed again. The four benchmarks where the free surface is an option keep FD3 for
the full space and, since its correction, with a free surface.

Where the free surface of `src/elasticWave2D.jl` is still used (they now get the corrected scheme; their older FD3 results must be computed again):

* `dev/kirishima_oct2026` (step 3, flat surface), `dev/freeSurfacePlaneWave`, `dev/freeSurfacePointSource`
  (`runWithReferences*.jl`): as it is.
* `scripts/earth2D_StagYY_neutrino_seismo.jl`: own copy of the step, with one-sided strains next to the void. Not
  tested here.
* `application/`: only listed in the loader. `dev/new_Paul_models`: only in the `_patch/backup` folders.
* `helpers/cmame` (figures of the OPT paper): **not used**. Its FD3 curves are 1-D and 2-D strong-form recipes.

`src/elasticWave3D.jl` (another scheme, explicit, written as a stopgap) was removed on 1 Jan 2027 at N. Fuji's request: convFD3, the OPT recipe with a
delta as test function, replaces it in SimuKirishima and `volcano3D.jl`.
