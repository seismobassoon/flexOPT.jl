# dev/geodynamica_dec2026 — figure gallery of the Geodynamica flexOPT.jl paper

Software paper on flexOPT.jl for *Geodynamica* (Overleaf project opened 2026-12-17;
co-authors include Paul Tackley and Lina Yamaya). The paper is a **gallery of short demos**,
each with **one figure**, **one classic command line** (a `run.jl` subcommand or a notebook)
and **one example prompt** that one could give an AI coding agent to reproduce or adapt it.

Rules for this folder: coarse grids, every step in minutes on a laptop; items that need a
long run reuse the figure of the sub-project that made it (`gallery` step) and say so.
`src/` is touched only for the gallery equations in `src/motorsOPT/famousEquations.jl`
(asked by Nobuaki, 2026-12-17).

```sh
julia --project=. -t auto dev/geodynamica_dec2026/run.jl check      # the 5 new famousEquations
julia --project=. -t auto dev/geodynamica_dec2026/run.jl ert
julia --project=. -t auto dev/geodynamica_dec2026/run.jl radar
julia --project=. -t auto dev/geodynamica_dec2026/run.jl insar
julia --project=. -t auto dev/geodynamica_dec2026/run.jl insardem
julia --project=. -t auto dev/geodynamica_dec2026/run.jl gallery    # copy the figures of other sub-projects
julia --project=. -t auto dev/geodynamica_dec2026/run.jl all
```
REPL: `include("dev/geodynamica_dec2026/run.jl"); geodynamica("ert")`. Options as in
`dev/README.md` (`--redo=ert|radar|insar|all`). Figures: `outputs/<item>.{png,pdf}`;
caches: `data/dev/geodynamica_dec2026/`, recipes `data/semiSymbolic/geodynamica_*`.

## Status (2026-12-17)

| item | figure | status |
|---|---|---|
| new famousEquations | (log of `check`) | all five parse, build an OPT3 recipe and assemble; `2p5DresistivityERT` fixed (see below) |
| ERT 2.5-D | `outputs/ert_pseudosection` | done, validated (homogeneous ρa within 1.2 %) |
| ERT inversion | `outputs/ert_inversion` | done: adjoint exact (dot product 4e-15, Taylor slope 2.00), Gauss–Newton χ²/N 3750 → 0.53 in 3 iterations; 18 min |
| GPR radargram | `outputs/radar_radargram` | done; diffraction hyperbolas on the analytic curves; 281 × 201 nodes, 120 LUs, 19 min on a loaded machine (≈ 2 min alone) |
| GPR imaging (RTM + FWI) | `outputs/radar_imaging` | done: data on a 2× finer grid; dot product 2e-16, Taylor slope 2.00; RTM places pipe, void, layer; FWI recovers the void and the soil, layer only as an interface, pipe (σ not inverted) as artefacts; 47 min |
| InSAR Mogi | `outputs/insar_mogi` | fixed: explicit traction rows, Mogi within 4 % at 300 m (mirror closure: −66 %); fringes from OPT3; 9 min |
| InSAR on a DEM | `outputs/insar_dem_multilook` | done (analytic Mogi + troposphere + decorrelation, 246 × 196 px, 1/4/8 looks); 10 s |
| Anisotropic (21 c_IJ) | `outputs/aniso_olivine_snapshots` | done; new entry `3DsismoTimeAnisoHetero` in src; 3 min |
| GeoPoints media | `outputs/geopoints_media` | done (water and Mars fixed in src); 1 min |
| others | `outputs/gallery_*` | copied from their sub-projects (`gallery`) |

### src change of 18 Dec (approved by Nobu on a decision card, 00:32 UTC)
`src/motorsOPT/famousEquations.jl`: new entry `2DsismoFreqIsoHetero` (P-SV, frequency domain,
m u − ∇·(C:∇u) = F, m, λ, μ fields; 2-D twin of 3DsismoFreqIsoHetero). OPT3 recipe builds and
assembles (`stages/check2dfreq.jl`); homogeneous plane-wave residual |Au|/|Ku| at 4/8/16 points per
wavelength: P 8.3e-2 / 1.8e-2 / 4.2e-3, S 2.1e-1 / 6.3e-2 / 1.7e-2 (second order). Used by the flute.

## Decisions / findings

* **2p5DresistivityERT**: with a scalar `k` (or `k(x,z)`) the term `k²σφ` is a product of two
  materials and the recipe construction fails (`Num + AffineCoefficientRecipe`: coefficients
  must be affine in the material fields). The entry now uses one field `s = k²σ`
  (`vars = (σ, s)`), filled numerically per wavenumber.
* **Free surface for ERT: method of images, not vacuum.** A vacuum layer (σ = 0 in the air,
  air nodes pinned) leaks: the material is Taylor-expanded across the jump and the surface row
  still couples to the pinned air, so φ̃ came out 5–10× too small. Mirroring σ about z = 0 and
  doubling the source gives the exact Neumann condition for a flat ground: φ̃(k) matches
  (I/2)/(πσ) K₀(kr) to < 0.6 % (r = 2–16 m, k = 0.05, 0.3 m⁻¹).
* Static / frequency operators are linear in the materials, so (as in `asama_dec2026/freq.jl`)
  the radar assembles three real matrices once (M_ε, M_σ, K) and forms A(ω) = −ω²M_ε + iωM_σ + K.
* **Static elasticity, free surface (fixed 17 Dec with explicit traction rows, see item 11; text below = the diagnosis before the fix).** Full-space test (buried box, exact Dirichlet
  faces, Gaussian isotropic source) agrees with u = ΔV/(4π) r/r³ to 3.7 %. With a free surface,
  `apply_free_surface_3d` (:zero_traction_flux as Japan Trench, or :pinned_void) and a bare top
  edge of the grid all give a surface uplift ~2× smaller than Mindlin/Mogi (the free surface
  barely acts: the result is close to the full-space value). Same cause as for ERT (material
  Taylor-expanded across the air jump, coupling to pinned air) is likely. Until fixed, the InSAR
  maps use the analytic Mogi field. Point sources: a grid delta with centred differences is
  2.5× too strong two cells away; a Gaussian of width dx gives the right field.
* Outer faces of static problems: u = 0 on a box four source depths wide is far too stiff
  (−40 %); exact Dirichlet values (Mindlin & Cheng 1950, checked numerically) are used instead.
* Grid scaling: every recipe is built on Δ = 1; the physical equation is multiplied by dx²
  (and by μ0 for radar, by 1/μ for elasticity), so k̂ = k dx, m̂ = dx² m, F̂ = dx² F/μ.

## Gallery

Each item: what it shows, the command, the figure, an example AI-agent prompt.

### 1. Poisson 1-D: OPT vs conventional finite differences
Heterogeneous 1-D Poisson equation d/dx(κ dT/dx) = f with a manufactured exact solution;
error vs grid spacing for convFD3, convFD5 and OPT3 (OPT5 is not a scheme of this application yet). The smallest complete example of the
flexOPT pipeline (equation → recipe → operator → solve).
```sh
julia --project=. application/Poisson_1D/run.jl convergence schemes=convFD3,convFD5,OPT3
```
Figure: `outputs/gallery_poisson1D` (from `application/Poisson_1D/outputs/convergence/`).
> *Prompt:* "Using flexOPT.jl, solve the 1-D Poisson problem of application/Poisson_1D with κ(x) = x² + 1 and plot the error vs Δx for convFD3 and OPT3; report the observed orders."

### 2. Rays in Marmousi
Acoustic rays (Hamiltonian tracer, smoothed Marmousi vp) against an eikonal first-arrival solver.
```sh
julia --project=. dev/raytheory/run.jl s4           # cases s50 s100 s200 (smoothing length)
```
Figure: `outputs/gallery_marmousiRays` (from `dev/raytheory/outputs/s4/`). Needs
`notebooks/tmp/seismicModelMarmousi.jld2` (built once by the Marmousi notebook).
> *Prompt:* "With dev/raytheory, shoot a fan of rays from a source at x = 3 km, z = 0.5 km in Marmousi smoothed over 50 m, and overlay the eikonal travel-time contours."

### 3. Elastic waves with topography (Kirishima, 2-D) vs SPECFEM2D
OPT3/OPT5 time-domain P-SV with real topography and the NIED model, raw traces against SPECFEM2D.
```sh
julia --project=. -t auto application/Elastic_Cartesian2D_Time/run.jl step2 heter
```
Figure: `outputs/gallery_kirishimaTopo2D` — currently the CMAME figure `fig_topo2D`
(**must be redrawn differently for Geodynamica**, e.g. a snapshot + record section, to avoid
reusing a published figure).
> *Prompt:* "Run the Kirishima 2-D benchmark with OPT5 only and plot the vertical traces of stations 1–10 as wiggles against SPECFEM2D, raw amplitudes."

### 4. Cut cells: 3-D Gaussian hill
OPT3 cut-cell free surface on a 3-D hill, compared with SPECFEM3D and SeismicWavePC.
```sh
julia --project=. -t auto dev/cutCells/run3D.jl hill       # long: hours at 500 m
```
Figure: `outputs/gallery_hill3D` (CMAME `fig_hill3D`; same remark as item 3).
> *Prompt:* "In dev/cutCells, run the 3-D hill at 1 km spacing with OPT3 cut cells and plot three receivers on the hill flank as wiggles against the cached SPECFEM3D traces."

### 5. Finite-frequency kernels (PKP, S, ScS)
Born sensitivity kernels on PREM from receiver/source strain Green's tensors (1-D spherical DSM-like OPT).
```sh
julia --project=. -t auto dev/spherical1DelasticKernel/run.jl k5
```
Figure: `outputs/gallery_kernelPKP` (quick-look of the PKP kernel at 150°, T = 10 s).
> *Prompt:* "Using dev/spherical1DelasticKernel, compute the ScS travel-time kernel at 70° for a 500 km deep source, T = 15 s, and plot it on a great-circle section."

### 6. Paul Tackley's StagYY models: seismograms and neutrinos
Whole-Earth P-SV synthetics through PREM × (1 + δ) of the StagYY annulus snapshots; atmospheric
neutrino oscillations through the same snapshots.
```sh
julia --project=. -t auto dev/new_Paul_models/run.jl synthetics
julia --project=. -t auto dev/new_Paul_models/run.jl neutrinos
```
Figures: `outputs/gallery_paulSeismograms`, `outputs/gallery_paulNeutrinos`.
> *Prompt:* "Take snapshot 03240 of G1m20_sb21, compute the P-SV record section for a source at the north pole and overlay PREM traces as wiggles; then plot the νμ survival probability for paths crossing the large thermochemical pile."

### 7. Japan Trench
Present figure: OPT3 3-D time-domain plane wave (coarse 8 km), record section E–W.
Planned (dev/japanTrench_*): **frequency domain with the water layer** (u in the solid +
pressure in the water, so that the sea-surface reflection appears in the spectra) and the
bathymetry as **cut cells** with the fluid–solid boundary condition.
```sh
julia --project=. -t auto dev/japanTrench_nov2026/run.jl step3 coarse
julia --project=. -t auto dev/japanTrench_nov2026/run.jl f3 tiny      # frequency domain (not yet run here)
```
Figure: `outputs/gallery_japanTrench`.
> *Prompt:* "In dev/japanTrench_nov2026, run the frequency-domain case tiny with Q on and plot the spectra of the vertical component at three ocean-bottom stations; mark the water reverberation frequency c/(4h)."

### 8. Sonification
Any trace as a WAV file (here an illustrative Earth hum of six normal modes).
```sh
julia --project=. application/Sonification/run.jl
```
Figure: `outputs/gallery_sonification` (+ the WAV in `application/Sonification/outputs/`).
> *Prompt:* "Sonify the vertical trace of station N10 from the Paul-models synthetics, accelerated 200 times, and save the WAV with its waveform plot."

### 9. ERT: dipole–dipole pseudosection (new)
2.5-D DC resistivity, `famousEquation "2p5DresistivityERT"`: a 10 Ω m and a 1000 Ω m block in
100 Ω m ground, 25 electrodes every 4 m, dipole–dipole n = 1…6, 30 wavenumbers (trapezoid in
ln k). Apparent resistivities are normalised by the numerical homogeneous response (removes the
quadrature and far-boundary errors); panel (c) shows the raw homogeneous ρa (max error 1.2 %).
201 × 161 nodes, ~1.5 min.
```sh
julia --project=. -t auto dev/geodynamica_dec2026/run.jl ert
```
Figure: `outputs/ert_pseudosection`.
> *Prompt:* "Using flexOPT.jl, run the ERT demo of dev/geodynamica_dec2026 with a conductive dyke (5 Ω m, 2 m wide, dipping 60°) whose top is at 3 m depth, a Wenner array instead of dipole–dipole, and plot the pseudosection."

### 9b. ERT inversion: adjoint gradient and Gauss–Newton (new)
Same forward as item 9 (2.5-D, 201 × 161 nodes, 30 wavenumbers, 25 electrodes, 117 dipole–dipole
data); unknowns ln σ on the 16 281 ground nodes, data ln ΔV with 1 % Gaussian noise, smoothing
‖∇ ln σ‖² (β = 3), homogeneous 100 Ω m start. Data computed on the inversion grid (inverse crime).
* Adjoint without touching src/: the OPT3 operator is linear in (σ, s = k̂²σ), so it is rebuilt
  as A_k(σ) = Σ_c diag(σ at the colour-c owner)(P_c + k̂² Q_c) from 9 × 2 "probe" assemblies
  (lattice colouring, stencil reach 1 node); reconstruction vs flexOPT assembly 1.5e-16. The same
  identity gives ∂A/∂σ; adjoint = transposed solve with the forward LU.
* Checks: dot-product test ⟨Jδm, δd⟩ vs ⟨δm, Jᵀδd⟩ 4.1e-15; Taylor test slope 2.00 over 3.5
  decades; full Jacobian (117 × 16 281, by 25 adjoint solves per wavenumber) vs linearised forward
  2.8e-15.
* L-BFGS (memory 8): χ²/N 3750 → 110 in 10 iterations, then stalls (poor scaling between shallow
  and deep cells). Gauss–Newton (CG on JᵀJ + β∇ᵀ∇): χ²/N 3750 → 1113 → 24 → 0.53 in 3 iterations,
  14 forward runs, 15 min (Jacobian ~4 min each).
* Recovered: blocks at the right place and size, smoothed; median ρ inside the blocks 13 Ω m
  (true 10) and 510 Ω m (true 1000), extremes 6 and 1070 Ω m. Resolution decreases with depth as
  expected for n ≤ 6.
```sh
julia --project=. -t auto dev/geodynamica_dec2026/run.jl ertinv        # GEO_ERTINV_METHOD=lbfgs for L-BFGS
```
Figure: `outputs/ert_inversion` (true / recovered models, observed / predicted pseudosections,
misfit, gradient checks).
> *Prompt:* "Invert the ERT gallery pseudosection for ln σ with the adjoint of the OPT3 operator:
> check the gradient with a dot-product and a Taylor test first, then run Gauss–Newton with
> smoothing from a homogeneous start and show true / recovered models and the data fit."

### 10. Ground-penetrating radar: zero-offset radargram (new)
2-D TM mode, `famousEquation "2DradarTMFreq"`, 120 frequencies up to 1.2 GHz (Ricker 400 MHz),
one LU per frequency for all 86 antenna positions, sponge frame; soil εr = 6 over a wet layer,
a metal pipe and an air-filled void. Raw wiggles and mean-trace-removed wiggles with the
analytic diffraction hyperbolas. (`2DradarTMTime` builds its recipe too; time marching not used here.)
```sh
julia --project=. -t auto dev/geodynamica_dec2026/run.jl radar
```
Figure: `outputs/radar_radargram`.
> *Prompt:* "Using flexOPT.jl, rerun the GPR demo with two rebars 20 cm apart at 0.3 m depth and a 250 MHz antenna; show the radargram as wiggles and pick the hyperbola apex times."

### 10b. GPR imaging: reverse-time migration and FWI (new)
Multi-offset survey over the radar gallery model: 18 sources every 0.2 m, 96 receivers every
0.04 m, 4 cm above the ground; Gaussian source (3 cm) × Ricker 0.4 GHz.
* **No inverse crime:** observed data computed on a grid twice as fine (dx = 1 cm, 561 × 401
  nodes, 55 s for 25 frequencies) + 1 % complex noise per frequency; inversion grid dx = 2 cm
  (281 × 201 nodes), unknowns ln εr on the 201 × 101 ground nodes.
* Same probe-matrix adjoint as item 9b (Me(εr) = Σ_c diag(εr) P_c, 9 colours, vs assembly 1.2e-16);
  one LU per frequency for forward, adjoint and Gauss–Newton products. Dot-product test 2.0e-16;
  Taylor slopes 2.40 2.18 2.07 2.02 2.01 2.00.
* **RTM** (= −∇J at the layered background, 25 frequencies 0.1–0.7 GHz, 69 s): pipe, void top and
  layer at the right places; near-surface stripes from the residual direct wave (the two grids
  do not give the same direct wave).
* **FWI**: 4 groups (0.1–0.2, 0.25–0.35, 0.4–0.5, 0.55–0.7 GHz), 5 truncated Gauss–Newton
  iterations each (CG 15, smoothing β = 20), from a homogeneous εr = 6 ground; σ NOT inverted
  (fixed to the layered background, no pipe). final χ²/N of each group 10, 2.9, 1.7, 1.3 (1 = noise); over all 25 frequencies 401 → 98 (only 12 used). 43 min.
  Recovered: soil εr 6.2 (true 6); void at the right place and size, εr 2.7 (true 1); the εr = 15
  layer is NOT recovered (only its top, as a thin bright line; below it median 5.9) — reflection
  data with offsets ≤ 1.8 m and a start without the layer; the metal pipe, whose σ is not
  inverted, appears as a low-εr spot with a high-εr artefact below. Scattered wiggles (shot at
  1.9 m) match the observed ones closely.
```sh
julia --project=. -t auto dev/geodynamica_dec2026/run.jl radarimg
```
Figure: `outputs/radar_imaging`.
**Joint variant (`GEO_RIMG_VARIANT=joint`, run 17–18 Dec, done early instead of Thursday):** ln εr and
ln σ (σ from the layered background), cumulative overlapping groups [50–150], [100–300], [150–500],
[200–700] MHz, 4 frequencies each, βσ = 20; same survey (wider offsets NOT done: the domain is
fixed at 4 m). Gradient exact (dot test 6.1e-15, Taylor slopes → 2.00). Each group is fitted
(χ²/N 296 → 23, 509 → 14, 334 → 8.1, 99 → 4.5) but the 13 frequencies not used are not
(χ²/N over all 27: 405 → 224, worse than the εr-only run's 98); σ hardly moves (the pipe is not
recovered in σ; probably because a 100 S/m pipe is a near-perfect reflector whose data barely depend on σ — not checked),
εr is noisier, with artefacts below the pipe; the layer is still not recovered. **Not better than
v1: the paper keeps v1** (one sentence on the joint run). 4 h 16 on a saturated machine
(load ~200). Figure: `outputs/radar_imaging_joint`. Next: σ bounded / pipe as a known PEC
mask, layer-aware start or longer offsets (wider box).
> *Prompt:* "Image the radar gallery model: compute multi-offset data on a grid twice as fine,
> migrate them with the adjoint of the OPT3 operator, then run a multiscale frequency-domain
> FWI of εr; check the gradient first, and say which features are and are not recovered."

### 11. InSAR: Mogi source (new; free surface fixed 17 Dec)
3-D static elasticity, `famousEquation "3DelastostaticIsoHetero"`, isotropic source (Gaussian
moment density) 3 km deep, ΔV = 4×10⁶ m³, **300 m grid** (41 × 41 × 21), box ±6 km, exact
Dirichlet faces. (a) wrapped ascending LOS phase **from the OPT3 half space**; (b) analytic Mogi;
(c) OPT3 full space vs exact (0.3 %); (d) half space: traction rows (4.0 %; 11.7 % at 600 m)
and the mirror closure (66 % too small) vs Mindlin/Mogi. LOS map within 4.2 % of the peak. 9 min.
**Diagnosis / fix (no src change):** `apply_free_surface_3d` (helpers/greenlandIceWater.jl,
:zero_traction_flux) mirrors u across the surface (normal even, tangential odd) and pins the air;
this is not σ·n = 0 (no displacement mirror is: the traction-free condition couples ∂z u to the
horizontal derivatives). New `tractionTopRows` (stages/insar.jl): grid stops at z = 0, material
homogeneous up to the surface (no material jump Taylor-expanded), the 3 rows of each surface node
replaced by σxz = σyz = σzz = 0 with one-sided 2nd-order ∂z, centred ∂x, ∂y. Converges
(11.7 % → 4.0 % when dx halves). Limits: flat surface only; the Japan Trench time/frequency runs
use the mirror closure on the rock top, to be re-checked; cut-cell version = next.
```sh
julia --project=. -t auto dev/geodynamica_dec2026/run.jl insar                  # dx = 300 m (9 min)
GEO_INSAR_DX=600 julia --project=. -t auto dev/geodynamica_dec2026/run.jl insar   # 1 min
```
Figure: `outputs/insar_mogi`.
> *Prompt:* "Using flexOPT.jl, replace the Mogi source of the InSAR demo by a 1 m opening dyke (Okada-like, 4 km long) and compare ascending and descending LOS maps."

### 12. InSAR on a real DEM: multilooking and coherence (new)
The (analytic, for now) Mogi LOS under Asama (GMT earth_relief 3″, 75 m pixels, 246 × 196), plus a stratified troposphere (10 mm/km),
4 mm turbulence and decorrelation from two simulated SLCs with a slope-dependent coherence;
wrapped phase after 1×1, 4×4 and 8×8 complex looks and the estimated coherence.
```sh
julia --project=. -t auto dev/geodynamica_dec2026/run.jl insardem
```
Figure: `outputs/insar_dem_multilook`.
> *Prompt:* "Using the InSAR DEM demo, move the source to Kirishima (Shinmoedake), double the tropospheric gradient and show how many looks are needed to unwrap the fringes."

### 13. Anisotropic waves with 21 elastic constants: one new entry (new)
`famousEquation "3DsismoTimeAnisoHetero"` (src/motorsOPT/famousEquations.jl, ~20 lines: 21 Voigt
fields c11…c66 → C_ijkl, ρ ∂t²u − ∇·(C:∇u) = F) is all that was written; the OPT3 recipe is built
by flexOPT (188 s once). Medium: single-crystal olivine (Abramson et al. 1997) rotated by the
Euler angles (30°, 45°, 60°): all 21 c_IJ ≠ 0 (smallest 0.56 GPa, printed by the run).
36³ grid (Δx = 400 m) + 6-node sponge, Ricker force 2 Hz along (1,1,1), predictor–corrector.
Snapshots of |u| on the three central planes at t − t₀ = 0.35 and 0.60 s, with the qP, qS1, qS2
group-velocity fronts of the Christoffel equation. Run: 3 min (operator 36 s, 252 steps 53 s).
```sh
julia --project=. -t auto dev/geodynamica_dec2026/run.jl aniso
```
Figure: `outputs/aniso_olivine_snapshots`.
AI prompt: *"Add a famousEquations entry for general anisotropic elasticity with the 21 Voigt
constants as fields, rotate olivine by Euler angles so that all 21 are non-zero, and show
OPT3 snapshots on the central planes with the Christoffel group-velocity fronts as a check."*
Note: qS energy sits on the qS1/qS2 fronts and the qP front has the predicted shape (elongated
in yz); the qP maximum lies slightly inside the predicted front (coarse grid, broad 2 Hz pulse) —
a trace-based travel-time check is still to do.

### 14. From data to numerical media: GeoPoints (new)
One figure, six panels, everything read by src/: (a) `constructLocalBox` section across the Japan
Trench (38.3°N, 144.3°E → 140.6°E; 162 × 86 nodes, 2 km × 1 km) and a 3-D box around Asama on
the WGS84 ellipsoid; (b) the section filled by `getParamsAndTopo` from PREM + GMT earth_relief
(dashed: WGS84 sea level in the box frame, 2 km below the top at the ends); (c) the same with
`velocity_model = :NIED`; (d) planet1D radial models (PREM, ak135, iasp91, Moon VPREMOON);
(e) StagYY snapshot of Paul (panel copied from dev/new_Paul_models); (f) `read2DimageModel` on the
Marmousi picture. Box 0.3 s, each fill 5 s, whole step ~1 min.
**Fixed in src on 2026-12-17 (Nobu's OK):** `getParamsAndTopo` filled the sea with air (air test
before water test, src/GeoPoints/getSeismicParamTopo.jl); `read1DModel` split numbers with an
exponent (2.40683E+02 -> 2.40683, +02), so E-format files (most Mars models) were rejected
(src/planet1D/inputModels.jl). New regex checked on every file of dataInput/model: all files read
before give identical numbers; 17 Mars files now read. Still not a known layout:
earth/iasp91NoAttenuation, mars/EH45TcoldCrust1rq. dev/japanTrench_nov2026 step1 turns the new
water cells back into air (ocean as a burden), so its model is unchanged.
```sh
julia --project=. -t auto dev/geodynamica_dec2026/run.jl geopoints
```
Figure: `outputs/geopoints_media`.
> *Prompt:* "With GeoPoints, build a 3-D box of 60 × 60 × 40 km centred on Mt Fuji with its x axis
> pointing north-east, fill it with iasp91 + GMT topography + NIED, and plot an E–W and a N–S
> section of Vs with the sea level in the box frame."

## Next (planned with Nobu for Wednesday 2026-12-23)
* InSAR Mogi free surface (Nobu, 17 Dec: "il y a un pb de la surface libre qu'on doit régler",
  for Wednesday): the half space with the 3-D free-surface closure is ~2× too small (item 11),
  full space within 3.7 %. Probably the same issue as the ERT air layer (material Taylor-expanded
  across the jump); to compare with images / explicit traction condition.
* Japan Trench: water + bathymetry cut cells (dev/japanTrench_nov2026), frequency-domain case
  never run so far.
* GPR: RTM and εr FWI done on 17 Dec (item 10b). Joint εr + σ with cumulative groups done 18 Dec (item 10b,
  not better); still open: wider offsets (bigger box), layer-aware start, pipe as a PEC mask. ERT inversion done (item 9b). Later: ERT without inverse
  crime (finer data grid), and an ERT field case.
* Flute (18 Dec, stages/flute.jl; v1–v4 failed, v6 u + P works and is in the paper, see below): parametric Boehm-like flute (bore 19 mm, silver
  wall 0.4 mm, 0.62 m, embouchure 11 mm at 17 mm from the cork; numbers from Fletcher & Rossing 1998
  ch. 16 and the UNSW flute pages, approximate), half section with the new src entry
  `2DsismoFreqIsoHetero` (dx 0.2 mm, 316 302 unknowns), explicit air–silver rows, outer free face
  with the hoop spring E h / a² (else plane-strain plates give spurious flexural peaks, seen at
  1.5 kHz), rigid vs coupled, 150 frequencies 8–1200 Hz, inverse FFT + .wav via src/sonification.jl.
  **Result not usable:** v3 (source and microphone under the open embouchure) flat to 0.1 %; v4
  (at the cork) shows peaks every ~30 Hz instead of the ~275 Hz harmonic series, in the RIGID case
  too. Diagnosis: air in the displacement formulation (μ = 0) has spurious slow modes in 2-D. Check:
  a 10 cm closed channel with rigid walls resonates at 1700 Hz (expected 1715) when uz is pinned
  (1-D), but shows a dozen spurious peaks from 400 Hz up when uz is free. (The ocean column was not
  affected: a Bloch column of 4 nodes with a fixed horizontal slowness leaves no room for them.)
  **Next:** pressure in the air (scalar Helmholtz, e.g. the existing scalar 2-D recipe) and u in the
  metal, coupled by interface rows (σ·n = −p n, ∂p/∂n = ρ ω² u·n) — the "u + P" design proposed in
  dev/japanTrench_dec2026/README.md. Figure and .wav of v4 moved to the session scratchpad
  (flute_v4_spurious), not kept as outputs. dx/2 and real recordings later.
  **v5/v6 (18 Dec, u + P, now src/fluidSolid/fluidSolidUP.jl — v7 identical): validated.** Pressure in the air, u in the
  silver, explicit interface rows; mic in the bore at 0.45 m (v5 had it on the source: the 2-D near
  field hid the resonances, 1 % ripples). Harmonic series 284.5 / 569.1 / 852.8 / 1140.7 Hz, no
  spurious mode; silver wall: peak shifts 0.02–0.05 Hz, |coupled|/|rigid| − 1 ≤ 4.8e-3 (nearly rigid,
  as expected for a metal flute). 300 frequencies 4–1200 Hz: rigid 3 min, coupled 5 min with METIS
  ordering (COLAMD: 60 s/frequency and a malloc crash). Outputs: outputs/flute_air_metal.{png,pdf},
  outputs/sounds/flute_{rigid,coupled,rigid_then_coupled}.wav. Paper: "A first result" paragraph +
  fig:flute in "From the Earth to a musical instrument" (drafttodo kept). Open: fundamental above C4
  (no tone holes, no head taper, no radiation at the embouchure); compare with measured input
  impedances or recordings; dx/2 convergence.
* Flute notes (18 Dec, stages/flute_notes.jl, step `flutenotes`): tone holes from Boehm's schema
  (Boehm 1871 transl. Miller 1922, via mcgee-flutes.com "Boehm's Schema": x_n = 670 mm · 2^(−n/12) − 51.5 mm
  from the cork at A435, holes 13.2 mm), as 2-D slots of the same open-area ratio (w = d²/4a = 4.6 mm);
  open-standing fingering (all holes below the sounding one open); rigid wall, pressure only; first three
  resonances (frequency + Q from the log-curvature of the peak) for C4 D4 E4 F4 G4 A4 B4 C5.
  - no chimney (H = 0): C4 284.5 Hz; intervals too wide, +17 … +192 cents at C5 (octave 2.24:1);
  - equivalent chimney H = 9.9 mm on every opening (same shunt inertance as a 3-D hole, t_e = t + 1.5r;
    2-D end corrections neglected): C4 280.0 Hz, D4 −31, E4 −15, F4 −5, G4 +17, A4 +41, B4 +69, C5 +83 cents.
  The tuning trend is a 2-D limitation (a slot is not a round hole; closed-key cavities, chimneys, keys
  and the player's lip at the embouchure are absent); a 3-D run is the real test. Absolute pitch is
  137 cents above Boehm's C4 at A435 (embouchure end correction ~50 mm in real flutes, not modelled).
* Played flute (stages/flute_time.jl, step `flutetime`): time-domain jet-drive model (Verge et al. 1997;
  Auvray, Fabre & Lagrée 2012) on the OPT resonator (3 modes per fingering, frequencies and Q from
  `flutenotes`). Sign/delay from a scan on C4: fundamental for f1τ ≈ 0.65–0.78, octave 0.3–0.45, twelfth
  0.18–0.28 (the register order of flue instruments); ftau 0.72. Every note sounds within 1–1.6 Hz of its
  resonance; C4 blown harder (P_m 29 → 106 Pa) jumps to the octave. Sounds: outputs/sounds/flute_note_*.wav,
  flute_scale_C4_C5.wav, flute_C4_then_overblown.wav; figure outputs/flute_notes.{png,pdf}.
  Bugs met: `2f1` is the Float32 literal 20.0 in Julia (L_eff = 17 m, nothing oscillated); the source term
  needs d/dt tanh before the resonator's own d/dt. A full space–time OPT run (2DacousticTime exists) is
  ~3e6 steps per second of sound at dx = 0.2 mm: not done.
* Flute tuning (19 Dec, stages/flute_tune.jl, step `flutetune`; Nobu: "C sounds like C#"). Measured f0 of the
  v2 .wav: C4 281.7 Hz (+128 c at A440) … C5 590.3 Hz (+209 c). Fix as a flute maker would, bore, hole
  diameter and 9.9 mm hole chimneys kept: (1) embouchure gets a narrow chimney above the wall (2.2 mm wide;
  a full-width one needed 54.9 mm and a 6× taller grid) of height H_e calibrated so that all-closed = C4;
  (2) hole positions moved one by one from the foot (secant on x, 1–2 resonance runs per hole) to the next ET
  semitone. Tuning the hole CHIMNEYS instead failed: the low holes need H < 0. Pass 2 places the resonances
  at ET − (jet offset, +5.9 … +6.7 c measured in pass 1). Result: H_e = 9.21 mm; holes 6–15 mm higher than
  Boehm (x = 568→… C5 276.0 mm vs 283.5); resonances −6 … −8 c; played (zero crossings) 261.60, 293.48,
  329.46, 348.90, 391.67, 439.48, 493.60, 523.01 Hz (within ±2 c; DFT pitch of the .wav −2 … +4 c);
  f2/f1 = 2.00, f3/f1 = 2.98–3.00, Q 32. flute_time v3 plays the tuned resonator by default
  (GEO_FLUTE_TUNED=0: v2); untuned .wav kept in outputs/sounds/untuned_v2/, and in Dropbox audio/old/.
  Bug met again: `0.90f1guess` parses as the Float32 literal 0.90f1 (= 9.0) times `guess`.

## Open questions
* Figures 3 and 4 are CMAME figures: redraw for Geodynamica.
* Free surface for the static (and ERT) weak-form operators: see Decisions; needed for item 11/12.
* Japan Trench frequency domain with water (u + pressure) and cut-cell bathymetry: new
  sub-project `dev/japanTrench_*` (Nobuaki: "on travaillera dans dev/japantrench…").
* Neutrino item: one clean figure combining Paul's model, a seismic section and νμ survival.

## 20 Dec 2026 — ménage of src/motorsOPT/famousEquations.jl (Nobu: "Oui ménage", Greek names)
* Entry NAMES unchanged (no alias needed). Material fields renamed (matched by position, so recipes are identical):
  acoustic v → Vp; 2DacousticVarDensityTime a, b → κ⁻¹, ρ⁻¹; 2DacousticFreq m, b, s → ω²κ⁻¹, ρ⁻¹, f;
  2D/3DsismoFreqIsoHetero and 2DsismoFreqSelfGravity m → ρω²; 2DradarTMFreq m → εω²; 2p5DresistivityERT s → k²σ;
  2DpoissonHomo source → f. A "# PDE:" line per entry, entries ordered by physics under section banners, dead
  commented code removed. Backup /tmp/famousEquations.jl.bak_20261220_menage.
* Check (scratchpad menage/snap.jl, cmp.jl): the 69 entries (src + the 2.5-D dev entries) load; PDEs identical after
  positional renaming (2DacousticHomoTime only prints its terms in another order); OPT3 recipes 2DsismoFreqIsoHetero and
  2p5DsphericalElasticFreqSingleForce_m1: 28/28 arrays, max |Δ| = 0.
* Paper Appendix A listings updated to the new names (backup /tmp/geodynamica-sub-tem.tex.bak_20261220_menage).
* Not done yet: the 2.5-D spherical/Cartesian entries into src (waiting for Nobu's own written OK).
