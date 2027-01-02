# dev/cmbSGT/inv — scattering strength of the lowermost mantle from PKP precursors (Claude, 31 Dec 2026, asked by N. Fuji)

First map from the 2010 data. `src/` is not touched.

* **Unknown**: strength of small-scale δlnVp per cell (3° x 3 layers: 0–200, 200–600, 600–1000 km above the CMB), positive. Not Vp, Vs, Qp, Qs of
  smooth blocks: at 0.5–1 Hz the P wavelength is 14 km and the waveform partials of a smooth 3° block nearly cancel; precursor power says how
  strong the structure of that size is, not its sign, and does not separate Vp from Qp.
* **Kernel**: δu_Z = -∫ 2(λ+2μ) tr ε^R tr ε^S δlnVp dV with both fields from the 1 Hz basis; powers of the sub-points add up (white structure at the
  scattering wavenumbers; the angular dependence of a real correlation function is neglected). `validateBorn.jl`: volume integral against the
  difference of two 1-D models, 0.006–0.02 Hz, within 0.6 %.
* **Data**: `prepareData.py`, power before PKIKP over the PKIKP energy, 0.5–1 Hz, station boxes of 1°, M < 7. The source pulse of each event is the
  median PKIKP power pulse. Synthetic PKIKP: adjoint run `ref` (low l only, so without PKPbc/ab).
* **Inversion**: `invert.py`, H and g trace by trace, noise level of each trace eliminated, prior with 6° correlation, damping from 20 % of the traces
  kept aside, bounds m ≥ 0, cells with resolution < 0.3 masked. `fakeKernels.py` tests it without SGTs.
* **Known limits**: source side and receiver side give alike precursors, only crossing paths separate them; PREM's Q in the inner core sets the PKIKP
  amplitude, hence the absolute strength; conversion to rms δVp/Vp is an order of magnitude (exponential medium, 8 km, 40°).

Run on stella: `bash dev/cmbSGT/inv/chain2010.sh BASIS_JOBS REF_JOBS`; results in `/gpfs/scratch/nobuaki/cmb_inv/2010pkp/` (`SUMMARY.txt`, `figures/`, `model.npz`).

## Waveform gradient (method of N. Fuji, 31 Dec 2026: this is the main route; the power map above is a side product)

* The 1-D synthetic has no precursor, so δd = the observed precursor (20 to 3.5 s before the PKIKP peak). For the phases themselves δd = observed - synthetic.
* `figures.jl` + `plotGradient.py OUT howto`: snapshots of J(x, t), correlation to gradient, precursor and PKIKP residual side by side, storage of H.
* `gradient.jl` + `plotGradient.py OUT map`: g = Σ w ∫ (J * f) δd dt on a 0.1° (6 km) grid at 12, 40, 90, 160 km above the CMB, f = wavelet from the PKIKP of
  the same trace; agreement between traces measured by g² over Σ (contribution of each trace)², 1 on average without agreement (an earlier control with
  exchanged precursors was wrong: a noisy trace took the weight of a quiet station); diag(H) on 1°. Left out: beyond 139°, and boxes near a node of the PKIKP radiation (`checkWeights.py`). `inject=17`: test with the precursor of one point scatterer.
* J changes sign every few km: coarse blocks would cancel. Full H is affordable for a patch (5° x 5° at 6 km) or 3° blocks, not for the global 6 km grid.
* Run on stella: `bash dev/cmbSGT/inv/chainWaveform.sh BASIS_JOBS REF_JOBS DATA_JOB`; figures in `figures_waveform/`, `SUMMARY_waveform.txt`.
* Open: the PKIKP residual uses a mean wavelet of 25 similar stations; the inversion of the phase residuals (PKIKP, PcP, ScS, SKS) is not written yet.

### First result, 31 Dec 2026 (19 earthquakes of 2010, 40 km above the CMB)

* `gradient.jl noise=16.5` is the control: same calculation, δd = the waveform 36.5 to 20 s before PKIKP. `plotControl.py OUT` compares both (`SUMMARY_control.txt`).
  |g / incoherent size| > 3: 3.25 % of the points with the precursors, 0.35 % with the noise (0.27 % expected). 7.6 % of the 1° cells are above the 99 % level of the control.
* The agreement is in two patches, Australia and off Peru-Chile, and comes mostly from three Andean earthquakes (4 March 22:39, 23 May, 12 July). Western Siberia is
  high in the control too: not to be trusted.
* `arrayStack.py`: Warramunga stacks of 4 March and 12 July (same focus, 115 km deep): amplitude 1.0–1.5 % of PKIKP 15 to 7 s before it, about 7 times the noise; correlation of the
  two precursors 0.77 between 16 and 7 s before PKIKP, against at most 0.68 for precursor against noise (sd 0.31; 0.84 when the leaked part up to -5 s is included).
* Not located: between earthquakes of different focus the stack is what no agreement gives (ratio 1.0–1.1), and the source side and the station side are equally good. The correlation of the two
  gradient maps (0.55) is weak evidence alone: the noise maps give -0.38 and -0.20.
* Next: more earthquakes at different foci recorded by the same dense arrays (crossing paths), then the damped step on 5° patches with the full H.

### More years, and the residual of the phases themselves (31 Dec 2026)

* `chainYear.sh OUT [OTHER_OUT ...]`: a year from the reference to the maps with the noise control, unattended; the maps of all years together go to `OUT_all`. OUT needs
  `moment_tensors.csv` (USGS service, Harvard tensors for 2000) and `data/` (`prepareData.py`). 2000: 1303 traces of 28 earthquakes deeper than 100 km pass the criteria.
* **PKIKP** (`gradient.jl phase=PKIKP`, `chainPhase.sh`): δd = observed - synthetic, -3 to +8 s; the synthetic is the 1-D response with the mean wavelet of up to 25 similar stations
  of the same earthquake, so δd is relative to the neighbours. Stations without 5 similar neighbours (correlation > 0.7) or more than 0.5 s off are left out. Control: residuals
  exchanged between stations with their weight. Tests on 24 May 2010: one point scatterer g / diag H = 1.000 and found at its place; precursor mode unchanged (difference 0).
* Limit: the residual is large (median 0.84 of the signal for 24 May), as expected from delays (0.15 s is 40° of phase at 0.75 Hz). These delays also come from the crust, the upper mantle and the
  inner core, which the kernels put at the CMB; the exchange control does not see that, since such delays are common to neighbours. To do before any interpretation: a delay per
  station (from other phases or several earthquakes) taken out, or the shape alone after alignment.
* **PcP** (`preparePhase.py`): same P-wave fields, but only 4 traces of 2000 pass (SNR 4, deep earthquakes, 5-30 deg): wait for the dense arrays of the recent years. Also needs a
  `ref` with higher l (slowness up to about 200 s/rad).
* **ScS, SKS, SKKS** (Vs, 0.05-1 Hz): not started. They need the full strain on (r, θ) from the basis (the tables here hold the dilatation only, which is blind to Vs), horizontal
  components for the receiver, and the band 0.05-0.3 Hz for ScS. The basis has what is needed.

### 2000 and 2010 together (31 Dec 2026): 46 earthquakes, 36 foci

* 40 km: |g / incoherent size| > 3 for 2.64 % of the points (noise 0.25 %); 8.1 % of the cells above the 99 % level of the noise. 2000 alone: 0.26 % against 0.06 %, 6.0 % of the cells:
  weaker, with fewer traces per earthquake. New patches off western Mexico and in western Canada, from 2000.
* `betweenEvents.py OUT`: where at least 2 foci count, the ratio of the stack over foci to no agreement is 0.99, the same as with the noise; 0.6 % of the cells above its 99 % level.
  **No structure is located by crossing paths.** The coherent precursors are inside single earthquakes. A likely reason, not tested: the sign of g changes every few km (P wavelength 14 km), so
  a time error of a few tenths of a second between two paths is enough to lose the agreement.
* To try: combine the foci by the energy of g over a few wavelengths (no sign), a lower band (0.2-0.5 Hz, basis available), a travel-time correction per station and per earthquake.
* Idea of N. Fuji (31 Dec 2026): clean the noise by coherence, `gradient.jl coh=1`, always with the same weighting on the noise control (`gradient_coherence_clean`, `gradient_noise_clean`).

### Leak of the zero-phase filter (31 Dec 2026, 12:40): the maps above are to be redone

* `make_envelopes.py` filters with zero phase. `filterLeak.py` (simple pulses): PKIKP before its peak is 1-5 % between -7 and -3.5 s, up to 0.24 % at -9..-7 s, up to 0.03 % at -16..-12 s. The
  precursors are 1-1.5 %. The window of the gradient ended at -3.5 s, and the noise control does not contain the leak: the agreement in the two sections above may be too strong.
* New default `wb=-7` (outputs `g_w7`, `n_w7`; with coherence weighting `g_w7_clean`, `n_w7_clean`). The peak is not the onset: for a long source PKIKP itself starts seconds before it, to be checked per earthquake.
* Foci combined by the energy of g without its sign (`energyFoci.py`, old window): correlation between pairs of foci 0.02, noise 0.03: no common places. To be redone with the new window.
* 0.2-0.5 Hz: the stored waveforms are already filtered above 0.5 Hz, so the raw data must be processed again, with a causal filter (zero phase leaks 1-2 % from -12 to -5 s there). The kernels
  need no separate filter: the wavelet f comes from the PKIKP of the same filtered trace, so J * f has the filter of the data; its window must then hold the whole causal tail.

### Final maps of 31 Dec 2026, window -20 to -7 s (46 earthquakes, 36 foci, 40 km)

* |g / incoherent size| > 3: 2.03 % of the points, noise 0.24 %; 6.3 % of the 1° cells above the 99 % level of the noise. Patches: off Peru-Chile, Australia, off western Mexico, small ones in
  Siberia (high in the noise too). The patch of western Canada is gone: it came from the leak. 4 March, 23 May and 12 July 2010 still carry most of it (9.7, 16.2 and 5.8 %).
* Different foci: ratio 1.00 (noise 0.99), 1.2 % of the cells above the 99 % level of the noise. By energy without the sign: correlation between foci 0.025, noise 0.025. **Nothing is located.**
* Lead, not a result: off northern Chile (26 S, 83 W) 5 of 6 foci have more energy than their own average; the noise does not.

### Cleaning by coherence with the clean window (31 Dec 2026)

* `coh=1`, 2000 + 2010, 40 km: share above 3 is 1.61 % (2.03 % before), noise 0.15 % (0.24 %); cells above the 99 % level of the noise 5.3 % (6.3 %). Both go down, the noise more in the share of
  points; the patches off Peru-Chile, Australia and western Mexico stay. Different foci: 1.0 % of the cells above the 99 % level (1 % expected): still nothing located. Kept as an option, not the default.

### Point fixed in advance: 26 S, 83 W, 40 km (written on 31 Dec 2026, before any 2025 data were used)

* Found after looking at 2000 + 2010 (5 of 6 foci with L > 0), so those years cannot test it. Test: `testPoint.py`, on foci without any earthquake of 2000 or 2010 that light the cell of the point.
* U = share of the cells lit by the focus with a lower L than this cell (window -20 to -7 s, 1.5° circles, no coherence weighting, earthquakes deeper than 100 km, M < 6.95, the same settings as
  before). U is uniform without structure; L > 0 alone would not do, its distribution is skewed. Fisher combination, one-sided.
* Decision once, with the first 8 new foci: p < 0.05 for the precursors and not for the noise = supported; otherwise the hint is dropped. Fewer than 8 foci: no conclusion.
* July-December 2025 has only 5 earthquakes deeper than 100 km (3 downloaded on 31 Dec), so this needs several more half-years. `momentTensors.py` gets the tensors.

### PKIKP residual, 2000 + 2010 (31 Dec 2026): 38 earthquakes, 32 foci, 40 km

* Share above 3: 3.73 %, residuals exchanged between stations 0.58 %; 9.0 % of the cells above the 99 % level of the control. Mostly 23 May 2010 (22.8 %), then 12 July (6.7 %) and 4 March (3.9 %);
  the control of the last two is high too (1.4 and 1.6 %). 8 earthquakes of 2000 have no usable residual (fewer than 5 similar neighbours).
* Different foci: ratio 1.00, 0.9 % of the cells above the 99 % level (1 % expected): nothing located. The residual is 0.3-1.5 times the signal (median delay 0.1-0.3 s): crust, upper mantle and inner core
  are in it. Next: take out one delay per station and per earthquake before the gradient.

### More years (31 Dec 2026, afternoon)

* `2025pkp`: 3 earthquakes deeper than 100 km among the 38 of July-August 2025 already downloaded. `PART=ncpum bash chainYear.sh .../2025pkp .../2000pkp .../2010pkp`; all years in `2025pkp_all`. For a new
  half-year: list of ids, `momentTensors.py`, `events.csv`, links to the raw waveforms, `make_envelopes.py`, `prepareData.py`, `chainYear.sh`.
* On stella the partition `ncpum` (512 GB per node, open to all) can be free when `ncpu` is full: set `PART=ncpum`.

### Variant with earthquakes 40-100 km deep (written on 31 Dec 2026, before its first result)

* Asked: 30 km or deeper. No phase of PREM (TauP, 31 phases, 118-143 deg, sources 30-100 km) falls between -38 and -6.5 s before PKIKP, so neither window is touched. But pPKIKP comes 9.3 s after PKIKP
  at 30 km (14 s at 50 km), at the end of the wavelet window (+8 s), and 46 of the 66 earthquakes of 2000 between 30 and 100 km are at 33 km, the default when the depth is not known.
  **Limit taken: 40 km.** `mid40`: 16 earthquakes of 2000 and 3 of 2025 (2010 was downloaded for depths above 100 km only). Everything else is unchanged.
* The point 26 S, 83 W: the test above stays as written (deeper than 100 km, `2025pkp_all`). With the 40-100 km earthquakes of the new years (`mid40_all`) it is a second test, reported apart, at p < 0.025.

### Outer and inner core: do the precursors need their kernels? (question of N. Fuji, 31 Dec 2026)

* `scattererTiming.py` (PREM, rays, single P scattering, 125-143 deg): a scatterer in the **inner core or on its boundary never arrives before PKIKP**. In the window -20 to -7 s the mantle can only
  contribute from its lowest ~600 km; crust and upper mantle near the source or the station cannot. So no inner core kernel is needed for the precursors.
* The **outer core can** by timing (all radii above ~1400 km). Only physics excludes it: a well mixed liquid should have far too small variations. Say so in the paper, with a reference; kernels cannot decide
  it, since the timing alone does not separate the top of the core from the base of the mantle.
* The **PKIKP residual** is different: PKIKP crosses the inner core, its structure and attenuation go straight into the residual. Kernels there, or a correction, are needed. The basis is stored at
  3480-4480 km only; the liquid and the inner core need another run. Not started, waiting for his decision.

### Ellipticity (asked by N. Fuji, 31 Dec 2026)

* Each trace is aligned on its own PKIKP peak, so the ellipticity of PKIKP itself (-1.6 to +1.3 s for our traces) was already absorbed, in the windows and in δd. Not absorbed: leg from the source to the
  scatterer + leg to the station - PKIKP, up to ±0.28 s (90 % between -0.18 and +0.10 s), i.e. up to about 80° of phase at 0.75 Hz.
* `ellipticity.jl`: first order along the ray of the sphere, hydrostatic ε(r) from Clairaut's equation and the density of PREM (1/390.6 at the CMB, 1/411 at the ICB). `gradient.jl ell=1` delays the kernel at
  every point by this difference. `ellipticityTest.jl`: sizes and reciprocity.
* `make_envelopes.py` is not changed: its windows are recentred on the peak later (±6 s search).
* CMB topography is left to a final 2.5-D test (N. Fuji).

### How to present the maps (N. Fuji, 31 Dec 2026)

* The gradient is a **migration image**: it shows interfaces and edges (borders of LLVPs and ULVZs), not smooth bodies. Seeing interfaces is already the aim. Captions and text of the paper should say so.

### Buffer of coarse voxels above D'' (question of 31 Dec 2026)

* For the precursors a whole-mantle buffer is not needed: with single scattering, rays and the window -20 to -7 s, the mantle more than about 600 km above the CMB cannot contribute (`scattererTiming.py`).
  The stored basis reaches 1000 km above the CMB, so the buffer can be made with what exists.
* Coarse voxels everywhere, as a buffer for the main phases (idea of N. Fuji, 31 Dec 2026; estimates, not tested): 5° and about 60 layers are 1e5 unknowns (< 1 MB; full H 40 GB; ray paths of 1e6 traces about
  1 GB). Full wave kernels there would need the fields of the whole mantle at 1 Hz (0.5-1 TB) and a fine integration inside every coarse voxel. Proposed: ray theory delays of PKIKP, PcP, ScS... in the
  coarse voxels (core and inner core included), full kernels near the CMB only. Voxels without rays stay at zero and are shown in grey.
* Test of `ell=1` (point scatterer in the data of 24 May 2010): with the real delay (-0.05 s) g / diag H is 0.92 without the correction, 1.01 with it. With the delay made 6 times larger (-0.24 s):
  0.08 and 1.5° away without, 1.04 and 0.1° away with it. With `ell=0` the new code gives the old gradient bit for bit. Runs: `g_ell`, `n_ell` (2000 + 2010).

### PREM or ak135 (question of N. Fuji, 31 Dec 2026; not decided)

* `modelTest.jl`: PKIKP is 2.6 to 2.8 s later in ak135 (absorbed by the alignment). Scattered path minus PKIKP: ak135 is 0 to 0.53 s earlier than PREM, depending on the place, up to 140° of phase at 0.75 Hz:
  as important as the ellipticity.
* No new basis for a first comparison: `gradient.jl ell=1 vmod=ak135` delays the PREM kernels by the difference of ray times (amplitudes and pulse shapes stay those of PREM). A basis in ak135 limited to
  0.5-1 Hz and every 2nd frequency would cost about 90 core-hours and 250 GB (PREM, complete: 205 core-hours, 678 GB). Not launched, needs his OK.
* To choose: the model in which different foci agree better, on data not used to choose.

### Coarse voxels, first result (`buffer.jl`, 31 Dec 2026)

* PKIKP only, 10 004 delays (2000, 2010, 2025, 40-100 km variant), 5° voxels in 36 layers (liquid core left out), rays exact and checked against TauP (same slope; constant 0.45 s, absorbed by the earthquake term).
* Delays of stations left out (5 folds of 2° cells), error 0.6 s: earthquake and distance terms only 4.1 %, + top 100 km 8.7 %, + inner core 11.1 %, + mantle 16.3 %, all 16.9 %. The mantle and the crust help, the
  inner core adds nothing once they are there. 0.98 s left of 1.08 s (median 0.52 s): real but small, **not yet a correction of the CMB maps**. A neighbouring cell can share a voxel with the station left out: part of
  the gain is local.
* Not the cycle skips I expected: the histogram of the delays is smooth, no bump at ±1.3 s. PKiKP is in the same pulse (0.7 to 2.0 s after PKIKP at 130-139°, TauP). To do: other phases (PcP, ScS, SKS), better picks.

### Kernels in the core (`coreKernel.jl`, `plotCore.py`, 31 Dec 2026)

* Checks: displacement continuous at the CMB (0.9999); one solution per (ω, l) whatever the load (7e-11); time in the core from the kernel against TauP where PKIKP is alone: inner core 194.4 / 194.6 s at 165° (figure `figures/core_kernels.png` of the draft figures),
  208.4 / 207.9 s at 170°; outer core 495.1 / 495.1 and 487.1 / 487.5 s.
* At 130-150° the kernel of the peak is not that of the PKIKP ray (inner core 14.7 s against 32.8 at 130°, -5.3 against 49.3 at 135°): PKiKP (and PKPbc at 150°) is in the pulse and does not cross the inner core.
  **At our distances a delay of the peak is not a PKIKP delay**: the ray buffer must take both phases, or the kernel of the peak.
* Cost: basis of the core for 0.5-1 Hz, every 2nd frequency: 4.2e5 systems, about 8 core-hours, 5.8 GB. Gradient (46 earthquakes, 4 radii near the CMB: 199 core-hours), scaled by the area and 4 km between radii, not
  measured: inner core about 600 core-hours, outer core about 13 000. Mantle, 30 layers above D'': about 2400. None launched, needs the OK of N. Fuji. The inner core cannot arrive before PKIKP, so nothing of this is
  needed for the precursors.

### 2000 + 2010 + 2025, deeper than 100 km (`2025pkp_all`, 31 Dec 2026; no ellipticity)

* 49 earthquakes, 38 foci (3 new earthquakes, 1338 traces). Points above 3: 2.18 % (noise 0.36 %; 29 Jul 2025 is as high in the noise, 1.33 %, as in the precursors, 1.66 %). 7.0 % of the cells above the 99 % noise level.
* Between foci: ratio 1.001 (noise 0.991), 1.8 % of the cells above the 99 % noise level (1 % expected); correlation of the energy between foci 0.021 (noise 0.032). Nothing located.
* The patches of 2000 + 2010 stay. Two new ones, Arctic north of Europe and Fiji-Samoa (the two ends of the same paths), come with the 2025 earthquakes; the noise is raised in both places too: not a result.
* Test of 26 S 83 W: the new foci do not see the point (0 of the 8 needed): not concluded.

### 2000 + 2010 with the ellipticity (`g_ell`, `n_ell`, 31 Dec 2026)

* 46 earthquakes, 36 foci, 40 km. Points above 3: 2.01 % (2.03 % without), noise 0.25 % (0.24 %). 6.3 % of the cells above the 99 % noise level, as before.
* The map does not change: correlation of the agreement with and without the correction 0.9995 over 19 691 cells of 1°. The delays are small for most paths; the correction is kept because it is right, not for a gain.
* Between foci: ratio 1.000 (noise 0.990), 1.1 % of the cells above the 99 % noise level (1 % expected); correlation of the energy 0.024 for both. Nothing located. Ellipticity was not the reason.

### All years, 40 km and deeper (`mid40_all`, 31 Dec 2026; no ellipticity)

* 68 earthquakes, 54 foci. The 19 new earthquakes alone (`mid40`): points above 3 0.36 % (noise 0.07 %); most of it from 14 Aug and 14 Jul 2025, the 16 of 2000 bring almost nothing.
* All together: 2.01 % (noise 0.31 %), 6.4 % of the cells above the 99 % noise level; correlation with the map deeper than 100 km (with 2025) 0.993. Same patches.
* Between foci: ratio 1.005 (noise 0.994), 0.8 % of the cells above the 99 % noise level; correlation of the energy 0.019 (noise 0.024). Nothing located with 54 foci either.
* Second test of 26 S 83 W: 0 new foci of the 8 needed, not concluded.
* A map job waited two hours in the full `ncpum` and ran in two minutes in `ncpu`: give `-p ncpu,ncpum`.

### 2000 + 2010 with the ray times of ak135 (`g_ak`, `n_ak`, 1 Jan 2027)

* Same 46 earthquakes and ellipticity; PREM kernels delayed by the difference of ray times (`vmod=ak135`), not true ak135 kernels.
* Same map: correlation of the agreement with `g_ell` 0.997 (noise 0.976); 1191 of the 1239 cells above the 99 % noise level in PREM are so in ak135 (1220). Points above 3: 2.00 % (noise 0.24 %).
* Between foci: ratio 0.998 (noise 0.991), 0.9 % of the cells above the 99 % noise level (PREM 1.1 %, 1 % expected); correlation of the energy 0.029 ± 0.010, noise 0.023 ± 0.009 (PREM 0.024, 0.024).
* Both models are at the level of chance between foci: these data cannot choose between PREM and ak135. Suggestion: keep PREM as reference and give ak135 as the test of robustness. Decision: N. Fuji.

### All data available on 1 Jan 2027, ellipticity (`all_current_all`, `all_quiet_all`; `chainAll.sh`, 1 Jan 2027)

* 87 earthquakes, 64 foci, 40 km and deeper, M < 7: 43 of 2000, 19 of 2010 (deeper than 100 km only), 25 of 2025 (1 Jan-22 Apr and Jul-Dec; May-June not downloaded yet).
* With the 87, the noise is high: points above 3 2.11 % (noise 0.59 %). It comes from 2025-04-13 20:03 (noise window alone 14.0 %) and 2025-01-01 13:48 (7.7 %). **Main map = `all_quiet_all`: without the 3 earthquakes
  whose noise window has more than 1 % of points above 3** (these two and 2025-07-29 17:53, 1.33 %). The limit was chosen after seeing the maps, but uses the noise window only, not the precursors. Why this noise is coherent is not known.
* 84 earthquakes, 62 foci: points above 3 1.54 % (noise 0.20 %); 6.5 % of the cells above the 99 % noise level; correlation with `mid40_all` 0.94. The patches of Australia, Chile-Nazca, off Mexico and north Germany-Baltic stay;
  those of the South Atlantic, Arctic and Fiji-Samoa disappear with the 3 earthquakes: they were not reliable.
* Between foci: ratio 1.002 (noise 0.996), 0.7 % of the cells above the 99 % noise level (1 % expected): still nothing located. Energy: 0.018 +- 0.006 (noise 0.013 +- 0.005); 12 strongest foci 0.079 +- 0.034 (noise 0.014 +- 0.023), not significant.
* Test of 26 S 83 W (87 earthquakes): 1 new focus of the 8 needed, not concluded.

### Automatic update, catch-up of data centres, horizontals (1 Jan 2027)

Three chains on Stella, each queues its next step itself and follows the download arrays (one half-year per task, from 2025 backwards):

* `autoUpdate.sh ARRAY T`: after each PKP task, takes the new earthquakes, their tensors, `chainAll.sh`, then `mapAll.sh` for the map with everything (all, and without the noisy earthquakes). One dated line per update in `cmb_inv/auto/UPDATES.txt`, figures in `history/`. `CATCHUP=1`: catch-up of that half-year before the gradient.
* `catchNext.sh FAMILY ARRAY T` (`catchup.py`): asks again the centres that failed or timed out during the download. Writes only into `/gpfs/scratch/nobuaki/cmb_precursors_catchup`; summary in `CATCHUP.txt` there. The ObsPy mass downloader never asks again after a time-out, and cannot read the station list of GeoNet.
* `finishNext.sh FAMILY ARRAY T` (`finishHalfYear.py`), for SKS, SKKS and ScS: horizontals of events that have the vertical only, and events left by the 48 h limit; then the envelopes of these events again.

Why the horizontals were missing: the mass downloader takes the first channel pattern that matches, and the list began with BHZ. In `phases.py` (branch `cmb/precursors-scripts`, changed on Stella only, old copy `*.before_horizontals_20270101`) the patterns are now `BH[ZNE12],HH[ZNE12]` for the three families. In `make_envelopes.py` the rotation is done station by station: one wrong orientation in the metadata lost the whole event.
Test on 2 earthquakes (SKS, 6 and 8 Dec 2025): 447 -> 954 and 494 -> 1419 traces, 8 and 11 min, 54 -> 134 MB, no vertical file changed. About 90 events per half-year: 11 to 17 h, so the 48 h limit holds.

Checks of the automatic update (2 earthquakes of 2025 done again from the envelopes): with the same traces the gradients and diag(H), precursor and noise windows, are identical to the earlier ones, bit for bit.
It was not so at first: the boxes near a node of the PKIKP radiation were cut relative to the median of the earthquakes of the same lot (12 traces instead of 13 in a lot of 2). `checkWeights.py OUT REFERENCE.csv` now takes the medians from a fixed set (`cmb_inv/node_reference.csv`, the 3264 boxes of `2025more`), used by `chainAll.sh`. The lots before 1 Jan 2027 17:30 keep their own medians (688 to 3264 boxes).
With the official envelopes these two earthquakes have 5 traces more (204 instead of 199): the gradient of the small one (27 traces) changes by 39 %, of the other (177) by 8 %; the map does not change (1.537 %, noise 0.199 %), because the test map took the older files of earthquakes present twice. `mapAll.sh` now takes the newest lot.
R and T of SKS, SKKS, ScS (1 Jan 2027, `make_envelopes.py` on Stella only, old copies `*.before_*_20270101`): of 32 stations not rotated in the test, 26 had E, N, Z with different start and end (up to 6 s; ObsPy refuses the rotation), 6 had one horizontal only. Each station is now rotated on the common interval of its horizontals with the azimuths of the StationXML; ObsPy leaves channels already named N and E as they are, also when the metadata give another azimuth (GT.CPUP: 135 and 225 deg, IM.TKL: 355 and 85). Test: 27 more R and T, none lost, other traces unchanged; one horizontal only: left out.
Two more defects of `make_envelopes.py`, for all families, corrected the same evening: one damaged file (e.g. ZR.JD08) lost the whole earthquake (34 of 2000; done again with `envAgain.py ... missing`; the 5 of PKP are shallower than 40 km, so the map does not change), and dead channels (noise 0) passed the S/N test (1181 of 84 732 envelopes made before; `prepareData.py` already left them out of the PKP map; the old files of PcP, ScP, PKKP still have them: S/N not finite).
First look at SKS, 2000 (55 earthquakes with horizontals so far, `firstLookS.py`): R with S/N > 3 for 14.5 % of the stations (1523), T 8 %, Z 5 %. No precursor above the noise: power -13 to -6 s over -38 to -20 s, mean of earthquakes, 110-115 deg 1.43 (95 %: 0.95-2.18), 115-120 1.02 (0.81-1.29), 120-125 1.21 (0.94-1.56), 125-130 0.97 (0.71-1.33). The median noise power is 4 to 10 % of the peak: weaker precursors need stacking by region.
First look at ScS, 2000 (16 earthquakes with horizontals so far, 0.05-0.3 Hz): T with S/N > 3 for 36.6 % of the stations (491 traces, 320 of them at 70-80 deg). Power on T, same measure: 40-46 deg 2.66 (95 %: 1.68-4.42), but this is SS, which arrives in the window there (ray times of PREM), not a precursor; 46-65 deg, without SS, 1.24 (0.80-1.83), 40 traces: nothing above the noise. Beyond 65-70 deg S, SKS, pS, PS and SP are in the window. **Use ScS between about 46 and 65 deg only**; this is where the first 16 earthquakes have few stations. Median noise power there is about 10 % of the peak or more. `firstLookS.py` leaves out of the record section the stations with an amplitude above 30 times the median peak (3 here, listed in `ScS_numbers.txt`).
Horizontals of recent half-years take longer than a job (SKS 2025: about 70 min per earthquake, 88 earthquakes, limit 48 h), and the envelopes came only at the end. Since 2 Jan 2027 `finishHalfYear.py` notes the earthquakes done (`logs/done_FAMILY_START.txt`), starts none after 40 h, makes the envelopes, and `finishNext.sh` queues itself again until none is left (`finish_FAMILY_T_againK.log`, 8 times at most).

First look at PcP (5-30 deg, 0.5-1.5 Hz) and ScP (30-60 deg, 0.3-1.5 Hz), Z (2 Jan 2027, `firstLookP.py`, `shiftedControl.py`, `stacksScP.py`, `causalEnvelopes.py`; figures in `first_look_PcP_ScP/`):
* **The S/N test lets many wrong traces through.** Same processing with a false arrival 25 s early, 88 earthquakes of July-December 2025: S/N > 3 keeps 3.5 % of the PcP records, and 2.9 % at the false arrival; ScP 3.3 % against 1.5 %. S/N > 5: PcP 0.89 and 0.61 %, ScP 0.56 and 0.18 %. So most PcP traces do not show PcP. Ask also that the phase is the largest signal from -20 to +5 s, 0 to 4 s after PREM.
* PcP below 25 deg is hidden by the coda of P and, at 20-25 deg, by S; at 25-30 deg it is clear (72 of 102 traces with S/N > 5). **PcP should be downloaded at 30-70 deg** (to be decided by N. Fuji: a new download).
* ScP is clear: 2227 of 3203 traces with S/N > 5, about 2 s after PREM. The test of S/N looks only at +-3 s of PREM, so later peaks are cut: centre it on +2 to +2.5 s.
* Power -8 to -4 s over -18 to -10 s, ScP clean and seen: 0.57 to 1.30 from 30 to 55 deg, all compatible with 1. 55-60 deg: too few (11 traces).
* **False precursor of the filter.** In stacks of neighbouring traces by reflection point, 10 of 23 had energy 3-7 s before ScP (1.2 expected), 3-4 % of the peak. The zero-phase filter alone puts 4.3 % there for a 2 s pulse. With a causal filter: 3 of 20 (1.0 expected); two are aligned on a late peak of a complex source, the third (10 Aug 2024, 51 N 158 E, 31 deg) is alone, its neighbours are flat. **Nothing concluded.** Noise of the best stacks: 1 to 2 % of ScP. Use a causal filter for ScP and PcP before any inversion. The PKP maps are safe: window ends at -7 s (see the section on the leak).

SKS by region of the CMB (2 Jan 2027, `regionsSKS.py`, 115 earthquakes of 2000 and July 2025, 4771 R traces, cells of 10 deg where the ray enters and leaves the core): **no region with precursors.** With the zero-phase filter the power -13 to -6 s is 1.16-1.18 times the noise in the median cell; with the causal filter 1.00-1.01: the excess came from the filter.
Causal, cells above the 95 % level of chance: entering 2 of 53 (2.7 expected; noise control 4), leaving 9 of 77 (3.9 expected; noise control 6); the strongest ones (western North America, 65 N 175 W) are high in the noise control too. The test compares cells within each earthquake only.

Memory of the envelopes (2 Jan 2027): 10.4 GB for an earthquake with 10 652 traces (SKS, 14 July 2025), the jobs had 8 GB. Now 24 GB and one process per earthquake: a kill loses this earthquake only and is written as FAILED (before, `envAgain.py` waited for ever).

PcP at 30-70 deg: `pcpFar.sbatch` is ready and tested without downloading (88 earthquakes for July-December 2025); **not started, waits for the yes of N. Fuji** (asked 2 Jan 2027).

Centres still missing: GFZ/GEOFON (no answer from Stella nor from the Mac), Hi-net (`hinet.sh` is ready; HinetPy is in `~/venvs/hinet`; it needs `~/win32tools.tar.gz` from NIED, which it builds itself, not tested yet, and the NIED account, which only N. Fuji types).
The data on scratch are temporary: to be cleaned when the paper is finished (N. Fuji, 1 Jan 2027), with a list and his yes first.

### Cores per job on Stella (remark of N. Fuji, 31 Dec 2026)

* Nodes of `ncpu`/`ncpum` have 2 processors of 64 cores (128). A job does not take the whole node (Slurm gives cores and memory; checked: 5 of my jobs on one node), but it must divide it: **use 32 (or 16, 64) cores,
  not 24**, which leaves 8 cores empty and splits a job over the two processors. The gradient uses about 75 % of 24 cores; more threads per job would lose more.

## What the globes show, g and the damped step (question of N. Fuji, 1 Jan 2027)

* `11_globes.png` is not g nor H⁻¹g: both rows are C(x) = log10 [Σ_x' g(x')² / Σ_x' Σ_i g_i(x')²], x' within 2.5° of x, i over all traces of all earthquakes, g_i = w_i ∫ W (J_i * f_i) δd_i dt. Top: δd = precursors (-20 to -7 s);
  bottom: noise, -36.5 to -23.5 s since the window ends at -7 s ("36.5 to 20 s" above is for the old end at -3.5 s), weights from its own rms. Grey: diag H (mean of the four radii) below 1e-3 of its 99 % value. diag H is used for nothing else there.
* `plotStep.py OUT`: g and g / (diag H + λ) with their signs, λ = 0.1 of the median diag H, points of 6 km, and the same for the noise (`13_gradient_and_step.png`, `13b_..._noise.png`).
  Fringes of alternating sign, not structures. g follows the coverage; the step is largest at the badly sampled edges. Only diag H, so no amplitude can be read. C stays the map to interpret.
