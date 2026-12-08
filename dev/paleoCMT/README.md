# dev/paleoCMT — CMT of paleo-seismograms with RSGT Green's functions

Source inversion for historical earthquakes recorded on smoked-paper / mechanical seismographs
(here the 1905 Mongolian sequence: Tokyo-Hongo Omori records + European Wiechert records),
using a receiver-side strain Green's tensor (RSGT) catalogue: in a 1-D model one force disk
gives, by reciprocity, the synthetics of every station for any source point and moment tensor,
so the location × depth × mechanism search costs no extra solve.

```sh
cd ~/Documents/Github/flexOPT
julia --project=. -t auto dev/paleoCMT/run.jl dev/paleoCMT/events/bulnay1905.toml --model=PREM
julia --project=. -t auto dev/paleoCMT/run.jl dev/paleoCMT/events/bulnay1905.toml --model=iasp --quick
```
Options: `--model=PREM|iasp` (fills `{model}` in `paths.rsgt`), `--data=DIR` (or ENV `PALEO_DIR`),
`--out=DIR`, `--quick` (one half-duration, coarse double-couple grid).

## What it does

1. **Data** (`lib/paleoData.jl`): reads the digitised traces listed in the event TOML
   (`[[trace]]`: file, format, component, instrument, units, timing window), resamples at 1 s,
   applies a zero-phase Butterworth band-pass (biquads forward–backward; the same filter is
   applied to the synthetics). No FFT package needed.
2. **Green's functions** (`lib/paleoGreen.jl`): for each source node and station, the 6
   elementary spectra come from the RSGT catalogue through `moonSpectra`
   (`dev/moonRSGT/lib/moonSynthetics.jl`, local Lagrange interpolation in depth and distance);
   step moment → displacement, × instrument response (damped pendulum: T0, h or Wiechert ε,
   magnification V), × triangle source time function (half-duration grid), → time series
   (catalogue frequencies, ω_I undamping, cosine taper), → band-pass.
3. **Grid search** (`lib/paleoInversion.jl`): node (lat, lon, depth) × half-duration × double
   couple (strike/dip/rake grid). The scans carry no absolute time, so each trace has a free shift
   (±`lag` s around the predicted P or S, `phase_offset` s after the first sample). Misfit = 1 −
   weighted mean normalised cross-correlation. Fast: the cc of any mechanism is the linear
   combination of the 6 elementary cc's, normalised with the windowed 6×6 synthetic energy
   matrix at every shift. `polarity_free = true` for records whose paper polarity is unknown.
4. **Linear MT** at the best node and shifts, on the traces with calibrated amplitudes
   (`units = "mm"` on the paper): deviatoric (or full) least squares → M0, Mw, variance reduction.
5. **Outputs** (`paths.out_dir/<model>/`): `result.toml`, `misfit_cube.csv`, `misfit_maps.png`
   (one panel per depth, best DC per node), `fits.png` (data vs synthetics + beach balls).

## Conventions

* Moment tensors in this code's order (Mrr, Mrθ, Mrφ, Mθθ, Mθφ, Mφφ), (r, θ, φ) = (up, south, east) = GCMT (r, t, p).
* Elementary seismograms: pen displacement in mm for 1e18 N·m per component.
* Components: `Z` (up), `N`, `E` as recorded (the RSGT reader rotates).
* The catalogue (`rsgt_<MODEL>.jld2`) is built by `digitisation/rsgt_mongolia.jl build`
  (PREM / iasp with Q, depths 1, 5, 9, 15, 20 km, Δ = 31–59°, fmax 0.1 Hz, lmax = ωR/2 + 100).
  A grid depth must be a catalogue depth (or between two of them inside one layer).

## Known limitations (to do)

* RSGT surface waves (rsgt_<MODEL>.jld2 of 2026-12-04) ring at ~20 s and do not match the source-side
  ak135 Green's functions (gf_out/), while P and S agree: until fixed, use body-wave windows only.
  Suspects: strain at 15 km = PREM discontinuity (one-sided derivatives), h = 5 km in the crust.
* Weighting: Europe = 7 traces from one azimuth (306–315°, GTT/JENA 1° apart); Tokyo gets the same
  total weight, otherwise the European S shapes alone pick a normal fault at the grid corner.

* Point source: Bulnay ruptured ~375 km; the half-duration grid is a first proxy.
* Omori pen-arc (curvilinear) correction not applied; Omori vertical T0/h to be confirmed.
* Tokyo amplitudes are used for shape only (microfilm scale unknown).
* Schlupp & Cisternas traces have relative time only; Fig. 8/9/12 amplitudes are normalised.
