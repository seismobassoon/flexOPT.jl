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
