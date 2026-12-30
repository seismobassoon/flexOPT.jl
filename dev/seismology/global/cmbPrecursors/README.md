# dev/seismology/global/cmbPrecursors — 3-D lowermost mantle from CMB precursors at ~1 Hz

Started 20 Dec 2026 (Nobu, with Claude). Idea: Fuji & Chevrot, AGU 2012 (DSM Kernel Suite PKP precursor kernels).

Goal: Vp, Vs, Qp, Qs in the lowermost ~500 km from PKP, PKKP, PcP, ScP and ScS precursors (plus their main phases),
by correlating precursor waveforms with Fréchet derivatives from SGTs, starting from PREM / ak135 with no a priori,
Gauss–Newton Hessian accumulated datum by datum. Thermochemical re-inversion in `dev/int_seis/ThermoChemGeoph/`.
Neighbour project: `dev/seismology/global/VsQsCMBglobal/` (S/ScS/Sdiff Vs–Qs).

- `scripts/`: data acquisition (FDSN mass download, Hi-net via HinetPy with credentials from the environment)
  and waveforms + envelopes to HDF5. See `scripts/README.md`.
- Method note and EPSL outline: Claude Doc in the flexOPT project (not in git).

`src/` is not touched.
