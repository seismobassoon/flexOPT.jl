# Deep source and the l-truncation of the Tokyo DSM codes (16 Dec 2026)

Plan: show that the l-cut of tish/tipsv (Kawai et al. 2006 style; `calamp`: stop the l-loop when
the *surface* amplitude of each (l,m) term stays below ratl·max for > 20 terms after lsuf) is fine
for surface receivers but not for receivers at depth (strain/displacement Green's tensors), and that
a cut based on the source–receiver radius ratio is the cheap, correct economy. No src/ change.

## Set-up
* PREM elastic, moment tensor (1, 0.6, −0.8, −0.3, 0.4, −0.7) at **635 km** (middle of the 600–670 km
  zone), stations 10–170° every 10°, φ = 90°, tlen 3276.8 s, f ≤ 0.05 Hz, ω_I·tlen = ln 10⁴, i = 0 kept.
* flexOPT: OPT5, h = 2.5 km, near-boundary family, own Γ source (dev/spherical1Delastic lib), receivers
  at 0, 300, 500 km. Three cuts in one pass (`deepSource.jl`, 18 min on 10 threads):
  ref = ωR/2.5 + ln(1e10)/|ln(r_r/r_s)|; DSM rule emulated (ratl 1e-5, surface amplitude, lsuf from
  Vs = 3.2 km/s); depth rule = ωR/2.5 + ln(1e6)/|ln(r_r/r_s)|.
* Classic codes (tmp/classicDSM_out/deep635 in the main checkout, binaries of tmp/classic_timing:
  tish-1.9.0 with the dclisb3/calmat fixes, tipsv-1.8.0, dsmti-3.1.8, all with i = 0 restored;
  re = 1e-5, ratl 1e-5 and 1e-12; dsmti ngrid_r 8000). They only have surface receivers.
  Not DSMsynTI-mpi itself (not cloned); its l-cut is the same calamp/calcutd logic — to check.

## Results (`analyse_635.log`, `../paper_figures/table_deepSource.{tex,csv}`, `fig_deepSource.{pdf,png}`)
| receiver depth | DSM surface-amplitude l-cut vs full sum | depth-aware cut (ε=1e-6) | mean lmax DSM / depth / ref |
|---|---|---|---|
| 0 km   | 3.9e-7 | 3.2e-7 | 336 / 531 / 619 |
| 300 km | 1.3e-4 | 3.3e-7 | 336 / 643 / 805 |
| 500 km | **8.4e-3** | 6.8e-7 | 336 / 993 / 1389 |

* At the surface the DSM cut is legitimate (4e-7) and cheapest. For a receiver at depth it is not:
  the error grows to 1e-4 at 300 km and ~1 % at 500 km (135 km above the source), because the terms
  evanescent at the surface are not evanescent at the receiver. The depth-aware cut keeps ≤ 7e-7 at
  every depth at 1.6–3× the DSM l-range (for the deep receivers only).
* Surface, classic codes vs OPT5 (ref): tish+tipsv 4.8e-5 (same for ratl 1e-5 and 1e-12: they differ
  by 3.8e-7); dsmti ngrid_r = 8000: 2.7e-2 (its own grid error, as in p8 at 500 km: 2.9e-2).
* Zero frequency: dropping i = 0 (as the distributed tish/tipsv do) changes the spectra by 3.9e-3 —
  10× more than the l-cut at the surface; with i = 0 removed from both sides the misfits above are
  unchanged (column "without i = 0").
* First attempt at **590 km** (`analyse_590.log`, `*_590.*`): same l-cut conclusion (2.1e-2 at 500 km),
  but OPT5 h = 2.5 km was 2 % off tipsv: its source stencil reaches the 600 km discontinuity node.
  At h = 1.25 km (stencil inside the zone) OPT5 = tipsv to 1e-5 at low frequency. The one-sided Γ at
  interfaces (p8 note) is still to do.
