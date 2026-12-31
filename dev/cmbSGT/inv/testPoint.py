#!/usr/bin/env python
"""Test of one point fixed in advance, on new foci only (Claude, 31 Dec 2026; rule in README.md, written before any 2025 data were used).   python testPoint.py OUT [SIGNAL]
For each focus without any earthquake of 2000 or 2010 that lights the point: U = share of the cells lit by this focus with a lower L (energyFoci.py, 1.5 deg circles) than the cell of the point.
Without structure U is uniform. Fisher: -2 sum log(1 - U) against chi2 with 2n degrees of freedom. The result counts once, with the first 8 new foci in the order of processing."""
import sys, numpy as np
from math import exp, factorial
O = sys.argv[1]; SG = sys.argv[2] if len(sys.argv) > 2 else "g_w7"; LAT, LON, NEED = -26.0, -83.0, 8
z = np.load(f"{O}/figures_waveform_{SG}/energy_foci.npz"); D = np.pi / 180; la, lo = z["lat"], z["lon"]
i = np.argmax(np.sin(la * D) * np.sin(LAT * D) + np.cos(la * D) * np.cos(LAT * D) * np.cos((lo - LON) * D)); print(f"cell {la[i]:.1f} N {lo[i]:.1f} E")
old = lambda m: any(e[:4] in ("2000", "2010") for e in m.split())
for lab, sel in (("NEW foci (the test)", lambda m: not old(m)), ("foci of 2000 and 2010 (where the point was found: no value as a test)", old)):
    for nm, L in (("precursors", z["S"]), ("noise", z["N"])):
        U = [(str(m), (L[k][np.isfinite(L[k])] < L[k, i]).mean()) for k, m in enumerate(z["foci"]) if sel(str(m)) and np.isfinite(L[k, i])]; n = len(U)
        x = -np.log(np.clip([1 - u for _, u in U], 1e-3, 1)).sum() if n else 0; p = exp(-x) * sum(x ** j / factorial(j) for j in range(n)) if n else 1
        print(f"{lab}, {nm}: {n} foci, p = {p:.3f}" + (f"   ({NEED} needed: not concluded)" if n < NEED and "NEW" in lab else ""), " ".join(f"{m.split()[0]}:{u:.2f}" for m, u in U))
