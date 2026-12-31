#!/usr/bin/env python
"""Can a scatterer in the inner core, the outer core or the mantle arrive before PKIKP? (Claude, 31 Dec 2026)   python scattererTiming.py OUT.png
PREM, surface source, rays only (no diffraction), P legs, scatterer in the great circle plane: earliest time of source -> scatterer -> receiver minus PKIKP, for each radius of the scatterer.
At least one leg goes through the core. Outer core points: both legs stay out of the inner core or not, the earliest counts."""
import os, sys, numpy as np, obspy.taup
L = []
for l in open(os.path.join(os.path.dirname(obspy.taup.__file__), "data", "prem.nd")):
    q = l.split()
    if len(q) >= 3:
        try: L.append((float(q[0]), float(q[1])))
        except ValueError: pass
L = np.array(L); R = 6371.0; CMB, ICB = 3480.0, 1221.5; z = L[:, 0]; keep = [i for i in range(len(L) - 1) if z[i + 1] > z[i]]
rt, rb, vt, vb = [], [], [], []
for i in keep:
    n = max(1, int(np.ceil((z[i + 1] - z[i]) / 5))); zz = np.linspace(z[i], z[i + 1], n + 1); vv = np.interp(zz, [z[i], z[i + 1]], [L[i, 1], L[i + 1, 1]]); rt += list(R - zz[:-1]); rb += list(R - zz[1:]); vt += list(vv[:-1]); vb += list(vv[1:])
rt, rb, vt, vb = map(np.array, (rt, rb, vt, vb)); rb = np.maximum(rb, 1e-3); eT, eB = rt / vt, rb / vb; g = np.log(eT / eB) / np.log(rt / rb); g = np.where(np.abs(g) < 1e-6, 1e-6, g)
P = np.linspace(0.05, eT[0] * .9999, 60001)
def cum(p):
    "distance and time from the surface to the bottom of every layer; turning layer"
    D = T = 0.0; out = []
    for a, b, k in zip(eT, eB, g):
        if p >= a: return out, (D, T)
        if p >= b and k > 0: return out, (D + np.arccos(p / a) / k, T + np.sqrt(a * a - p * p) / k)
        D += (np.arccos(p / a) - np.arccos(p / b)) / k; T += (np.sqrt(a * a - p * p) - np.sqrt(b * b - p * p)) / k; out.append((D, T))
    return out, (D, T)
C = [cum(p) for p in P[::4]]; P = P[::4]; nl = len(rb); th = np.radians(np.arange(0, 180.01, .25))
turnlayer = np.array([len(c[0]) for c in C]); rturn = np.where(turnlayer < nl, rt[np.minimum(turnlayer, nl - 1)], 0)
def table(D, T, ok):
    "earliest time against distance: segments between neighbouring slownesses of the same branch"
    t = np.full(len(th), np.inf); D = np.asarray(D)
    for i in range(len(D) - 1):
        if ok[i] and ok[i + 1] and abs(D[i + 1] - D[i]) < .2:
            a, b = sorted((D[i], D[i + 1])); s = np.where((th >= a) & (th <= b))[0]
            if len(s): t[s] = np.minimum(t[s], T[i] + (T[i + 1] - T[i]) * (th[s] - D[i]) / (D[i + 1] - D[i] if D[i + 1] != D[i] else 1))
    return t
full = np.array([c[1] for c in C]); ik = table(2 * full[:, 0], 2 * full[:, 1], rturn < ICB)
i130 = np.argmin(abs(np.degrees(th) - 130)); print(f"check: PKIKP at 130 deg {ik[i130]:.1f} s (TauP {[a.time for a in obspy.taup.TauPyModel('prem').get_travel_times(0, 130, ['PKIKP'])][0]:.1f} s)")
DIST = (125, 130, 135, 140, 143); rows = []
RR = list(range(200, 1201, 100)) + [1230] + list(range(1300, 3401, 100)) + [3460] + list(range(3490, 4300, 50)) + list(range(4300, 6350, 100))
for r in RR:
    k = np.argmin(abs(rb - r)); has = turnlayer > k; d = np.array([c[0][k] if len(c[0]) > k else (np.nan, np.nan) for c in C]); D1, T1 = d[:, 0], d[:, 1]; D2, T2 = 2 * full[:, 0] - D1, 2 * full[:, 1] - T1
    man = has & (rturn >= CMB); core = has & (rturn < CMB); down = table(D1, T1, has); upm = table(D2, T2, man); upc = table(D2, T2, core)
    anyleg = np.minimum(down, np.minimum(upm, upc)); need = upc if r > CMB else anyleg; res = []
    for dist in DIST:
        n = int(round(dist / .25)); a = np.arange(len(th)); best = np.inf
        for j in (n - a, a - n, 2 * (len(th) - 1) - n - a):                                            # scatterer between, beyond, or behind
            m = (j >= 0) & (j < len(th)); best = min(best, (anyleg[a[m]] + need[j[m]]).min(), (need[a[m]] + anyleg[j[m]]).min())
        res.append(best - ik[n])
    rows.append([rb[k]] + res); print(f"r {rb[k]:6.0f} km ({'inner core' if r < ICB else 'outer core' if r < CMB else 'mantle, %4.0f km above the CMB' % (rb[k] - CMB)}): earliest minus PKIKP at 125 to 143 deg: " + " ".join(f"{x:7.1f}" for x in res))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
A = np.array(rows); f, a = plt.subplots(figsize=(7, 7)); a.axvspan(-20, -7, color="0.85", label="window of the precursors")
for i, d in enumerate(DIST): a.plot(np.where(A[:, i + 1] > 25, np.nan, A[:, i + 1]), A[:, 0], color=plt.cm.viridis(i / 5), label=f"{d}\u00b0")
for r, n in ((ICB, "inner core boundary"), (CMB, "CMB")): a.axhline(r, color="k", lw=.8); a.text(24, r + 40, n, ha="right", fontsize=9)
a.axvline(0, color="k", lw=.8, ls=":"); a.set_xlim(-60, 25); a.set_ylim(0, 6371); a.set_xlabel("earliest scattered arrival minus PKIKP (s)"); a.set_ylabel("radius of the scatterer (km)"); a.set_title("Which scatterers can arrive before PKIKP? (PREM, rays)"); a.legend(loc="upper left", fontsize=9); f.tight_layout(); f.savefig(sys.argv[1], dpi=160)
