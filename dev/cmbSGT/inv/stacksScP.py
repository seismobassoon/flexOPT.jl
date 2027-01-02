#!/usr/bin/env python
"""ScP (or PcP): linear stacks of neighbouring traces of one earthquake, by reflection point on the CMB (Claude, 2 Jan 2027).   python stacksScP.py FAMILY ENVELOPES OUT [DELAY]     DELAY: taken off the times of the files, s (causalEnvelopes.py: 0.7 of the filter - 2.5 of its SHIFT = -1.8)
Traces with S/N > 5, no other ray of PREM from -21 to +3 s, the phase as the largest signal. Aligned on the phase (correlation with the stack, -1 to +4 s, shifts within 1.5 s), true amplitudes, plain mean. Cells of 2 deg with >= 15 traces.
Measure: rms of the stack -7..-3 s before the peak of the phase over rms -17..-10 s. Chance: signs of the traces changed at random (400 times), which keeps the noise and removes what is coherent."""
import sys, os, glob, h5py, collections, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from obspy.taup import TauPyModel
fam, D, out = sys.argv[1:4]; os.makedirs(out, exist_ok=True); M = TauPyModel("prem"); rng = np.random.default_rng(1); memo = {}
PH = "P p Pdiff PP PPP pP sP pPP sPP PcP pPcP sPcP PcPPcP S s SS SSS sS pS SP PS ScS ScP PKiKP pPKiKP sPKiKP PKIKP SKS sSP".split()
def ray(dep, d):
    q = (round(dep / 10) * 10, round(d * 2) / 2)
    if q not in memo:
        a = M.get_pierce_points(max(q[0], 1), q[1], [fam]); b = M.get_travel_times(max(q[0], 1), q[1], PH)
        if not len(a): memo[q] = None
        else: p = a[0].pierce; s = a[0].time; memo[q] = (float(np.degrees(p["dist"][np.argmax(p["depth"])])), any(x.name != fam and -21 < x.time - s < 3 for x in b))
    return memo[q]
def point(la, lo, az, d):
    la, lo, az, d = map(np.radians, (la, lo, az, d)); y = np.arcsin(np.sin(la) * np.cos(d) + np.cos(la) * np.sin(d) * np.cos(az)); return np.degrees(y), (np.degrees(lo + np.arctan2(np.sin(az) * np.sin(d) * np.cos(la), np.cos(d) - np.sin(la) * np.sin(y))) + 180) % 360 - 180
t = -20 - (float(sys.argv[4]) if len(sys.argv) > 4 else 0) + .1 * np.arange(500); W = (t >= -1) & (t <= 4); C = collections.defaultdict(list); nev = 0
for g in sorted(glob.glob(D + "/*.h5")):
    h = h5py.File(g, "r"); e = os.path.basename(g)[:-3]; dep = float(h.attrs["depth_km"])
    for k in h:
        a = h[k].attrs
        if "wav_prem" not in h[k] or not (np.isfinite(a["snr"]) and a["snr"] > 5 and a["noise_rms"] > 0): continue
        v = h[k]["env_prem"][()][:500]
        if len(v) < 500 or not 0 <= t[t <= 5][np.argmax(v[t <= 5])] <= 4: continue
        r = ray(dep, float(a["distance"]))
        if r is None or r[1]: continue
        la, lo = point(h.attrs["lat"], h.attrs["lon"], a["azimuth"], r[0]); C[(e, int(la // 2), int(lo // (2 / max(.2, np.cos(np.radians(la))))))].append((h[k]["wav_prem"][()][:500].astype(float), v.max(), la, lo, float(a["distance"]), dep))
S = []
for c, q in C.items():
    A = np.median([x[1] for x in q]); q = [x for x in q if A / 10 < x[1] < 10 * A]
    if len(q) < 15: continue
    X = np.array([x[0] for x in q]); Y = X.copy()
    for _ in range(4):
        b = Y.mean(0) if _ else X[np.argmin([abs(x[1] - A) for x in q])]
        for i, x in enumerate(X): Y[i] = max((np.roll(x, s) for s in range(-15, 16)), key=lambda y: np.dot(y[W], b[W]) / np.linalg.norm(y[W]))
    Y = Y[[np.corrcoef(y[W], Y.mean(0)[W])[0, 1] > .5 for y in Y]]
    if len(Y) < 15: continue
    b = Y.mean(0); p = t[W][np.argmax(np.abs(b[W]))]; pre, ref = (t >= p - 7) & (t < p - 3), (t >= p - 17) & (t < p - 10); m = lambda b: np.sqrt(np.mean(b[pre] ** 2) / np.mean(b[ref] ** 2)); R = [m((Y * rng.choice((-1, 1), len(Y))[:, None]).mean(0)) for _ in range(400)]
    S.append(dict(c=c, n=len(Y), b=b, p=p, r=m(b), P=(1 + sum(x >= m(b) for x in R)) / 401, la=np.mean([x[2] for x in q]), lo=np.mean([x[3] for x in q]), d=np.mean([x[4] for x in q]), dep=q[0][5], pk=np.abs(b[W]).max(), a=np.sqrt(np.mean(b[pre] ** 2)) / np.abs(b[W]).max(), f=np.sqrt(np.mean(b[ref] ** 2)) / np.abs(b[W]).max()))
S.sort(key=lambda s: s["P"]); L = [f"{fam}: {sum(map(len, C.values()))} traces, {len({c[0] for c in C})} earthquakes before the stacks; {len(S)} stacks of >= 15 traces, {len({s['c'][0] for s in S})} earthquakes; {sum(s['P'] < .05 for s in S)} with p < 0.05 ({.05 * len(S):.1f} expected by chance); median noise of a stack over its peak {np.median([s['f'] for s in S]) if S else np.nan:.3f}"]
L += [f"{s['c'][0]} {s['dep']:.0f} km, reflection {s['la']:.1f} N {s['lo']:.1f} E, {s['d']:.0f} deg, {s['n']} traces: ratio {s['r']:.2f}, p = {s['P']:.3f}, rms before over the peak {s['a']:.3f}, noise {s['f']:.3f}" for s in S]
if S:
    O = sorted(S, key=lambda s: (s["c"][0], s["la"]))[:40]; fig, ax = plt.subplots(1, 2, figsize=(15, 2 + .3 * len(O)), sharey=True)
    for i, s in enumerate(O):
        for a, g in zip(ax, (1, 6)): a.plot(t - s["p"], i - .8 * g * np.clip(s["b"] / s["pk"], -1 / g, 1 / g) if g > 1 else i - .8 * s["b"] / s["pk"], color="C3" if s["P"] < .05 else "k", lw=.8)
    ax[0].set_yticks(range(len(O)), [f"{s['c'][0]}, {s['la']:.0f}N {s['lo']:.0f}E, {s['n']}" for s in O], fontsize=7); ax[0].invert_yaxis(); ax[0].set_title(f"{fam}: stacks by reflection point (each drawn over its peak)"); ax[1].set_title("the same 6 times larger, clipped; red: p < 0.05")
    for a in ax: a.axvspan(-7, -3, color="C1", alpha=.15); a.axvspan(-17, -10, color="0.5", alpha=.12); a.set(xlim=(-18, 20), xlabel=f"time from the peak of {fam}, s")
    fig.tight_layout(); fig.savefig(f"{out}/{fam}_stacks.png", dpi=150)
open(f"{out}/{fam}_stacks_numbers.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
