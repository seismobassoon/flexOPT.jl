#!/usr/bin/env python
"""SKS and SKKS (R): power before the phase by region of the CMB, where the ray enters and leaves the core (Claude, 2 Jan 2027).   python regionsSKS.py FAMILY OUT ENVELOPES...
For each trace log(power PRE / power REF); mean of earthquakes in cells of 10 deg (>= 8 traces, >= 3 earthquakes). Control: the same with a window inside the noise. Chance: cells drawn again with the ratios exchanged between traces of one earthquake."""
import sys, os, glob, h5py, collections, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from obspy.taup import TauPyModel
fam, out = sys.argv[1:3]; os.makedirs(out, exist_ok=True); M = TauPyModel("prem"); memo = {}; rng = np.random.default_rng(1)
REF, PRE, CON = (-38, -29), (-13, -6), (-27, -20); PH = "P Pdiff PP PPP pP sP S Sdiff SS SP PS PKP PKIKP PKiKP SKP PKS SKIKP pPKP sPKP pSKS sSKS SKKS SKIKS SKKP PKKP PcS ScP ScS pS sS PKKS".split()
def ray(dep, d):
    q = (round(dep / 20) * 20, round(d))
    if q not in memo:
        a = M.get_pierce_points(max(q[0], 1), q[1], [fam]); b = M.get_travel_times(max(q[0], 1), q[1], PH + [fam]); s = min((x.time for x in b if x.name == fam), default=None)
        if s is None or not len(a): memo[q] = None
        else:
            p = a[0].pierce; c = np.degrees(p["dist"][np.abs(p["depth"] - 2891) < 1]); memo[q] = (c[0], c[-1], sorted({x.name for x in b if x.name != fam and -39 < x.time - s < -3}))
    return memo[q]
def point(la, lo, az, d):
    la, lo, az, d = map(np.radians, (la, lo, az, d)); y = np.arcsin(np.sin(la) * np.cos(d) + np.cos(la) * np.sin(d) * np.cos(az)); return np.degrees(y), (np.degrees(lo + np.arctan2(np.sin(az) * np.sin(d) * np.cos(la), np.cos(d) - np.sin(la) * np.sin(y))) + 180) % 360 - 180
Z = []; n = collections.Counter()
for g in sorted(x for D in sys.argv[3:] for x in glob.glob(D + "/*.h5")):
    h = h5py.File(g, "r"); e = os.path.basename(g)[:-3]; dep = float(h.attrs["depth_km"])
    for k in h:
        a = h[k].attrs
        if k[-1] != "R" or "env_prem" not in h[k] or not (np.isfinite(a["snr"]) and a["noise_rms"] > 0): continue
        r = ray(dep, float(a["distance"])); n["R"] += 1
        if r is None: n["no ray"] += 1; continue
        if r[2]: n["other phase in the window"] += 1; n.update("  " + x for x in r[2]); continue
        v = h[k]["env_prem"][()].astype(float) ** 2; t = a["t0_rel"] + a["dt"] * np.arange(len(v)); m = lambda w: v[(t >= w[0]) & (t < w[1])].mean(); s, f = (point(h.attrs["lat"], h.attrs["lon"], a["azimuth"], x) for x in r[:2])
        Z.append(dict(e=e, d=float(a["distance"]), pre=np.log(m(PRE) / m(REF)), con=np.log(m(CON) / m(REF)), IN=s, OUT=f, v=v[:690] / a["peak_ref_prem"] ** 2))
if not Z: sys.exit("no trace")
L = [f"{fam}: {len({z['e'] for z in Z})} earthquakes, {len(Z)} R traces used; counts: {dict(n)}"]
def cells(side, val):
    C = collections.defaultdict(lambda: collections.defaultdict(list)); [C[(int(z[side][0] // 10), int(z[side][1] // 10))][z["e"]].append(x) for z, x in zip(Z, val)]
    return {c: (np.mean([np.median(x) for x in E.values()]), sum(map(len, E.values())), len(E)) for c, E in C.items() if sum(map(len, E.values())) >= 8 and len(E) >= 3}
G = collections.defaultdict(list); [G[z["e"]].append(i) for i, z in enumerate(Z)]
fig, ax = plt.subplots(2, 2, figsize=(14, 7.5)); top = []
for i, side in enumerate(("IN", "OUT")):
    for j, w in enumerate(("pre", "con")):
        val = np.array([z[w] for z in Z]); C = cells(side, val); R = collections.defaultdict(list)
        for _ in range(500):
            p = val.copy(); [p.__setitem__(x, rng.permutation(val[x])) for x in G.values()]; [R[c].append(y[0]) for c, y in cells(side, p).items()]
        P = {c: np.mean(np.array(R[c]) >= C[c][0]) for c in C}; k = sum(p < .05 for p in P.values()); L.append(f"{side}, {'precursor' if w == 'pre' else 'noise control'}: {len(C)} cells, {k} above the 95 % level of chance ({.05 * len(C):.1f} expected), median ratio {np.exp(np.median([c[0] for c in C.values()])):.2f}")
        if w == "pre": top += [(P[c], side, c, *C[c]) for c in C]
        s = ax[i, j].scatter([10 * c[1] + 5 for c in C], [10 * c[0] + 5 for c in C], c=[c[0] / np.log(10) for c in C.values()], s=[20 + 4 * min(c[1], 60) for c in C.values()], cmap="RdBu_r", vmin=-.6, vmax=.6, marker="s", edgecolors=["k" if P[c] < .05 else "none" for c in C], linewidths=1.5); fig.colorbar(s, ax=ax[i, j], label="log10 power ratio")
        for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "coast.txt")).read().split(">"):
            x = np.array([r.split()[:2] for r in l.splitlines()[1:] if len(r.split()) >= 2 and r[0] != "#"], float)
            if len(x) > 1: x[:, 0] = (x[:, 0] + 180) % 360 - 180; x[1:][np.abs(np.diff(x[:, 0])) > 180] = np.nan; ax[i, j].plot(*x.T, color="0.6", lw=.5, zorder=0)
        ax[i, j].set(xlim=(-180, 180), ylim=(-90, 90), title=f"{fam} {'enters' if side == 'IN' else 'leaves'} the core: {'precursor, -13..-6 s' if w == 'pre' else 'noise control, -27..-20 s'}")
fig.tight_layout(); fig.savefig(f"{out}/{fam}_regions.png", dpi=160); top.sort(key=lambda x: (x[0], -x[3])); fig, ax = plt.subplots(figsize=(9, 5)); t = -40 + .1 * np.arange(690)
for p, side, c, r, a, b in top[:5]:
    q = [z["v"] for z in Z if (int(z[side][0] // 10), int(z[side][1] // 10)) == c and len(z["v"]) == 690]; n_ = f"{side} {10 * c[0] + 5:+d} {10 * c[1] + 5:+d}"; ax.semilogy(t, np.median(q, 0), label=f"{n_}: {a} traces, {b} eq."); L.append(f"{n_}: ratio {np.exp(r):.2f}, {a} traces, {b} earthquakes, p = {p:.3f}")
ax.semilogy(t, np.median([z["v"] for z in Z if len(z["v"]) == 690], 0), "k", lw=2, label="all"); ax.axvspan(*PRE, color="C1", alpha=.15); ax.axvspan(*REF, color="0.5", alpha=.12); ax.set(xlabel=f"time from {fam} (PREM), s", ylabel="median envelope² / peak²", title=f"{fam}, R: the five cells with the strongest ratio (chosen after the fact)"); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(f"{out}/{fam}_regions_stacks.png", dpi=160)
open(f"{out}/{fam}_regions_numbers.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
