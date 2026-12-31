#!/usr/bin/env python
"""Foci combined by the energy of their gradient, without its sign (Claude, 31 Dec 2026).   python energyFoci.py OUT [SIGNAL NOISE] [radius_deg]
For each focus: R = energy of g over its incoherent energy in circles (default 1.5 deg), and L = log R minus its mean over the area the focus lights, so that an earthquake with
strong precursors does not count everywhere. (1) Do two independent foci point to the same places? Correlation of L over the cells they share, all pairs, against the noise.
(2) Map: mean of L over the foci of a cell (at least 3), against the same map of the noise. -> energy_foci.npz, 12_energy_of_foci.png"""
import sys, os, glob, csv, numpy as np
from scipy.spatial import cKDTree
O = sys.argv[1]; SG, NG = sys.argv[2:4] if len(sys.argv) > 3 else ("gradient_coherence", "gradient_noise"); rad = float(sys.argv[4]) if len(sys.argv) > 4 else 1.5; D = np.pi / 180; r = 1
p = np.fromfile(f"{O}/{SG}/fine.bin", np.float32).reshape(-1, 2); c = np.loadtxt(f"{O}/{SG}/coarse.csv", delimiter=","); n, nc = len(p), len(c); lat = np.round(c[:, 0], 3); i0 = np.searchsorted(lat, np.unique(lat)); cnt = np.diff(np.append(i0, nc))
def cellOf(la, lo): k = np.clip(np.floor(la + 90).astype(int), 0, 179); return i0[k] + np.clip(np.floor((lo + 180) / 360 * cnt[k]).astype(int), 0, cnt[k] - 1)
cell = cellOf(p[:, 0], p[:, 1]); X = np.stack([np.cos(c[:, 0] * D) * np.cos(c[:, 1] * D), np.cos(c[:, 0] * D) * np.sin(c[:, 1] * D), np.sin(c[:, 0] * D)], 1); nb = cKDTree(X).query_ball_point(X, rad * D); sm = lambda v: np.array([v[j].sum() for j in nb])
E = sorted(os.path.basename(x)[2:-4] for x in glob.glob(f"{O}/{SG}/g_*.bin")); foc = {}
for y in sorted({os.path.dirname(os.path.dirname(os.path.realpath(f"{O}/{SG}/g_{e}.bin"))) for e in E}): foc.update({q["id"]: (float(q["lat"]), float(q["lon"])) for q in csv.DictReader(open(f"{y}/moment_tensors.csv"))})
grp = []
for e in E:
    v = foc[e]; g = next((g for g in grp if np.hypot(v[0] - foc[g[0]][0], (v[1] - foc[g[0]][1]) * np.cos(v[0] * D)) < 1.5), None); g.append(e) if g else grp.append([e])
def maps(G):
    L = np.full((len(grp), nc), np.nan); mean = np.zeros(len(grp))
    for i, m in enumerate(grp):
        a = np.zeros(n); q = np.zeros(n)
        for e in m: x = np.memmap(f"{O}/{G}/g_{e}.bin", np.float32, "r", shape=(n, 4, 2), order="F"); a += x[:, r, 0]; q += x[:, r, 1]
        A, I = sm(np.bincount(cell, a ** 2, nc)), sm(np.bincount(cell, q, nc)); ok = I > 1e-2 * np.percentile(I, 99); l = np.log10(np.maximum(A[ok], 1e-300) / I[ok]); mean[i] = (A[ok] / I[ok]).mean(); L[i, ok] = l - l.mean()
    return L, mean
S, ms = maps(SG); N, mn = maps(NG); print(f"{len(E)} earthquakes, {len(grp)} foci; circles of {rad} deg; foci with mean R > 1.3: precursors {(ms > 1.3).sum()}, noise {(mn > 1.3).sum()}")
sep = lambda i, j: np.hypot(foc[grp[i][0]][0] - foc[grp[j][0]][0], (foc[grp[i][0]][1] - foc[grp[j][0]][1] + 180) % 360 - 180)
def pairs(L, use):
    o = []
    for i in use:
        for j in use:
            if j <= i: continue
            k = np.isfinite(L[i]) & np.isfinite(L[j])
            if k.sum() >= 100 and L[i, k].std() > 1e-3 and L[j, k].std() > 1e-3: o.append((np.corrcoef(L[i, k], L[j, k])[0, 1], k.sum(), i, j))
    return np.array(o).reshape(-1, 4)
top = np.argsort(ms)[::-1][:12]
for nm, use in (("all foci", range(len(grp))), ("12 foci with the strongest precursors", sorted(top))):
    a, b = pairs(S, use), pairs(N, use)
    if len(a) > 2 and len(b) > 2: print(f"{nm}: correlation of L between pairs of foci: precursors {a[:, 0].mean():+.3f} +- {a[:, 0].std() / np.sqrt(len(a)):.3f} ({len(a)} pairs), noise {b[:, 0].mean():+.3f} +- {b[:, 0].std() / np.sqrt(len(b)):.3f} ({len(b)} pairs)")
k = np.isfinite(S).sum(0); kn = np.isfinite(N).sum(0); w = np.clip(ms - 1, 0, None); wn = np.clip(mn - 1, 0, None)
def comb(L, w): f = np.isfinite(L); return np.where(f.sum(0) >= 3, (np.where(f, L, 0) * np.sqrt(1.0)).sum(0) / np.sqrt(np.maximum(f.sum(0), 1)), np.nan)
a, b = comb(S, w), comb(N, wn); print(f"mean of L times sqrt(number of foci), cells with >= 3 foci: precursors {np.isfinite(a).sum()} cells, std {np.nanstd(a):.3f}, 99 % {np.nanpercentile(a, 99):.2f}, largest {np.nanmax(a):.2f}; noise std {np.nanstd(b):.3f}, 99 % {np.nanpercentile(b, 99):.2f}, largest {np.nanmax(b):.2f}")
t = np.nanpercentile(b, 99); print(f"cells above the 99 % level of the noise: {100 * np.nanmean(np.where(np.isfinite(a), a > t, np.nan)):.1f} %"); rng = np.random.default_rng(0)
best = [i for i in np.argsort(np.where(np.isfinite(a), a, -9))[::-1][:300]]; seen = []
for i in best:
    if all(np.degrees(np.arccos(np.clip(X[i] @ X[j], -1, 1))) > 8 for j in seen): seen.append(i)
for i in seen[:6]: q = np.where(np.isfinite(S[:, i]))[0]; print(f"  {c[i, 0]:.0f} N {c[i, 1]:.0f} E: {a[i]:.2f}, {len(q)} foci, L > 0 for {(S[q, i] > 0).sum()}; strongest from one focus {S[q, i].max():.2f}; noise there {b[i]:.2f}")
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
F = f"{O}/figures_waveform_{SG}"; LO, LA = np.meshgrid(np.arange(-179.75, 180, .5), np.arange(-89.75, 90, .5)); pix = cellOf(LA.ravel(), LO.ravel()).reshape(LA.shape); f, ax = plt.subplots(2, 1, figsize=(10, 10.5)); H = os.path.dirname(os.path.abspath(__file__))
for x, v, t in ((ax[0], a, "Precursors"), (ax[1], b, "Control: noise before the precursors")):
    im = x.pcolormesh(LO, LA, np.ma.masked_invalid(v[pix]), cmap="RdBu_r", vmin=-.6, vmax=.6, rasterized=True); x.set_facecolor("0.8"); plt.colorbar(im, ax=x, shrink=.8, label="mean of L x sqrt(foci)"); x.set_title(t); s = []
    for l in open(H + "/coast.txt").read().split(">"):
        q = np.array([[float(z) for z in u.split()[:2]] for u in l.splitlines()[1:] if u.strip() and u[0] != "#"])
        if len(q) > 1: q[:, 0] = (q[:, 0] + 180) % 360 - 180; q = np.insert(q, np.where(np.abs(np.diff(q[:, 0])) > 90)[0] + 1, np.nan, 0); x.plot(q[:, 0], q[:, 1], "k", lw=.5)
    x.set_aspect("equal"); x.set_xlim(-180, 180); x.set_ylim(-90, 90)
f.suptitle(f"Foci combined by the energy of their gradient, 40 km above the CMB, {len(grp)} foci (grey: fewer than 3 foci)"); f.tight_layout(rect=(0, 0, 1, .98)); f.savefig(f"{F}/12_energy_of_foci.png", dpi=140); np.savez(f"{F}/energy_foci.npz", signal=a, control=b, S=S, N=N, foci=np.array([" ".join(m) for m in grp]), lat=c[:, 0], lon=c[:, 1])
