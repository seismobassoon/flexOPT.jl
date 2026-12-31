#!/usr/bin/env python
"""Do earthquakes of different foci agree on the same places? (Claude, 31 Dec 2026)   python betweenEvents.py OUT [SIGNAL NOISE]
Each earthquake gives one gradient (foci within 1.5 deg of each other are first added together); ratio of (sum over earthquakes)^2 to the sum of the squares in circles
of 2.5 deg, 1 without agreement, only where at least 2 earthquakes count (effective number >= 2). A structure at the CMB seen by crossing paths would give more than the noise does."""
import sys, os, glob, csv, numpy as np
from scipy.spatial import cKDTree
O = sys.argv[1]; SG, NG = sys.argv[2:4] if len(sys.argv) > 3 else ("gradient_coherence", "gradient_noise"); D = np.pi / 180
p = np.fromfile(f"{O}/{SG}/fine.bin", np.float32).reshape(-1, 2); c = np.loadtxt(f"{O}/{SG}/coarse.csv", delimiter=","); n, nc = len(p), len(c); lat = np.round(c[:, 0], 3); i0 = np.searchsorted(lat, np.unique(lat)); cnt = np.diff(np.append(i0, nc))
k = np.clip(np.floor(p[:, 0] + 90).astype(int), 0, 179); cell = i0[k] + np.clip(np.floor((p[:, 1] + 180) / 360 * cnt[k]).astype(int), 0, cnt[k] - 1); X = np.stack([np.cos(c[:, 0] * D) * np.cos(c[:, 1] * D), np.cos(c[:, 0] * D) * np.sin(c[:, 1] * D), np.sin(c[:, 0] * D)], 1); nb = cKDTree(X).query_ball_point(X, 2.5 * D); sm = lambda v: np.array([v[j].sum() for j in nb])
E = sorted(os.path.basename(x)[2:-4] for x in glob.glob(f"{O}/{SG}/g_*.bin")); foc = {}
for y in sorted({os.path.dirname(os.path.dirname(os.path.realpath(f"{O}/{SG}/g_{e}.bin"))) for e in E}): foc.update({r["id"]: (float(r["lat"]), float(r["lon"])) for r in csv.DictReader(open(f"{y}/moment_tensors.csv"))})
grp = []
for e in E:
    v = foc[e]; g = next((g for g in grp if np.hypot(v[0] - foc[g[0]][0], (v[1] - foc[g[0]][1]) * np.cos(v[0] * D)) < 1.5), None)
    g.append(e) if g else grp.append([e])
print(len(E), "earthquakes,", len(grp), "different foci"); r = 1; out = {}
for G in (SG, NG):
    s = np.zeros(n); q = np.zeros(n); P = np.zeros((len(grp), nc)); inc = np.zeros(nc)
    for i, m in enumerate(grp):
        a = np.zeros(n)
        for e in m: x = np.memmap(f"{O}/{G}/g_{e}.bin", np.float32, "r", shape=(n, 4, 2), order="F"); a += x[:, r, 0]; inc += np.bincount(cell, np.asarray(x[:, r, 1], float), nc)
        s += a; q += a ** 2; P[i] = sm(np.bincount(cell, a ** 2, nc))
    T = P.sum(0); neff = T ** 2 / np.maximum((P ** 2).sum(0), 1e-300); I = sm(inc); ok = (neff >= 2) & (I > 1e-3 * np.percentile(I, 99)); out[G] = (sm(np.bincount(cell, s ** 2, nc)) / np.maximum(T, 1e-300), ok, neff)
    v = out[G][0][ok]; print(G, f"40 km: {ok.sum()} cells with >= 2 effective foci; ratio mean {v.mean():.3f}, median {np.median(v):.3f}, 95 % {np.percentile(v, 95):.2f}, 99 % {np.percentile(v, 99):.2f}, largest {v.max():.2f}")
v, ok, ne = out[SG]; t = np.percentile(out[NG][0][out[NG][1]], 99); print(f"cells above the 99 % level of the noise ({t:.2f}): {100 * (v[ok] > t).mean():.1f} % (1 % expected)")
for j in np.argsort(np.where(ok, v, 0))[::-1][:400:40]: print(f"  {c[j, 0]:.0f} N {c[j, 1]:.0f} E  ratio {v[j]:.2f}, effective foci {ne[j]:.1f}, noise there {out[NG][0][j]:.2f}")
