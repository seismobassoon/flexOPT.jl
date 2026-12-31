#!/usr/bin/env python
"""Scattering strength of the lowermost mantle from PKP precursor power (Claude, 31 Dec 2026; asked by N. Fuji).
  python invert.py OUT [--synthetic-only]
Power of trace i in time bin b, over its PKIKP energy:  d_ib = n_i + sum_c m_c K_c,ib   (n_i: noise level, eliminated; m_c >= 0: strength of cell c)
m = m0 (one value per layer, fitted first) + dm;  (H + lam C^-1) dm = g with H = sum J^T W J, g = sum J^T W r, trace by trace, Cholesky; C: correlation of neighbouring cells.
lam: smallest misfit on 20 % of the traces kept aside. Resolution of a cell = part of its prior variance removed by the data, 1 - lam (H + lam C^-1)^-1; cells below 0.3 are masked.
"""
import csv, os, sys, time
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize, nnls
O = sys.argv[1]; synth_only = "--synthetic-only" in sys.argv; F = os.path.join(O, "figures"); os.makedirs(F, exist_ok=True); log = open(os.path.join(O, "SUMMARY.txt"), "w")
def say(*a): print(*a, flush=True); print(*a, file=log, flush=True)
tr = list(csv.DictReader(open(f"{O}/data/traces.csv"))); d47 = np.load(f"{O}/data/power.npy"); pulse = np.load(f"{O}/data/pulse.npy"); T = np.load(f"{O}/data/times.npy")
cells = np.loadtxt(f"{O}/cells.csv", delimiter=","); nc = len(cells); nu = 3 * nc; TW = np.arange(-46, 7); LAY = ["0-200 km", "200-600 km", "600-1000 km"]
bins = [np.arange(a, a + 3) for a in range(-32, -7, 3)]; nb = len(bins); tb = np.array([b.mean() for b in bins])
x = lambda k: np.array([float(r[k]) for r in tr]); dist, n, noise = x("dist"), x("n"), x("noise"); evs = sorted({r["event"] for r in tr})
names = np.array([r["event"] for r in tr]); say("SUMMARY,", time.strftime("%d %b %Y %H:%M"), "-", len(tr), "station boxes,", int(n.sum()), "traces,", len(evs), "events")
iT = {t: i for i, t in enumerate(T)}; iW = {t: i for i, t in enumerate(TW)}
G = np.zeros((len(tr) * nb, nu), np.float32); D = np.full((len(tr), nb), np.nan)
for ie, e in enumerate(evs):
    j = np.where(names == e)[0]; K = np.memmap(f"{O}/K_{e}.bin", np.float32, "r", shape=(len(TW), nu, len(j)), order="F")
    A = np.zeros((nb, len(TW)))                                         # time bins x kernel times, with the source pulse of the event
    for b, tt in enumerate(bins):
        for t in tt:
            for lag in range(-3, 11): A[b, iW[t - lag]] += pulse[ie, iT[lag]] / len(tt)
    for a, i in enumerate(j): G[i * nb:(i + 1) * nb] = (A @ np.asarray(K[:, :, a], float)).astype(np.float32)
for b, tt in enumerate(bins): D[:, b] = np.nanmean(d47[:, [iT[t] for t in tt]], axis=1)
ok = np.isfinite(D).all(1) & np.isfinite(G).reshape(len(tr), -1).all(1); pr = G.reshape(len(tr), nb, nu)[:, -4:, :nc].sum((1, 2)).astype(float)
# near a node of the PKIKP radiation the kernel over PKIKP explodes (10 boxes had 98 % of the weight); beyond 139 deg PKPbc enters the PKIKP window
node = pr > 3 * np.array([np.median(pr[ok & (np.abs(dist - q) < 1.5)]) for q in dist]); say("left out: near a PKIKP node", (ok & node).sum(), ", beyond 139 deg", (ok & (dist > 139)).sum()); ok &= ~node & (dist <= 139); say("boxes used:", ok.sum())
# standard deviation: noise, plus the speckle of scattered power (as large as the power itself), over the number of stations
med = np.zeros((len(tr), nb))
for a in range(118, 143): k = (np.abs(dist - a - .5) < 2) & ok; med[(dist >= a) & (dist < a + 1)] = np.maximum(np.median(D[k] - noise[k, None], axis=0), 0)
sig = np.sqrt((noise[:, None] ** 2 + med ** 2) / np.minimum(n, 4)[:, None]) + 1e-5; W0 = 1 / sig ** 2; W0[~ok] = 0; D[~ok] = 0
layer = lambda m: m.reshape(3, nc); rng = np.random.default_rng(1); test = rng.random(len(tr)) < .2
def center(A, w):                                                       # eliminates the noise level of every trace
    s = w.sum(1); s[s == 0] = 1; A = A.reshape(len(tr), nb, -1); return (A - (A * w[:, :, None]).sum(1, keepdims=True) / s[:, None, None]).reshape(len(tr) * nb, -1)
def normal(D, w, m0, use):
    H = np.zeros((nu, nu)); g = np.zeros(nu); r = D.reshape(-1) - G @ m0
    for i0 in range(0, len(tr), 250):
        i = np.arange(i0, min(i0 + 250, len(tr))); i = i[use[i]]
        if not len(i): continue
        q = (i[:, None] * nb + np.arange(nb)).ravel(); ww = w[i]; s = ww.sum(1); s[s == 0] = 1
        J = G[q].reshape(len(i), nb, nu).astype(float); J -= np.einsum("ibk,ib->ik", J, ww)[:, None] / s[:, None, None]
        R = r[q].reshape(len(i), nb); R = R - ((R * ww).sum(1) / s)[:, None]; J = J.reshape(-1, nu) * np.sqrt(ww).reshape(-1, 1); H += J.T @ J; g += J.T @ (R * np.sqrt(ww)).ravel()
    return H, g
def misfit(D, w, m, use):
    r = (D.reshape(-1) - G @ m).reshape(len(tr), nb); s = w.sum(1); s[s == 0] = 1; r = r - ((r * w).sum(1) / s)[:, None]; return (w * r * r)[use].sum() / max(1, (w[use] > 0).sum())
def background(D, w):
    L = np.stack([G[:, l * nc:(l + 1) * nc].sum(1) for l in range(3)], 1).astype(float); A = center(L, w) * np.sqrt(w).reshape(-1, 1); b = center(D.reshape(-1, 1), w)[:, 0] * np.sqrt(w).ravel()
    return nnls(A, b)[0]
def solve(D, w, lams=None, lam=None, bounded=True):
    b = background(D, w); m0 = np.repeat(b, nc); curve = None; ref = np.repeat(np.where(b > 0, b, max(b.max() * .1, 1e-30)), nc)     # unknown: dm / reference strength
    def scaled(use): H, g = normal(D, w, m0, use); return H * ref[:, None] * ref[None], g * ref
    H, g = scaled(np.ones(len(tr), bool)); dg = np.diag(H); act = np.where(dg > dg.max() * 1e-7)[0]; sub = np.ix_(act, act); I = prior_inverse(act); lo = -(m0 / ref)[act]   # cells reached by a kernel
    H, g = H[sub], g[act]; full = lambda y: np.bincount(act, y, nu)
    if lam is None:
        Ht, gt = scaled(~test); Ht, gt = Ht[sub], gt[act]; top = np.median(np.diag(H)[np.diag(H) > np.diag(H).max() * 1e-3]); curve = []
        for f in lams:
            y = np.maximum(cho_solve(cho_factor(Ht + I * top * f), gt), lo); mm = m0 + ref * full(y); curve.append((top * f, misfit(D, w, mm, test), misfit(D, w, mm, ~test), np.linalg.norm(y)))
        lam = min(curve, key=lambda c: c[1])[0]
    c = cho_factor(H + I * lam); y = cho_solve(c, g)
    if bounded:
        q = lambda v: (.5 * v @ (H @ v) - g @ v + .5 * lam * v @ (I @ v), H @ v - g + lam * (I @ v))
        y = minimize(q, np.maximum(y, lo), jac=True, method="L-BFGS-B", bounds=[(a, None) for a in lo], options=dict(maxiter=400)).x
    return dict(m=m0 + ref * full(y), m0=m0, b=b, lam=lam, res=full(1 - lam * np.diag(cho_solve(c, np.eye(len(act))))), curve=curve)
CORR = 6.0                                                              # degrees: neighbouring cells of a layer resemble each other over this distance
X = np.radians((cells[:, 0] + cells[:, 1]) / 2), np.radians((cells[:, 2] + cells[:, 3]) / 2); X = np.stack([np.cos(X[0]) * np.cos(X[1]), np.cos(X[0]) * np.sin(X[1]), np.sin(X[0])], 1)
def prior_inverse(act):                                                 # C = exp(-angle / CORR) inside a layer, none between layers
    c = act % nc; C = np.exp(-np.degrees(2 * np.arcsin(np.clip(np.sqrt(np.maximum(0, .5 - .5 * X[c] @ X[c].T)), 0, 1))) / CORR) * ((act // nc)[:, None] == (act // nc)[None]); return np.linalg.inv(C + 1e-6 * np.eye(len(act)))
coast = []
if os.path.exists(os.path.join(os.path.dirname(os.path.abspath(__file__)), "coast.txt")):
    s = []
    for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "coast.txt")):
        if l[0] in ">#": coast.append(np.array(s)) if len(s) > 1 else None; s = []
        else: s.append([float(v) for v in l.split()[:2]])
def world(ax, v, title, mask=None, cmap="inferno", vmin=None, vmax=None, label=""):
    P = [[(c[2], c[0]), (c[3], c[0]), (c[3], c[1]), (c[2], c[1])] for c in cells]; ax.set_facecolor("0.8"); k = np.ones(nc, bool) if mask is None else mask
    q = PolyCollection([P[i] for i in np.where(k)[0]], array=v[k], cmap=cmap, edgecolors="face", linewidths=.2); q.set_clim(vmin, vmax); ax.add_collection(q)
    for s in coast:
        z = s.copy(); z[:, 0] = (z[:, 0] + 180) % 360 - 180; z = np.insert(z, np.where(np.abs(np.diff(z[:, 0])) > 90)[0] + 1, np.nan, axis=0); ax.plot(z[:, 0], z[:, 1], "w-" if cmap != "RdBu_r" else "k-", lw=.5)
    ax.set_xlim(-180, 180); ax.set_ylim(-90, 90); ax.set_title(title, fontsize=9); ax.set_xticks(range(-180, 181, 60)); ax.set_yticks(range(-90, 91, 30)); ax.tick_params(labelsize=7); plt.colorbar(q, ax=ax, shrink=.75, label=label); return q
def three(vals, titles, fn, **k):
    f, a = plt.subplots(3, 1, figsize=(8, 11.5)); [world(a[i], vals[i], titles[i], **{x: (y[i] if x == "mask" else y) for x, y in k.items()}) for i in range(3)]; f.tight_layout(); f.savefig(f"{F}/{fn}.png", dpi=150); plt.close(f)
w = W0.copy(); LAMS = 10.0 ** np.arange(-3, 3.1, .5)
# 1. how it works: kernel of one box, coverage
i = int(np.argmax(np.where(ok & (np.abs(dist - 139) < 2), G.reshape(len(tr), nb, nu)[:, -4:, :nc].sum((1, 2)) * 0 + n, -1))); r = tr[i]; f, a = plt.subplots(3, 1, figsize=(8, 11.5))
for k, b in enumerate((4, 6, 8)):
    v = G[i * nb + b, :nc].astype(float); v = np.log10(np.maximum(v / max(v.max(), 1e-99), 1e-4)); world(a[k], v, f"Kernel 0-200 km above the CMB, power {-tb[b]:.0f} s before PKIKP (event {r['event']}, {dist[i]:.0f} deg)", vmin=-4, vmax=0, label="log10 of the largest")
    a[k].plot(float(r["evlon"]), float(r["evlat"]), "c*", ms=12, mec="k"); a[k].plot(float(r["stlon"]), float(r["stlat"]), "g^", ms=9, mec="k")
f.tight_layout(); f.savefig(f"{F}/1_kernel_one_station.png", dpi=150); plt.close(f)
Hd = np.zeros(nu); peak = G.reshape(len(tr), nb, nu).max(1); hits = (peak > .1 * peak.max(1, keepdims=True))[ok].sum(0); three(list(np.log10(np.maximum(layer(hits.astype(float)), .5))), [f"Station boxes whose kernel reaches 10 % of its largest value in the cell, {l}" for l in LAY], "2_coverage", vmin=0, label="log10 number")
# 2. synthetic checkerboard with the real geometry, noise and speckle
b0 = background(D, w); bs = np.where(b0 > 0, b0, b0.max() * .3 if b0.max() > 0 else 1.0); lat = (cells[:, 0] + cells[:, 1]) / 2; lon = (cells[:, 2] + cells[:, 3]) / 2; S = 15
chk = np.where((np.floor(lat / S) + np.floor(lon * np.cos(np.radians(np.floor(lat / S) * S + S / 2)) / S)) % 2 == 0, 1.8, .2); mt = np.concatenate([bs[l] * chk for l in range(3)])
pt = np.maximum((G @ mt).reshape(len(tr), nb), 0); Ns = 3 * np.minimum(n, 4)[:, None]; Dt = rng.gamma(Ns, 1 / Ns, pt.shape) * (pt + noise[:, None]); Dt[~ok] = 0; s1 = solve(Dt, w, lams=LAMS)
good = [s1["res"].reshape(3, nc)[l] > .3 for l in range(3)]; rel = s1["m"] / np.repeat(bs, nc)
f, a = plt.subplots(3, 1, figsize=(8, 11.5)); world(a[0], chk, "True pattern (all layers), 15 deg squares", vmin=0, vmax=2, label="over the mean")
for l in (0, 1): world(a[l + 1], layer(rel)[l], f"Recovered, {LAY[l]} (grey: resolution < 0.3)", mask=good[l], vmin=0, vmax=2, label="over the mean")
f.tight_layout(); f.savefig(f"{F}/3_checkerboard.png", dpi=150); plt.close(f)
for l in range(3): k = good[l]; say(f"checkerboard {LAY[l]}: {k.sum()} cells with resolution > 0.3; correlation with the true pattern there {np.corrcoef(layer(rel)[l][k], chk[k])[0, 1] if k.sum() > 5 else float('nan'):.2f}")
if synth_only: sys.exit()
# 3. data, two passes: the second gives less weight to boxes far from the prediction (Huber, 2 sigma)
s2 = solve(D, w, lams=LAMS); R = (D.reshape(-1) - G @ s2["m"]).reshape(len(tr), nb); R = R - ((R * w).sum(1) / np.maximum(w.sum(1), 1e-99))[:, None]; w = w * np.minimum(1, 2 / np.maximum(np.abs(R) * np.sqrt(w), 1e-9)); s2 = solve(D, w, lams=LAMS)
z = np.zeros(nu); al = np.ones(len(tr), bool); say(f"misfit per datum: no scattering {misfit(D, w, z, al):.3f}, one value per layer {misfit(D, w, s2['m0'], al):.3f}, map {misfit(D, w, s2['m'], al):.3f}; on the 20 % kept aside: no scattering {misfit(D, w, z, test):.3f}, one value {misfit(D, w, s2['m0'], test):.3f}, map {min(c[1] for c in s2['curve']):.3f}")
# strength -> rms of dVp/Vp for an exponential medium (a = 8 km) at the typical scattering angle of 40 deg: an order of magnitude only
q = 2 * (2 * np.pi * .75 / 13.7) * np.sin(np.radians(20)); Phi = 8 * np.pi * 8 ** 3 / (1 + (q * 8) ** 2) ** 2; say("mean strength per layer (km^3):", s2["b"], "-> rms dVp/Vp (%) about", 100 * np.sqrt(s2["b"] / Phi))
C = np.array(s2["curve"]); f, a = plt.subplots(1, 2, figsize=(10, 4)); a[0].loglog(C[:, 3], C[:, 2], "o-"); a[0].set_xlabel("size of the model change"); a[0].set_ylabel("misfit, traces used"); a[0].set_title("L-curve"); a[1].semilogx(C[:, 0], C[:, 1], "o-"); a[1].axvline(s2["lam"], c="r"); a[1].set_xlabel("damping"); a[1].set_ylabel("misfit, traces kept aside"); a[1].set_title("Choice of the damping (red)"); f.tight_layout(); f.savefig(f"{F}/4_damping.png", dpi=150); plt.close(f)
three(list(layer(s2["res"])), [f"Resolution (variance removed by the data), {l}" for l in LAY], "5_resolution", vmin=0, vmax=1, label="1: resolved by the data")
good = [layer(s2["res"])[l] > .3 for l in range(3)]; rms = 100 * np.sqrt(np.maximum(s2["m"], 0) / Phi); three(list(layer(rms)), [f"PKP precursors 2010: small-scale dVp/Vp, {l} above the CMB (grey: not sampled)" for l in LAY], "6_map_scattering", mask=good, vmin=0, vmax=np.percentile(rms[np.concatenate(good)], 97) if np.concatenate(good).any() else 1, label="rms dVp/Vp (%), order of magnitude")
f, a = plt.subplots(figsize=(7, 9)); p1 = (G @ s2["m"]).reshape(len(tr), nb); p0 = (G @ s2["m0"]).reshape(len(tr), nb)
for A in range(118, 143, 2):
    k = ok & (dist >= A) & (dist < A + 2)
    if k.sum() < 10: continue
    y = np.mean(np.clip(D[k] - noise[k, None], None, np.percentile(D[k] - noise[k, None], 95, axis=0)), axis=0); c = 150
    for v, s in ((y, "k-"), (p1[k].mean(0), "r-"), (p0[k].mean(0), "b--")): a.plot(tb, A + 1 + v * c, s, lw=1.2)
a.set_xlabel("time before PKIKP (s)"); a.set_ylabel("distance (deg)"); a.set_title("Power over PKIKP energy, mean of 2 deg: data (black), map (red), one value per layer (blue)", fontsize=9); f.tight_layout(); f.savefig(f"{F}/7_data_fit.png", dpi=150)
np.savez_compressed(f"{O}/model.npz", m=s2["m"], m0=s2["m0"], resolution=s2["res"], cells=cells, damping=s2["lam"], curve=C, checkerboard=s1["m"], truth=mt)
for l in range(3): say(f"{LAY[l]}: {good[l].sum()} of {nc} cells sampled (resolution > 0.3)")
say("done")
