#!/usr/bin/env python
"""g and the damped step g / (diag H + lambda), with their signs, on the globes of 11_globes.png (asked by N. Fuji, 1 Jan 2027).
  python plotStep.py OUT [SIGNAL NOISE]   -> OUT/figures_waveform_SIGNAL/13_gradient_and_step.png (precursors) and 13b_..._noise.png (control, same colour scales)
40 km above the CMB, every point of the 0.1 degree grid (no smoothing, no square); diag H (1 degree grid) interpolated; lambda = 0.1 of its median over the sampled cells.
Only diag H: the neighbours of a point (strong off-diagonal terms) are not removed, so relative amplitudes only, each row over its own 99 % value."""
import glob, os, sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
O = sys.argv[1]; SG, NG = sys.argv[2:4] if len(sys.argv) > 3 else ("g_ell", "n_ell")
D = np.pi / 180; HERE = os.path.dirname(os.path.abspath(__file__)); F = f"{O}/figures_waveform_{SG}"; r = 1; NP = 1100
v3 = lambda la, lo: np.stack([np.cos(la * D) * np.cos(lo * D), np.cos(la * D) * np.sin(lo * D), np.sin(la * D)], -1)
coast, s = [], []
for l in open(HERE + "/coast.txt"):
    if l[0] in ">#": coast.append(np.array(s)) if len(s) > 1 else None; s = []
    else: s.append([float(v) for v in l.split()[:2]])
p = np.fromfile(f"{O}/{SG}/fine.bin", np.float32).reshape(-1, 2); c = np.loadtxt(f"{O}/{SG}/coarse.csv", delimiter=","); n, nc = len(p), len(c)
ev = sorted(os.path.basename(x)[2:-4] for x in glob.glob(f"{O}/{SG}/g_*.bin")); print(len(ev), "earthquakes", n, "points")
def total(G):
    g, h = np.zeros(n), np.zeros((nc, 4))
    for e in ev: g += np.memmap(f"{O}/{G}/g_{e}.bin", np.float32, "r", shape=(n, 4, 2), order="F")[:, r, 0]; h += np.fromfile(f"{O}/{G}/h_{e}.bin", np.float32).reshape(nc, 4, order="F")
    return g, h
X = v3(p[:, 0].astype(float), p[:, 1].astype(float)); tf, tc = cKDTree(X), cKDTree(v3(c[:, 0], c[:, 1])); d, i = tc.query(X, 6, workers=-1); w = np.exp(-(d / (.6 * D)) ** 2); w /= w.sum(1)[:, None]
R = {}
for G in (SG, NG):
    g, h = total(G); hm = h.mean(1); seen = (hm > 1e-3 * np.percentile(hm, 99))[i[:, 0]]; lam = .1 * np.median(h[hm > 1e-3 * np.percentile(hm, 99), r]); dm = g / ((h[i, r] * w).sum(1) + lam); R[G] = [np.where(seen, x, np.nan) for x in (g, dm)]
    print(G, "rms g %.3e, rms step %.3e, lambda over median of diag H 0.1, sampled points %d" % (np.sqrt(np.nanmean(R[G][0] ** 2)), np.sqrt(np.nanmean(R[G][1] ** 2)), seen.sum()))
M = [np.nanpercentile(np.abs(x), 99) for x in R[SG]]; print("99 % values, precursors:", M, " noise:", [np.nanpercentile(np.abs(x), 99) for x in R[NG]])
view = ((-22, 137, "Australia"), (-18, -80, "Andes"), (55, 60, "Eurasia"), (45, -60, "North Atlantic")); ZO = (-26., -83., 3.)
a = (np.arange(NP) + .5) / NP * 2 - 1; gx, gy = np.meshgrid(a, a); q2 = gx ** 2 + gy ** 2; on = q2 < 1
for G, name, title in ((SG, "13_gradient_and_step", "data difference = precursors, 20 to 7 s before PKIKP"), (NG, "13b_gradient_and_step_noise", "CONTROL: data difference = noise, 36.5 to 23.5 s before PKIKP; colour scales of the precursor figure")):
    f, ax = plt.subplots(2, 5, figsize=(25, 10.6), gridspec_kw=dict(wspace=.06, hspace=.12))
    for j, (la, lo, nm) in enumerate(view):
        C = v3(np.float64(la), np.float64(lo)); E = np.array([-np.sin(lo * D), np.cos(lo * D), 0]); N = np.cross(C, E); P = gx[on][:, None] * E + gy[on][:, None] * N + np.sqrt(1 - q2[on])[:, None] * C; k = tf.query(P, workers=-1)[1]
        for b in (0, 1):
            im = np.full((NP, NP), np.nan); im[on] = R[G][b][k] / M[b]; A = ax[b, j]; t = np.linspace(0, 2 * np.pi, 361); A.fill(np.cos(t), np.sin(t), color="0.8", zorder=0); A.plot(np.cos(t), np.sin(t), "k", lw=.8)
            A.imshow(im, extent=(-1, 1, -1, 1), origin="lower", cmap="RdBu_r", vmin=-1, vmax=1, interpolation="nearest", zorder=1); A.set_title(f"{nm}: {['g', 'g / (diag H + λ)'][b]}", fontsize=13); A.set_aspect("equal"); A.axis("off"); A.set_xlim(-1.01, 1.01); A.set_ylim(-1.01, 1.01)
            for s in coast: V = v3(s[:, 1], s[:, 0]); z = V @ C; A.plot(np.where(z > 0, V @ E, np.nan), V @ N, "k", lw=.5, zorder=3)
    la, lo, m = ZO; cl = np.cos(la * D); y = np.linspace(la - m, la + m, 500); x = np.linspace(lo - m / cl, lo + m / cl, 500); xx, yy = np.meshgrid(x, y); k = tf.query(v3(yy.ravel(), xx.ravel()), workers=-1)[1]
    for b in (0, 1):
        A = ax[b, 4]; im = A.imshow((R[G][b][k] / M[b]).reshape(500, 500), extent=(x[0], x[-1], y[0], y[-1]), origin="lower", aspect=1 / cl, cmap="RdBu_r", vmin=-1, vmax=1, interpolation="nearest"); A.set_title(f"enlarged, 6° x 6°: {['g', 'g / (diag H + λ)'][b]}", fontsize=13); plt.colorbar(im, ax=A, shrink=.8, label="over the 99 % value of the precursors")
    f.suptitle(f"Gradient and damped step of δlnVp, 40 km above the CMB, {len(ev)} earthquakes; {title} (grey: not sampled)", fontsize=15, y=.95); f.savefig(f"{F}/{name}.png", dpi=170, bbox_inches="tight"); plt.close(f); print(name, "done")
