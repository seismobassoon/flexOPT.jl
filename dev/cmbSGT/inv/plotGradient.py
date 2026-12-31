#!/usr/bin/env python
"""Figures of the waveform inversion of precursors (Claude, 31 Dec 2026; asked by N. Fuji).
  python plotGradient.py OUT howto | map        reads OUT/howto (figures.jl) or OUT/gradient (gradient.jl), writes OUT/figures_waveform/"""
import glob, os, sys, csv
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
O, what = sys.argv[1:3]; F = f"{O}/figures_waveform"; F += "" if len(sys.argv) < 4 else "_" + sys.argv[3]; os.makedirs(F, exist_ok=True); sub = sys.argv[3] if len(sys.argv) > 3 else "howto"; H = f"{O}/{sub}"; HERE = os.path.dirname(os.path.abspath(__file__))
rd = lambda n, *s: np.fromfile(f"{H}/{n}.bin", np.float32).reshape(s, order="F")
def coast(ax):
    s = []
    for l in open(HERE + "/coast.txt"):
        if l[0] in ">#":
            if len(s) > 1: z = np.array(s); z[:, 0] = (z[:, 0] + 180) % 360 - 180; z = np.insert(z, np.where(np.abs(np.diff(z[:, 0])) > 90)[0] + 1, np.nan, axis=0); ax.plot(z[:, 0], z[:, 1], "k-", lw=.5)
            s = []
        else: s.append([float(v) for v in l.split()[:2]])
def sym(ax, x, y, v, q=99.5, **k): m = np.percentile(np.abs(v), q) or 1; return ax.pcolormesh(x, y, v, cmap="RdBu_r", vmin=-m, vmax=m, shading="nearest", rasterized=True, **k)
if what == "howto":
    i = np.loadtxt(f"{H}/info.csv", delimiter=","); D = i[0]; nr, nx, npx, npy, npa, nt, nst = i[2:9].astype(int); rs, xs, xp, yp, pa, Tg = (rd(n, -1) for n in ("rs", "xs", "xp", "yp", "pa", "Tg")); h = rs - 3480; tm = [-16, -12, -8, -4, 0, 4]
    sec, plan = rd("section", nr, nx, 6), rd("plan", npx, npy, 6)
    f, a = plt.subplots(6, 1, figsize=(12, 13), sharex=True)
    for k in range(6):
        sym(a[k], xs, h, sec[:, :, k]); a[k].plot(0, 1000, "k*", ms=12, clip_on=False); a[k].plot(D, 1000, "k^", ms=9, clip_on=False); a[k].set_ylabel("km above CMB"); a[k].set_title(f"{abs(tm[k])} s before the PKIKP peak" if tm[k] < 0 else "PKIKP peak" if tm[k] == 0 else f"{tm[k]} s after the PKIKP peak", fontsize=10)
    a[-1].set_xlabel("distance from the source along the great circle (deg); star: source side, triangle: station side"); f.suptitle(f"Waveform kernel of dVp/Vp, 0.5-1 Hz, distance {D:.0f} deg (each panel has its own colour scale)"); f.tight_layout(); f.savefig(f"{F}/1_kernel_snapshots_section.png", dpi=140); plt.close(f)
    f, a = plt.subplots(6, 2, figsize=(11, 17)); side = [xp < D / 2, xp >= D / 2]
    for k in range(6):
        for s in (0, 1): sym(a[k, s], xp[side[s]], yp, plan[side[s], :, k].T); a[k, s].plot([0, D][s], 0, ["k*", "k^"][s], ms=10); a[k, s].set_aspect("equal"); a[k, s].set_title(f"{['source', 'station'][s]} side, {tm[k]:+d} s from the PKIKP peak", fontsize=9)
    f.suptitle(f"Same kernel in map view, {i[12] - 3480:.0f} km above the CMB (degrees along and across the path)"); f.tight_layout(rect=(0, 0, 1, .985)); f.savefig(f"{F}/2_kernel_snapshots_map.png", dpi=140); plt.close(f)
    tr = rd("trace", 601, 4); g = rd("gsec", nr, nx, 2); f, a = plt.subplots(4, 1, figsize=(12, 12)); w = (tr[:, 0] > -30) & (tr[:, 0] < 15); t = tr[w, 0]
    a[0].plot(t, tr[w, 1], "k", lw=.9, label="observed"); a[0].plot(t, tr[w, 2], "r", lw=.9, label="1-D synthetic (mean wavelet of similar stations)"); a[0].plot(t, tr[w, 3], "b", lw=.7, alpha=.7, label="residual"); a[0].axvspan(-20, -3.5, color="orange", alpha=.2); a[0].axvspan(-3, 8, color="green", alpha=.12); a[0].legend(fontsize=8); a[0].set_xlabel("time from the PKIKP peak (s)"); a[0].set_title("One 2010 trace. Orange: precursor window, data difference = observed. Green: phase window, data difference = observed - synthetic", fontsize=10)
    p = tr[w, 1]; m = np.abs(p[(t > -20) & (t < -3.5)]).max(); a[1].plot(t, p, "k", lw=.9); a[1].set_xlim(-30, -2); a[1].set_ylim(-1.3 * m, 1.3 * m); a[1].set_title("Precursor window enlarged", fontsize=10); a[1].set_xlabel("time from the PKIKP peak (s)")
    for k, n in enumerate(("Gradient from the precursor of this trace", "Gradient from the PKIKP residual of this trace")): sym(a[2 + k], xs, h, g[:, :, k]); a[2 + k].set_title(n, fontsize=10); a[2 + k].set_ylabel("km above CMB"); a[2 + k].set_xlabel("distance along the great circle (deg)")
    f.tight_layout(); f.savefig(f"{F}/3_precursor_and_phase_residual.png", dpi=140); plt.close(f)
    gt = rd("grad_traces", nt, 2); f, a = plt.subplots(2, 3, figsize=(14, 8.5)); dt = Tg[1] - Tg[0]
    a[0, 0].plot(Tg, gt[:, 0], "k"); a[0, 0].set_title("Precursor of a known point scatterer (synthetic)")
    a[0, 1].plot(Tg, gt[:, 0], "r", label="J at the scatterer"); a[0, 1].plot(Tg, gt[:, 1] , "b", label="J 1.2 deg away"); a[0, 1].legend(fontsize=8); a[0, 1].set_title("Partial derivatives J(x, t)")
    a[0, 2].plot(Tg, np.cumsum(gt[:, 0] ** 2) * dt, "r", label="at the scatterer"); a[0, 2].plot(Tg, np.cumsum(gt[:, 0] * gt[:, 1]) * dt, "b", label="1.2 deg away"); a[0, 2].legend(fontsize=8); a[0, 2].set_title("Running integral of J x data difference -> g(x)")
    for x in a[0]: x.set_xlabel("time from the PKIKP peak (s)")
    for k, (n, l) in enumerate((("grad_1", "1 station"), ("grad_10", "10 stations"), ("grad_all", f"{nst} stations"))): sym(a[1, k], pa, pa, rd(n, npa, npa).T, q=100); a[1, k].plot(0, 0, "k+", ms=12); a[1, k].set_aspect("equal"); a[1, k].set_title(f"g summed over {l}"); a[1, k].set_xlabel("deg along the path"); a[1, k].set_ylabel("deg across")
    f.suptitle("From correlation to gradient: scatterer at the cross, real 2010 stations"); f.tight_layout(); f.savefig(f"{F}/4_correlation_to_gradient.png", dpi=140); plt.close(f)
    f, a = plt.subplots(1, 3, figsize=(16, 5.2)); q = sym(a[0], pa, pa, rd("Hpatch1", npa, npa), q=100); plt.colorbar(q, ax=a[0]); a[0].set_title("Contribution of one trace: J^T J"); q = sym(a[1], pa, pa, rd("Hpatch", npa, npa), q=100); a[1].set_title(f"H after {nst} traces"); plt.colorbar(q, ax=a[1])
    for x in a[:2]: x.set_aspect("equal"); x.set_xlabel("position on a line (deg)"); x.set_ylabel("position on a line (deg)")
    gb = lambda n: n * (n + 1) / 2 * 4 / 1e9; fine = int(4 * np.pi * (180 / np.pi) ** 2 / .01)
    a[2].axis("off"); a[2].text(0, .98, "\n".join(["For each trace i:", "   J_i computed from the SGTs, used, then dropped", "   g += J_i^T w_i dd_i      H += J_i^T w_i J_i", "", "Stored: g and the upper triangle of H (Float32)", f"   3 deg cells, 1 layer    4 584 unknowns      {gb(4584):.2f} GB", f"   3 deg cells, 3 layers  13 752 unknowns      {gb(13752):.1f} GB", f"   6 km patch 5 x 5 deg   2 601 unknowns      {gb(2601):.3f} GB", f"   6 km global, 1 radius  {fine/1e6:.1f} M unknowns   {gb(fine)/1e3:.0f} TB: not possible,", "                          only g and diag(H) are kept", "", "Update every K traces:", "   dm = (H + lambda C^-1)^-1 g   (Cholesky)", "   fine global grid: dm = g / (diag H + lambda)"]), va="top", family="monospace", fontsize=9)
    f.tight_layout(); f.savefig(f"{F}/5_how_H_is_stored.png", dpi=140); print("howto figures done")
else:
    G = f"{O}/{sys.argv[3] if len(sys.argv) > 3 else 'gradient'}"; p = np.fromfile(f"{G}/fine.bin", np.float32).reshape(-1, 2); c = np.loadtxt(f"{G}/coarse.csv", delimiter=","); n, nc = len(p), len(c); fs = sorted(glob.glob(f"{G}/g_*.bin")); g = np.zeros((n, 4, 2), np.float64); h = np.zeros((nc, 4)); LOG = open(F.replace("figures", "SUMMARY") + ".txt", "w")
    def say(*a): print(*a); print(*a, file=LOG)
    for x in fs: g += np.fromfile(x, np.float32).reshape(n, 4, 2, order="F"); h += np.fromfile(os.path.join(os.path.dirname(x), "h_" + os.path.basename(x)[2:]), np.float32).reshape(nc, 4, order="F")
    lat = np.round(c[:, 0], 3); ul = np.unique(lat); i0 = np.searchsorted(lat, ul); cnt = np.diff(np.append(i0, nc)); k = np.clip(np.floor(p[:, 0] + 90).astype(int), 0, 179); cell = i0[k] + np.clip(np.floor((p[:, 1] + 180) / 360 * cnt[k]).astype(int), 0, cnt[k] - 1)
    P = np.array([[np.bincount(cell, g[:, r, 0] ** 2 if q == 0 else g[:, r, 1], nc) for q in (0, 1)] for r in range(4)]); N = np.bincount(cell, minlength=nc); X = np.stack([np.cos(np.radians(c[:, 0])) * np.cos(np.radians(c[:, 1])), np.cos(np.radians(c[:, 0])) * np.sin(np.radians(c[:, 1])), np.sin(np.radians(c[:, 0]))], 1)
    from scipy.spatial import cKDTree
    nb = cKDTree(X).query_ball_point(X, 2 * np.sin(np.radians(2.5) / 2)); sm = lambda v: np.array([v[j].sum() for j in nb]); say(len(fs), "events; grid 0.1 deg (6 km), radii 12, 40, 90 and 160 km above the CMB; ratio in circles of 2.5 deg radius")
    f, a = plt.subplots(4, 1, figsize=(9, 18)); hm = h.mean(1); seen = hm > 1e-3 * np.percentile(hm, 99); best = None
    for r in range(4):
        R = sm(P[r, 0]) / np.maximum(sm(P[r, 1]), 1e-300); v = np.where(seen, R, np.nan); q = a[r].scatter(c[:, 1], c[:, 0], c=np.log10(v), s=5, marker="s", cmap="RdBu_r", vmin=-.5, vmax=.5, linewidths=0); a[r].set_facecolor("0.85"); coast(a[r]); a[r].set_xlim(-180, 180); a[r].set_ylim(-90, 90); plt.colorbar(q, ax=a[r], shrink=.8, label="log10 (stack / incoherent sum); 0: no agreement"); a[r].set_title(f"Agreement between traces in the precursor gradient, {[12, 40, 90, 160][r]} km above the CMB (grey: not sampled)", fontsize=10)
        say(f"{[12, 40, 90, 160][r]} km: {seen.sum()} of {nc} cells of 1 deg sampled; ratio stack/incoherent (1 without agreement): median {np.nanmedian(v):.2f}, 5-95 % {np.nanpercentile(v, 5):.2f}-{np.nanpercentile(v, 95):.2f}")
        if r == 1: w = np.where(seen & (hm > np.percentile(hm[seen], 50)), R, 0); best = int(np.argmax(w))
    zs = g[:, :, 0] / np.sqrt(np.maximum(g[:, :, 1], 1e-300)); sp = seen[cell]
    for r in range(4): say(f"{[12, 40, 90, 160][r]} km: g over its incoherent size: std {zs[sp, r].std():.3f} (1 without agreement), share above 3: {100 * (np.abs(zs[sp, r]) > 3).mean():.3f} % (0.27 % expected), largest {np.abs(zs[sp, r]).max():.1f}")
    f.tight_layout(); f.savefig(f"{F}/6_gradient_map.png", dpi=150); plt.close(f); la, lo = c[best]; say(f"enlarged region: {la:.0f} N {lo:.0f} E")
    V = (6.07 ** 2) * 50.0; j = np.where((np.abs(p[:, 0] - la) < 4) & (np.abs((p[:, 1] - lo + 180) % 360 - 180) * np.cos(np.radians(la)) < 4))[0]; xj = np.radians(p[j]); d4, i4 = cKDTree(X).query(np.stack([np.cos(xj[:, 0]) * np.cos(xj[:, 1]), np.cos(xj[:, 0]) * np.sin(xj[:, 1]), np.sin(xj[:, 0])], 1), 6); w4 = np.exp(-(d4 / np.radians(.6)) ** 2); hh = (h[i4] * w4[:, :, None]).sum(1) / w4.sum(1)[:, None]; f, a = plt.subplots(2, 4, figsize=(18, 9))
    for q in (0, 1):
        dm = 100 * g[j][:, :, 0] * V / (hh * V * V + .1 * np.median(hh) * V * V) if q == 0 else zs[j]; m = np.percentile(np.abs(dm), 99) if q == 0 else 5
        for r in range(4): s = a[q, r].scatter(p[j, 1], p[j, 0], c=dm[:, r], s=4, marker="s", cmap="RdBu_r", vmin=-m, vmax=m, linewidths=0); a[q, r].set_title(f"{['damped step', 'g over its incoherent size'][q]}, {[12, 40, 90, 160][r]} km", fontsize=9); plt.colorbar(s, ax=a[q, r])
    f.suptitle("Damped step dm = g / (diag H + lambda), relative amplitudes only (diagonal of H, 6 km cells)"); f.tight_layout(); f.savefig(f"{F}/7_gradient_zoom.png", dpi=140); say("done")
