"""Precursor gradient against its noise control, and two earthquakes with the same focus.
   python plotControl.py OUT [SIGNAL] [NOISE] [EVENT_A] [EVENT_B]    -> figures_waveform_SIGNAL/8_*.png and 9_*.png, SUMMARY_control.txt"""
import sys, glob, os, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
O = sys.argv[1]; a = sys.argv[2:]; SG, NG, EA, EB = [a[i] if len(a) > i else d for i, d in enumerate(("gradient_coherence", "gradient_noise", "20100304T223926", "20100712T001121"))]
F = f"{O}/figures_waveform_{SG}"; os.makedirs(F, exist_ok=True); r = 1; PH = "PKIKP" in SG; LOG = open(f"{O}/SUMMARY_control{'_PKIKP' if PH else ''}.txt", "w")                     # EVENT_A not in the set: no figure 9
def say(*x): print(*x); print(*x, file=LOG)
p = np.fromfile(f"{O}/{SG}/fine.bin", np.float32).reshape(-1, 2); c = np.loadtxt(f"{O}/{SG}/coarse.csv", delimiter=","); n, nc = len(p), len(c)
lat = np.round(c[:, 0], 3); i0 = np.searchsorted(lat, np.unique(lat)); cnt = np.diff(np.append(i0, nc))
def cellOf(la, lo): k = np.clip(np.floor(la + 90).astype(int), 0, 179); return i0[k] + np.clip(np.floor((lo + 180) / 360 * cnt[k]).astype(int), 0, cnt[k] - 1)
xyz = lambda la, lo: np.stack([np.cos(np.radians(la)) * np.cos(np.radians(lo)), np.cos(np.radians(la)) * np.sin(np.radians(lo)), np.sin(np.radians(la))], 1)
X = xyz(c[:, 0], c[:, 1]); nb = cKDTree(X).query_ball_point(X, 2 * np.sin(np.radians(2.5) / 2)); cell = cellOf(p[:, 0], p[:, 1])
sm = lambda v: np.array([v[j].sum() for j in nb]); LO, LA = np.meshgrid(np.arange(-179.75, 180, .5), np.arange(-89.75, 90, .5)); pix = cellOf(LA.ravel(), LO.ravel()).reshape(LA.shape)
def ev(G, e): m = np.memmap(f"{O}/{G}/g_{e}.bin", np.float32, "r", shape=(n, 4, 2), order="F"); return np.array(m[:, r, 0], float), np.array(m[:, r, 1], float)
def coastline(ax):
    s = [[]]
    for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "coast.txt")):
        if l[0] in ">#": s.append([])
        else: q = [float(v) for v in l.split()[:2]]; s[-1].append((q[0] - 360 if q[0] > 180 else q[0], q[1]))
    for q in s:
        q = np.array(q)
        if len(q) > 1: b = np.abs(np.diff(q[:, 0])) > 90; q = np.insert(q, np.where(b)[0] + 1, np.nan, 0); ax.plot(q[:, 0], q[:, 1], "k", lw=.5)
E = sorted(os.path.basename(x)[2:-4] for x in glob.glob(f"{O}/{SG}/g_*.bin")); f, ax = plt.subplots(3, 1, figsize=(10, 15)); keep = {}
h = sum(np.fromfile(f"{O}/{SG}/h_{e}.bin", np.float32).reshape(nc, 4, order="F") for e in E).mean(1); seen = h > 1e-3 * np.percentile(h, 99)
for k, G in enumerate((SG, NG)):
    s = np.zeros(n); q = np.zeros(n); D = []
    for e in E:
        u, v = ev(G, e); s += u; q += v; keep[G, e] = (u, v) if e in (EA, EB, "20100523T224652") else None; ok = v > 1e-3 * np.percentile(v, 99); z = u[ok] / np.sqrt(v[ok]); D.append((e, z.std(), 100 * (abs(z) > 3).mean()))
    z = s / np.sqrt(np.maximum(q, 1e-300)); w = seen[cell]; R = sm(np.bincount(cell, s ** 2, nc)) / np.maximum(sm(np.bincount(cell, q, nc)), 1e-300); R[~seen] = np.nan; keep[G] = R, D
    say((["PKIKP residual", "residuals exchanged between stations"] if PH else ["precursor window", "noise window (36.5 to 20 s before PKIKP)"])[k], f"40 km: std of g over incoherent size {z[w].std():.3f}, share above 3 {100 * (abs(z[w]) > 3).mean():.3f} %, ratio in 2.5 deg circles median {np.nanmedian(R):.2f}, 95 % {np.nanpercentile(R, 95):.2f}, 99 % {np.nanpercentile(R, 99):.2f}")
    im = ax[k].pcolormesh(LO, LA, np.log10(R)[pix], cmap="RdBu_r", vmin=-.7, vmax=.7, rasterized=True); plt.colorbar(im, ax=ax[k], shrink=.8, label="log10 (stack / incoherent sum)"); ax[k].set_title((["Data difference = PKIKP observed - synthetic (relative to neighbouring stations)", "Control: residuals exchanged between stations"] if PH else ["Data difference = precursor (20 s to " + ("3.5" if SG in ("gradient_coherence", "gradient_coherence_clean") else "7") + " s before PKIKP)", "Control: data difference = noise before the precursors"])[k])
for x, y, z in ((a, b, 0) for a, b in zip(keep[SG][1], keep[NG][1])): say(x[0], f"data: std {x[1]:.3f}, above 3: {x[2]:.2f} %   control: std {y[1]:.3f}, above 3: {y[2]:.2f} %")
np.savez(f"{F}/control_ratio.npz", pix=pix, signal=keep[SG][0], control=keep[NG][0]); t = np.nanpercentile(keep[NG][0], 99); T = np.where(keep[SG][0] > t, keep[SG][0], np.nan); say(f"cells of 1 deg above the 99 % level of the control ({t:.2f}): {(keep[SG][0] > t).sum()} of {seen.sum()} ({100 * (keep[SG][0] > t).sum() / seen.sum():.1f} %, 1 % expected)")
im = ax[2].pcolormesh(LO, LA, np.where(seen, 0., np.nan)[pix], cmap="Greys", vmin=-1, vmax=6, rasterized=True); im = ax[2].pcolormesh(LO, LA, np.log10(T)[pix], cmap="Reds", vmin=0, vmax=1, rasterized=True); plt.colorbar(im, ax=ax[2], shrink=.8, label="log10 (stack / incoherent sum)"); ax[2].set_title(("PKIKP residual: " if PH else "Precursor: ") + "agreement above the 99 % level of the control (grey: sampled)")
for x in ax: x.set_xlim(-180, 180); x.set_ylim(-90, 90); x.set_aspect("equal"); coastline(x)
f.suptitle("Agreement between traces, " + ("PKIKP residual" if PH else "precursor") + f" gradient of {len(E)} earthquakes, 40 km above the CMB"); f.tight_layout(rect=(0, 0, 1, .985)); f.savefig(f"{F}/8_gradient_and_control.png", dpi=150); plt.close(f)
if not {EA, EB, "20100523T224652"} <= set(E): say("done"); sys.exit()
f, ax = plt.subplots(2, 3, figsize=(16, 10.5)); B = ((-23, 137, "station side"), (-22, -78, "source side"))
def cc(P, Q, m): s = m & (P[1] > 1e-2 * P[1][m].max()) & (Q[1] > 1e-2 * Q[1][m].max()); x, y = P[0][s] / np.sqrt(P[1][s]), Q[0][s] / np.sqrt(Q[1][s]); return (x @ y) / np.sqrt((x @ x) * (y @ y))
for i, (la, lo, nm) in enumerate(B):
    m = (np.abs(p[:, 0] - la) < 14) & (np.abs(p[:, 1] - lo) < 14); j = (np.abs(p[:, 0] - la) < 2.5) & (np.abs(p[:, 1] - lo) < 2.7)
    for k, (G, e) in enumerate(((SG, EA), (SG, EB), (SG, "20100523T224652"))):
        u, v = keep[G, e]; im = ax[i, k].scatter(p[j, 1], p[j, 0], c=u[j] / np.sqrt(np.maximum(v[j], 1e-300)), s=26, marker="s", cmap="RdBu_r", vmin=-5, vmax=5, linewidths=0); ax[i, k].set_title(f"{e}, {nm}", fontsize=10); plt.colorbar(im, ax=ax[i, k], shrink=.8)
    for G, t in ((SG, "data"), (NG, "control")): say(f"{nm}, {t}: correlation of g between {EA} and {EB} (same focus) {cc(keep[G, EA], keep[G, EB], m):+.2f}; between {EA} and 20100523T224652 {cc(keep[G, EA], keep[G, '20100523T224652'], m):+.2f}")
f.suptitle("g over its incoherent size, 40 km above the CMB: two earthquakes with the same focus (left, centre) and one 10 deg away (right)"); f.tight_layout(); f.savefig(f"{F}/9_same_focus.png", dpi=140); say("done")
