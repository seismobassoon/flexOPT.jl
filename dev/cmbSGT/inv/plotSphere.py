#!/usr/bin/env python
"""Kernels and maps in the geometry of the sphere (asked by N. Fuji, 31 Dec 2026): great-circle sections as sectors of the Earth with the rays, maps on globes.
  python plotSphere.py OUT kernel SUBDIR EVENT DIST      snapshots of figures.jl (OUT/SUBDIR) -> OUT/figures_waveform_SUBDIR/{1,2,3b}_*.png
  python plotSphere.py OUT map [gradient_coherence]      control_ratio.npz of plotControl.py -> 11_globes.png"""
import csv, os, sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
O, what = sys.argv[1:3]; HERE = os.path.dirname(os.path.abspath(__file__)); RE, CMB, ICB, D = 6371., 3480., 1221.5, np.pi / 180
v3 = lambda la, lo: np.stack([np.cos(la * D) * np.cos(lo * D), np.cos(la * D) * np.sin(lo * D), np.sin(la * D)], -1)
geoc = lambda la: np.degrees(np.arctan((1 - 1 / 298.257) ** 2 * np.tan(la * D)))
def coastlines():
    out, s = [], []
    for l in open(HERE + "/coast.txt"):
        if l[0] in ">#": out.append(s); s = []
        else: s.append([float(v) for v in l.split()[:2]])
    return [np.array(q) for q in out + [s] if len(q) > 1]
COAST = coastlines()
def globe(ax, la0, lo0, back="0.96"):
    "orthographic view centred on (la0, lo0): returns projection of points -> x, y, visible"
    c = v3(np.float64(la0), np.float64(lo0)); e = np.array([-np.sin(lo0 * D), np.cos(lo0 * D), 0]); n = np.cross(c, e); pr = lambda v: (v @ e, v @ n, v @ c)
    a = np.linspace(0, 2 * np.pi, 361); ax.fill(np.cos(a), np.sin(a), color=back, zorder=0); ax.plot(np.cos(a), np.sin(a), "k", lw=.8)
    for q in COAST: x, y, z = pr(v3(q[:, 1], q[:, 0])); x = np.where(z > 0, x, np.nan); ax.plot(x, y, "k", lw=.4, zorder=3)
    for g in range(-60, 61, 30): t = np.linspace(-180, 180, 361); x, y, z = pr(v3(g + 0 * t, t)); ax.plot(np.where(z > 0, x, np.nan), y, "0.75", lw=.3)
    for g in range(-180, 180, 30): t = np.linspace(-90, 90, 181); x, y, z = pr(v3(t, g + 0 * t)); ax.plot(np.where(z > 0, x, np.nan), y, "0.75", lw=.3)
    ax.set_aspect("equal"); ax.axis("off"); return pr
def mesh(ax, x, y, v, m, z=1): return ax.pcolormesh(x, y, v, cmap="RdBu_r", vmin=-m, vmax=m, shading="gouraud", rasterized=True, zorder=z)
if what == "kernel":
    sub, event, want = sys.argv[3], sys.argv[4], float(sys.argv[5]); H = f"{O}/{sub}"; F = f"{O}/figures_waveform_{sub}"; os.makedirs(F, exist_ok=True); rd = lambda n, *s: np.fromfile(f"{H}/{n}.bin", np.float32).reshape(s, order="F")
    i = np.loadtxt(f"{H}/info.csv", delimiter=","); dist = i[0]; nr, nx, npx, npy = i[2:6].astype(int); rs, xs, xp, yp = (rd(n, -1).astype(float) for n in ("rs", "xs", "xp", "yp")); tm = [-16, -12, -8, -4, 0, 4]; sec = rd("section", nr, nx, 6); plan = rd("plan", npx, npy, 6); gsec = rd("gsec", nr, nx, 2)
    E = next(r for r in csv.DictReader(open(f"{O}/moment_tensors.csv")) if r["id"] == event); dep = float(E["depth_km"]); s = v3(geoc(float(E["lat"])), float(E["lon"]))
    T = [r for r in csv.DictReader(open(f"{O}/data/waves.csv")) if r["event"] == event]; dd = np.array([np.degrees(np.arccos(np.clip(s @ v3(geoc(float(r["stlat"])), float(r["stlon"])), -1, 1))) for r in T]); k = int(np.argmin(np.abs(dd - dist))); st = v3(geoc(float(T[k]["stlat"])), float(T[k]["stlon"])); assert abs(dd[k] - dist) < .01, (dd[k], dist)
    from obspy.taup import TauPyModel
    rays = [(a.name, a.path["dist"] / D, RE - a.path["depth"]) for a in TauPyModel("prem").get_ray_paths(dep, dist, ["PKIKP", "PKiKP", "PKP"])]; print("rays:", [r[0] for r in rays])
    XY = lambda th, r: (r / RE * np.sin((th - dist / 2) * D), r / RE * np.cos((th - dist / 2) * D)); th, rr = np.meshgrid(xs, rs); X, Y = XY(th, rr); col = {"PKIKP": "k", "PKiKP": "tab:green", "PKP": "tab:orange"}; circ = np.linspace(-180, 180, 721)
    def earth(ax, legend=False):
        for r, w in ((RE, 1), (CMB, 1), (ICB, .8)): ax.plot(*XY(circ, r), "k", lw=w, zorder=4)
        ax.plot(*XY(circ, RE - 670), "0.6", lw=.5); ax.plot(*XY(circ, 4480.), "0.6", lw=.4, ls=":")
        for n, a, r in rays: ax.plot(*XY(a, r), color=col[n], lw=.8, label=n, zorder=5)
        ax.plot(*XY(0., RE - dep), "k*", ms=10, zorder=6); ax.plot(*XY(dist, RE), "kv", ms=8, zorder=6); ax.set_aspect("equal"); ax.axis("off")
        if legend: h, l = ax.get_legend_handles_labels(); u = dict(zip(l, h)); ax.figure.legend(u.values(), u.keys(), loc="upper right", ncol=3, fontsize=11, frameon=False)
    name = lambda t: f"{-t} s before the PKIKP peak" if t < 0 else "PKIKP peak" if t == 0 else f"{t} s after the PKIKP peak"
    f, a = plt.subplots(2, 3, figsize=(17, 12))
    for q, ax in enumerate(a.flat): mesh(ax, X, Y, sec[:, :, q], np.percentile(np.abs(sec[:, :, q]), 99)); earth(ax, q == 0); ax.set_title(name(tm[q]), fontsize=11); ax.set_xlim(-1.03, 1.03); ax.set_ylim(-1.15, 1.03)
    f.suptitle(f"Waveform kernel of dVp/Vp, 0.5-1 Hz, distance {dist:.1f} deg: lowest 1000 km of the mantle (dotted line: top). Each panel has its own colour scale"); f.tight_layout(rect=(0, 0, 1, .97)); f.savefig(f"{F}/1_kernel_snapshots_section.png", dpi=170); plt.close(f)
    f, a = plt.subplots(6, 2, figsize=(15, 21))
    for q in range(6):
        for c, (lo, hi) in enumerate(((-8, 42), (dist - 42, dist + 8))):
            ax = a[q, c]; j = (xs >= lo) & (xs <= hi); mid = (lo + hi) / 2; x = rs[:, None] * np.sin((xs[j] - mid) * D); y = rs[:, None] * np.cos((xs[j] - mid) * D); w = sec[:, j, q]; mesh(ax, x, y, w, np.percentile(np.abs(w), 99.5)); u = np.linspace(lo, hi, 200)
            for r in (3480., 4480.): ax.plot(r * np.sin((u - mid) * D), r * np.cos((u - mid) * D), "k", lw=.8)
            for n, b, r in rays: g = (r > 3000) & (r < 4600) & (b > lo) & (b < hi); r = np.where(g, r, np.nan); ax.plot(r * np.sin((b - mid) * D), r * np.cos((b - mid) * D), color=col[n], lw=1, label=n)
            ax.set_aspect("equal"); ax.axis("off"); ax.set_ylim(3480 * np.cos(26 * D) - 60, 4520); ax.set_title(f"{['source', 'station'][c]} side, {name(tm[q])}", fontsize=10)
    f.suptitle(f"Same kernel enlarged, true geometry (CMB to 1000 km above it), distance {dist:.1f} deg; lines: rays"); f.tight_layout(rect=(0, 0, 1, .985)); f.savefig(f"{F}/1b_kernel_snapshots_enlarged.png", dpi=130); plt.close(f)
    d = st - (st @ s) * s; d /= np.linalg.norm(d); n = np.cross(s, d); PX, PY = np.meshgrid(xp, yp, indexing="ij"); V = np.cos(PY * D)[..., None] * (np.cos(PX * D)[..., None] * s + np.sin(PX * D)[..., None] * d) + np.sin(PY * D)[..., None] * n
    path = np.cos(np.linspace(0, dist, 300) * D)[:, None] * s + np.sin(np.linspace(0, dist, 300) * D)[:, None] * d; f, a = plt.subplots(3, 4, figsize=(18, 14)); side = [xp < dist / 2, xp >= dist / 2]
    for q in range(6):
        for c in (0, 1):
            ax = a[q // 2, 2 * (q % 2) + c]; x0 = [18, dist - 18][c]; o = np.cos(x0 * D) * s + np.sin(x0 * D) * d; pr = globe(ax, np.degrees(np.arcsin(o[2])), np.degrees(np.arctan2(o[1], o[0]))); x, y, z = pr(V[side[c]]); w = plan[side[c], :, q]; mesh(ax, x, y, w, np.percentile(np.abs(w), 99.5)); x, y, z = pr(path); ax.plot(np.where(z > 0, x, np.nan), y, "k--", lw=.7, zorder=4)
            for p, mk in ((s, "k*"), (st, "kv")):
                x, y, z = pr(p)
                if z > 0: ax.plot(x, y, mk, ms=10, zorder=6)
            ax.set_title(f"{['source', 'station'][c]} side, {name(tm[q])}", fontsize=9)
    f.suptitle(f"Kernel {i[12] - 3480:.0f} km above the CMB on the globe, {event}, station {T[k]['id']}, distance {dist:.1f} deg"); f.tight_layout(rect=(0, 0, 1, .97)); f.savefig(f"{F}/2_kernel_snapshots_map.png", dpi=150); plt.close(f)
    f, a = plt.subplots(1, 2, figsize=(16, 8.6))
    for q, t in enumerate(("Gradient from the precursor of this trace", "Gradient from the PKIKP residual of this trace")): mesh(a[q], X, Y, gsec[:, :, q], np.percentile(np.abs(gsec[:, :, q]), 99)); earth(a[q], q == 0); a[q].set_title(t)
    f.suptitle(f"One trace, distance {dist:.1f} deg"); f.tight_layout(rect=(0, 0, 1, .97)); f.savefig(f"{F}/3b_gradient_of_one_trace_section.png", dpi=160); print("kernel figures done")
else:
    SG = sys.argv[3] if len(sys.argv) > 3 else "gradient_coherence"; F = f"{O}/figures_waveform_{SG}"; z = np.load(f"{F}/control_ratio.npz"); LA, LO = np.arange(-90, 90.1, .5), np.arange(-180, 180.1, .5); PIX = z["pix"]; panels = [(z["signal"], "data"), (z["control"], "control")]
    if os.path.exists(f"{O}/figures_waveform_{SG}_clean/control_ratio.npz"): w = np.load(f"{O}/figures_waveform_{SG}_clean/control_ratio.npz"); panels += [(w["signal"], "data, coherence weighting"), (w["control"], "control, coherence weighting")]
    view = ((-22, 137, "Australia"), (-18, -80, "Andes"), (55, 60, "Eurasia"), (45, -60, "North Atlantic")); f, a = plt.subplots(len(panels), 4, figsize=(18, 4.7 * len(panels)), gridspec_kw=dict(hspace=.08, wspace=.04)); gx, gy = np.meshgrid(LO, LA); G = v3(gy, gx)
    for i, (R, t) in enumerate(panels):
        for j, (la, lo, nm) in enumerate(view):
            ax = a[i, j]; pr = globe(ax, la, lo, "0.8"); x, y, c = pr(G); v = np.log10(R)[PIX]; hide = (c[:-1, :-1] < 0) | (c[1:, 1:] < 0) | (c[1:, :-1] < 0) | (c[:-1, 1:] < 0); im = ax.pcolormesh(x, y, np.ma.masked_invalid(np.where(hide, np.nan, v)), cmap="RdBu_r", vmin=-.7, vmax=.7, rasterized=True, zorder=1); ax.set_title(f"{nm}: {t}", fontsize=10)
    f.colorbar(im, ax=a, shrink=.5, label="log10 (stack / incoherent sum); 0: no agreement"); f.suptitle("Agreement between traces, 40 km above the CMB (dark grey: not sampled)", y=.94 if len(panels) < 3 else .92); f.savefig(f"{F}/11_globes.png", dpi=140, bbox_inches="tight"); print("globes done")
