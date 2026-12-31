#!/usr/bin/env python
"""Figures of coreKernel.jl (Claude, 31 Dec 2026):  python plotCore.py DIR OUT.png"""
import sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D, out = sys.argv[1:3]; a = np.loadtxt(f"{D}/depthKernel.csv", delimiter=","); r = a[:, 0]; rp = np.loadtxt(f"{D}/planeRadii.csv", delimiter=","); th = np.radians(np.arange(0, 360.01, .1))
f = plt.figure(figsize=(15, 5.6))
for i, d in enumerate((135, 165)):
    K = np.fromfile(f"{D}/plane_{d}.bin", np.float32).reshape(len(th), len(rp)).T * 1e9; x = f.add_subplot(1, 3, i + 1, projection="polar"); x.set_theta_zero_location("N"); x.set_theta_direction(-1); v = np.percentile(np.abs(K[rp > 300]), 99.3)
    im = x.pcolormesh(th, rp, K, cmap="RdBu", vmin=-v, vmax=v, rasterized=True, shading="nearest"); x.set_ylim(0, 6371); x.set_yticks([1221.5, 3480]); x.set_yticklabels([]); x.set_xticks([]); x.plot(th, 0 * th + 6371, "k", lw=.8); x.plot([0], [6371], "r*", ms=11, clip_on=False); x.plot([np.radians(d)], [6371], "kv", ms=8, clip_on=False)
    x.set_title(f"PKIKP at {d}\u00b0: delay per \u03b4lnVp"); plt.colorbar(im, ax=x, shrink=.7, label="1e-9 s per km\u00b3")
x = f.add_subplot(1, 3, 3); w = 25; s = lambda v: np.convolve(np.pad(v, w, mode="edge"), np.ones(2 * w + 1) / (2 * w + 1), "valid")
for i, (d, c) in enumerate(zip((130, 135, 139, 150, 165, 170), ("C0", "C1", "C2", "C3", "C4", "C5"))):
    if d in (135, 165): x.plot(s(a[:, 1 + 2 * i]), r, c, label=f"{d}\u00b0 kernel (100 km mean)"); x.plot(np.maximum(a[:, 2 + 2 * i], -1.2), r, c + "--", label=f"{d}\u00b0 ray")
x.axhline(1221.5, color="k", lw=.7); x.set_xlim(-.8, .3); x.set_xlabel("delay per km of radius for \u03b4lnVp = 1 (s/km)"); x.set_ylabel("radius (km)"); x.legend(fontsize=9); x.set_title("Same change at every angle: kernel and ray"); f.tight_layout(); f.savefig(out, dpi=150)
