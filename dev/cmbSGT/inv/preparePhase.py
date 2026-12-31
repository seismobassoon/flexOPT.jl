#!/usr/bin/env python
"""Envelope files of another phase (PcP) -> waves.csv, waves.bin as gradient.jl reads them (Claude, 31 Dec 2026).
  python preparePhase.py ENVELOPE_DIR MOMENT_TENSORS.csv OUT [MINSNR]
Samples every 0.1 s from -40 to +20 s about the PREM arrival (zeros where the file has no data), over the square root of the energy of the phase in
0.5-1 Hz (-3 to +10 s about its peak, searched within +-4 s). SNR: peak envelope over the rms envelope 14 to 5 s before the peak."""
import csv, glob, os, sys, h5py, numpy as np
src, mtf, out = sys.argv[1:4]; MIN = float(sys.argv[4]) if len(sys.argv) > 4 else 4.0; os.makedirs(out, exist_ok=True); mts = {r["id"]: r for r in csv.DictReader(open(mtf))}
def ramp(f): return np.where(f < .5, 0, np.where(f < .6, .5 - .5 * np.cos(np.pi * (f - .5) / .1), np.where(f <= .9, 1, np.where(f < 1, .5 + .5 * np.cos(np.pi * (f - .9) / .1), 0))))
rows, W, why = [], [], {}
def no(k): why[k] = why.get(k, 0) + 1
for fn in sorted(glob.glob(os.path.join(src, "*.h5"))):
    ev = os.path.basename(fn)[:-3]
    if ev not in mts: no("event without tensor or shallow"); continue
    if float(mts[ev]["mag"]) > 6.95: no("event M>=7"); continue
    h = h5py.File(fn, "r"); best = {}
    for k in h:
        g = h[k]; a = g.attrs
        if "wav_prem" not in g: no("no window"); continue
        w = g["wav_prem"][()].astype(float); n = len(w)
        if not np.isfinite(w).all() or np.abs(w).max() == 0: no("empty or NaN"); continue
        dt = float(a["dt"]); t = a["t0_rel"] + dt * np.arange(n); w = w - w.mean(); e = np.minimum(1, np.minimum(np.arange(n), np.arange(n)[::-1]) / 15.0); f = np.fft.fftfreq(2048, dt)
        p = np.abs(np.fft.ifft(np.fft.fft(w * e, 2048) * np.where(f > 0, 2, 0) * ramp(np.abs(f)))[:n]) ** 2
        i = np.where(np.abs(t) <= 4)[0]; tp = t[i[np.argmax(p[i])]]; pre = p[(t > tp - 14) & (t < tp - 5)]; main = p[(t > tp - 3) & (t < tp + 10)]; snr = np.sqrt(main.max() / pre.mean())
        if snr < MIN: no("snr in 0.5-1 Hz"); continue
        key = ".".join(k.split(".")[:2])
        if key in best and best[key][0]["snr"] >= snr: no("second sensor"); continue
        x = np.zeros(601); j = np.round((t + 40) / .1).astype(int); q = (j >= 0) & (j < 601); E = main.sum() * dt; x[j[q]] = (w * e)[q] / np.sqrt(E)
        best[key] = (dict(event=ev, id=k, dist=float(a["distance"]), az=float(a["azimuth"]), stlat=float(a["stlat"]), stlon=float(a["stlon"]), tpeak=float(a["t_ref_prem"] + tp), shift=float(tp), snr=float(snr), noise=float(pre.mean() / E), tref=float(a["t_ref_prem"])), x.astype(np.float32))
    for r, x in best.values(): rows.append(r); W.append(x)
with open(os.path.join(out, "waves.csv"), "w") as g:
    c = list(rows[0]); g.write(",".join(c) + "\n"); [g.write(",".join(f"{r[x]:.7g}" if isinstance(r[x], float) else str(r[x]) for x in c) + "\n") for r in rows]
np.array(W, np.float32).tofile(os.path.join(out, "waves.bin")); ev = [r["event"] for r in rows]
print(len(rows), "traces,", len(set(ev)), "events; left out:", why); print({e: ev.count(e) for e in sorted(set(ev))}); print("distances:", np.histogram([r["dist"] for r in rows], [0, 5, 10, 15, 20, 25, 30, 35])[0])
