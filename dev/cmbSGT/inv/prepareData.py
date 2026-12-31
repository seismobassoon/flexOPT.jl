#!/usr/bin/env python
"""PKP envelopes -> aligned, normalised power traces for the scattering inversion (Claude, 31 Dec 2026).
  python prepareData.py ENVELOPE_DIR MOMENT_TENSORS.csv OUT
For each trace: 0.5-1 Hz (cosine ramps 0.5-0.6 and 0.9-1 Hz, the filter of the synthetics), envelope squared, time counted from
the PKIKP peak (searched within +-6 s of PREM), mean over 1 s, divided by the PKIKP energy (-3 to +10 s). No other amplitude fit.
Out: traces.csv, power.npy [trace, time], pulse.npy [event, lag] (source power pulse of unit sum), times.npy
"""
import csv, glob, os, sys
import h5py, numpy as np
src, mtf, out = sys.argv[1:4]; os.makedirs(out, exist_ok=True)
MAXMAG, DIST, MINSNR = 6.95, (118.0, 143.0), 4.0
T = np.arange(-34, 13); FIT = (T >= -32) & (T <= -6)
mts = {r["id"]: r for r in csv.DictReader(open(mtf))}
def ramp(f): return np.where(f < .5, 0, np.where(f < .6, .5 - .5 * np.cos(np.pi * (f - .5) / .1), np.where(f <= .9, 1, np.where(f < 1, .5 + .5 * np.cos(np.pi * (f - .9) / .1), 0))))
rows, P, W, why = [], [], [], {}
def no(k): why[k] = why.get(k, 0) + 1
for fn in sorted(glob.glob(os.path.join(src, "*.h5"))):
    ev = os.path.basename(fn)[:-3]
    if ev not in mts: no("no tensor"); continue
    if float(mts[ev]["mag"]) > MAXMAG: no("event M>=7 (long source)"); continue
    h = h5py.File(fn, "r"); rec = []
    for k in h:
        g = h[k]
        if "wav_prem" not in g: no("no window"); continue
        w = g["wav_prem"][()].astype(float); a = g.attrs
        if not np.isfinite(w).all() or np.abs(w).max() == 0: no("empty or NaN"); continue
        rec.append((k, w, np.abs(w).max(), a["distance"], a["azimuth"], a["stlat"], a["stlon"], a["dt"], a["t0_rel"], a["t_ref_prem"]))
    if not rec: continue
    med = np.median([r[2] for r in rec]); seen = {}
    for k, w, pk, dist, az, la, lo, dt, t0, tref in rec:
        if not med / 100 < pk < med * 100: no("amplitude off by >100"); continue
        if not DIST[0] <= dist <= DIST[1]: no("distance"); continue
        n = len(w); t = t0 + dt * np.arange(n); w = w - w.mean(); e = np.minimum(1, np.minimum(np.arange(n), np.arange(n)[::-1]) / 15.0); nf = 2048
        f = np.fft.fftfreq(nf, dt); z = np.fft.ifft(np.fft.fft(w * e, nf) * np.where(f > 0, 2, 0) * ramp(np.abs(f)))[:n]; p = np.abs(z) ** 2
        i = np.where(np.abs(t) <= 6)[0]; tp = t[i[np.argmax(p[i])]]
        q = np.array([p[(t >= tp + s - .5) & (t < tp + s + .5) & (t > t0 + 1.5) & (t < t[-1] - 1.5)].mean() if ((t >= tp + s - .5) & (t < tp + s + .5) & (t > t0 + 1.5) & (t < t[-1] - 1.5)).any() else np.nan for s in T])
        main = q[(T >= -3) & (T <= 10)]; pre = q[FIT]
        if np.isfinite(main).sum() < 12 or np.isfinite(pre).sum() < 24: no("window cut"); continue
        noise = np.nanpercentile(pre, 25); snr = np.sqrt(np.nanmax(main) / noise)
        if snr < MINSNR: no("snr in 0.5-1 Hz"); continue
        E = np.nansum(main - noise); key = ".".join(k.split(".")[:2])
        row = dict(event=ev, id=k, dist=dist, az=az, stlat=la, stlon=lo, tpeak=tref + tp, shift=tp, snr=snr, noise=noise / E)
        if key in seen and seen[key][0] >= snr: no("second sensor"); continue
        if key in seen: no("second sensor")
        row['tref'] = tref; seen[key] = (snr, row, q / E, (w / np.sqrt(E)).astype(np.float32))
    for s, row, q, w in seen.values():
        rows.append(row); P.append(q)
        if len(w) == 601: W.append((row, w))
P = np.array(P)
with open(os.path.join(out, "waves.csv"), "w") as g:                      # single waveforms, over the square root of the PKIKP energy (0.5-1 Hz)
    c = list(W[0][0]); g.write(",".join(c) + "\n"); [g.write(",".join(f"{r[x]:.7g}" if isinstance(r[x], float) else str(r[x]) for x in c) + "\n") for r, _ in W]
np.array([w for _, w in W], np.float32).tofile(os.path.join(out, "waves.bin"))
# stations of one event within the same 1 deg box: mean power (USArray and dense nets), one kernel per box
box = {}
for i, r in enumerate(rows): box.setdefault((r["event"], int(np.floor(r["stlat"])), int(np.floor(r["stlon"] * np.cos(np.radians(np.floor(r["stlat"]) + .5))))), []).append(i)
ntr = len(rows); R2, P2 = [], []
for k, j in box.items():
    r = dict(rows[j[0]]); q = P[j]
    for x in ("dist", "az", "stlat", "stlon", "tpeak", "shift", "snr", "noise"): r[x] = float(np.mean([rows[i][x] for i in j]))
    if max(rows[i]["az"] for i in j) - min(rows[i]["az"] for i in j) > 180: r["az"] = rows[j[0]]["az"]
    r["n"] = len(j); r["tref"] = r["tpeak"] - r["shift"]; R2.append(r); P2.append(np.nanmean(q, axis=0) if len(j) < 4 else np.nanmean(np.sort(q, axis=0)[:max(1, int(np.ceil(.9 * len(j))))], axis=0))
rows, P = R2, np.array(P2)
evs = sorted({r["event"] for r in rows}); pulse = []
for ev in evs:
    j = [i for i, r in enumerate(rows) if r["event"] == ev]; q = P[j] - np.array([rows[i]["noise"] for i in j])[:, None]
    s = np.nanmedian(q, axis=0); s[(T < -3) | (T > 10)] = 0; s = np.maximum(s, 0); pulse.append(s / s.sum())
with open(os.path.join(out, "traces.csv"), "w") as g:
    c = list(rows[0]) + ["ie", "evlat", "evlon", "depth", "Mrr", "Mrt", "Mrp", "Mtt", "Mtp", "Mpp"]; g.write(",".join(c) + "\n")
    for r in rows:
        m = mts[r["event"]]; v = [r[x] for x in rows[0]] + [evs.index(r["event"]) + 1, m["lat"], m["lon"], m["depth_km"]] + [m[x] for x in ("Mrr", "Mrt", "Mrp", "Mtt", "Mtp", "Mpp")]
        g.write(",".join(f"{x:.6g}" if isinstance(x, float) else str(x) for x in v) + "\n")
np.save(os.path.join(out, "power.npy"), P); np.save(os.path.join(out, "pulse.npy"), np.array(pulse)); np.save(os.path.join(out, "times.npy"), T)
print(f"{ntr} traces in {len(rows)} station boxes, {len(evs)} events; left out: {why}")
d = np.array([r["dist"] for r in rows]); nz = np.array([r["noise"] for r in rows])
for a in range(118, 143, 5):
    j = (d >= a) & (d < a + 5)
    if j.sum(): print(f"{a}-{a+5} deg: {j.sum()} traces; median power (noise removed) at -26..-7 s, 5 s means, relative to the PKIKP energy:", " ".join(f"{np.nanmedian(np.nanmean(P[j][:, (T>=x)&(T<x+5)], axis=1)-nz[j]):.1e}" for x in (-26, -21, -16, -11)))
