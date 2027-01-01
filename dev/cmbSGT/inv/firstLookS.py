#!/usr/bin/env python
"""First look at SKS (R) and ScS (T): traces kept, one record section, mean power before the phase (Claude, 1 Jan 2027).   python firstLookS.py FAMILY ENVELOPES DATA OUT
Times relative to the arrival of PREM. Record section: true amplitudes, one scale for the whole event, no normalisation. Mean power: of each trace over the peak of its own phase."""
import sys, os, glob, re, h5py, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fam, D, data, out = sys.argv[1:5]; c0 = {"SKS": "R", "SKKS": "R", "ScS": "T"}[fam]; other = "T" if c0 == "R" else "R"; os.makedirs(out, exist_ok=True)
Z = []; n3 = {}; ne = 0
for g in sorted(glob.glob(D + "/*.h5")):
    e = os.path.basename(g)[:-3]; h = h5py.File(g, "r"); ne += 1
    s = {}
    for f in glob.glob(f"{data}/{fam}/waveforms/{e}/*.mseed"):
        n, t, l, c = os.path.basename(f).split("__")[0].split("."); s.setdefault((n, t, l, c[:-1]), set()).add(c[-1])
    n3[e] = sum(len(v & set("NE12")) >= 2 for v in s.values())
    for k in h:
        a = h[k].attrs
        if k[-1] in "ZRT" and "wav_prem" in h[k]: Z.append(dict(e=e, k=k, c=k[-1], d=a["distance"], snr=a["snr"], noise=a["noise_rms"], w=h[k]["wav_prem"][()], v=h[k]["env_prem"][()], dt=a["dt"], t0=a["t0_rel"], peak=a["peak_ref_prem"], dep=h.attrs["depth_km"], mag=h.attrs["mag"]))
N = min(len(z["v"]) for z in Z); t = Z[0]["t0"] + Z[0]["dt"] * np.arange(N); K = {c: [z for z in Z if z["c"] == c] for c in "ZRT"}
L = [f"{fam}: {ne} earthquakes, {sum(n3.values())} stations with two horizontals", *(f"{c}: {len(K[c])} traces with S/N > 3 ({100 * len(K[c]) / max(1, sum(n3.values())):.1f} % of these stations), {len({z['e'] for z in K[c]})} earthquakes" for c in "RTZ")]
def power(q, lo, hi):
    P = np.array([(z["v"][:N] / z["peak"]) ** 2 for z in q if lo <= z["d"] < hi and z["peak"] > 0]); return P
lo, hi = {"SKS": (90, 130), "SKKS": (100, 140), "ScS": (40, 80)}[fam]; B = np.arange(lo, hi + 1, 10)
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2)); w = 2.5; x = np.arange(lo, hi, 5) + 2.5
for i, c in enumerate("RTZ"): ax[0].bar(x + (i - 1) * 1.3, [sum(a - 2.5 <= z["d"] < a + 2.5 for z in K[c]) for a in x], 1.2, label=c, color=["C0", "C1", "0.6"][i])
ax[0].set(xlabel="distance (°)", ylabel="traces with S/N > 3", title=f"{fam}: traces kept"); ax[0].legend()
for a, b in zip(B[:-1], B[1:]):
    P = power(K[c0], a, b)
    if len(P) > 9:
        m = np.median(P, 0); ax[1].semilogy(t, m, label=f"{a}-{b}°, {len(P)} traces"); r = lambda u, v: np.median(np.mean(P[:, (t >= u) & (t < v)], 1)); L.append(f"{c0} {a}-{b} deg: {len(P)} traces, median power over the peak: -38..-30 s {r(-38, -30):.1e}, -30..-20 s {r(-30, -20):.1e}, -20..-10 s {r(-20, -10):.1e}, -10..-5 s {r(-10, -5):.1e}")
ax[1].axvline(0, color="0.7", lw=.8); ax[1].set(xlabel=f"time from {fam} (PREM), s", ylabel="median envelope² / peak²", title=f"{fam}, {c0} component"); ax[1].legend(fontsize=8); fig.tight_layout(); fig.savefig(f"{out}/{fam}_kept_and_power.png", dpi=160)
E = {}; [E.setdefault(z["e"], []).append(z) for z in K[c0]]; best = max(E, key=lambda e: len({round(z["d"], 1) for z in E[e]})); q = sorted(E[best], key=lambda z: z["d"]); fig, ax = plt.subplots(1, 2, figsize=(11, 8), sharey=True); A = np.median([z["peak"] for z in q])
bad = {z["k"][:-1] for c in (c0, other) for z in K[c] if z["e"] == best and np.abs(z["w"][:N]).max() > 30 * A}; q = [z for z in q if z["k"][:-1] not in bad]; L.append(f"record section: {len(bad)} stations left out, amplitude above 30 times the median peak (wrong gain or drift): {' '.join(sorted(bad))}")
sel = []; [sel.append(z) for z in q if not sel or z["d"] - sel[-1]["d"] > (q[-1]["d"] - q[0]["d"]) / 60]; sc = (q[-1]["d"] - q[0]["d"]) / 45 / A
for i, c in enumerate((c0, other)):
    O = {z["k"][:-1]: z for z in K[c] if z["e"] == best}
    for z in sel:
        y = z if c == c0 else O.get(z["k"][:-1])
        if y is not None: ax[i].plot(t, y["d"] - sc * y["w"][:N], "k", lw=.6)
    ax[i].axvline(0, color="C3", lw=.8); ax[i].set(xlabel=f"time from {fam} (PREM), s", title=f"{c} (S/N > 3 only)")
ax[0].set_ylabel("distance (°)"); ax[0].invert_yaxis(); z = q[0]; fig.suptitle(f"{fam}, {best}, M {z['mag']:.1f}, {z['dep']:.0f} km: {len(sel)} of {len(q)} traces, true amplitudes, one scale"); fig.tight_layout(); fig.savefig(f"{out}/{fam}_record_section.png", dpi=160)
open(f"{out}/{fam}_numbers.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
