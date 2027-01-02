#!/usr/bin/env python
"""First look at PcP and ScP (Z): traces kept, chance level, power before the phase, record section (Claude, 2 Jan 2027).
python firstLookP.py FAMILY ENVELOPES DATA OUT [CONTROL [START]]     CONTROL: envelopes made by shiftedControl.py (false arrival, 25 s early) for the events from START on
Times relative to the arrival of PREM. Record section: true amplitudes, one scale for the whole event. Power: envelope^2 of each trace over the peak of its own phase."""
import sys, os, glob, h5py, collections, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from obspy.taup import TauPyModel
fam, D, data, out = sys.argv[1:5]; ctl = sys.argv[5] if len(sys.argv) > 5 else None; start = sys.argv[6] if len(sys.argv) > 6 else ""; os.makedirs(out, exist_ok=True)
B = {"PcP": [5, 10, 15, 20, 25, 30], "ScP": [30, 35, 40, 45, 50, 55, 60]}[fam]; QB, PB = (-18, -10), (-8, -4); rng = np.random.default_rng(1)
M = TauPyModel("prem"); PH = "P p Pdiff PP PPP pP sP pPP sPP PcP pPcP sPcP PcPPcP S s SS SSS sS pS SP PS ScS ScP PcS PKiKP pPKiKP sPKiKP PKIKP SKS pS sSP".split(); memo = {}
def others(dep, d):
    q = (round(dep / 10) * 10, round(d * 2) / 2)
    if q not in memo:
        a = M.get_travel_times(max(q[0], 1), q[1], PH); s = [x.time for x in a if x.name == fam]; twin = {"ScP": "PcS", "PcP": "PcP"}[fam]
        memo[q] = sorted({(round(x.time - s[0], 1), x.name) for x in a if x.name not in (fam, twin) and -21 < x.time - s[0] < 3}) if s else None
    return memo[q]
def load(D):
    Z = []; files = {}; dead = 0
    for g in sorted(glob.glob(D + "/*.h5")):
        e = os.path.basename(g)[:-3]; h = h5py.File(g, "r"); files[e] = len(glob.glob(f"{data}/{fam}/waveforms/{e}/*.mseed"))
        for k in h:
            a = h[k].attrs
            if "wav_prem" not in h[k]: continue
            if not (np.isfinite(a["snr"]) and a["noise_rms"] > 0 and a["peak_ref_prem"] > 0): dead += 1; continue
            Z.append(dict(e=e, k=k, d=float(a["distance"]), snr=float(a["snr"]), w=h[k]["wav_prem"][()][:500], v=h[k]["env_prem"][()][:500], t0=a["t0_rel"], dt=a["dt"], peak=a["peak_ref_prem"], noise=a["noise_rms"], dep=float(h.attrs["depth_km"]), mag=float(h.attrs["mag"])))
    return [z for z in Z if len(z["v"]) == 500], files, dead
Z, files, dead = load(D); t = Z[0]["t0"] + Z[0]["dt"] * np.arange(500); L = [f"{fam}: {len(files)} earthquakes, {sum(files.values())} vertical records, {len(Z)} traces with S/N > 3 ({100 * len(Z) / sum(files.values()):.1f} %), {len({z['e'] for z in Z})} earthquakes; {dead} dead channels left out"]
L.append("S/N above 3, 5, 10: " + ", ".join(str(sum(z["snr"] > s for z in Z)) for s in (3, 5, 10)))
C = None
if ctl:
    C, fc, _ = load(ctl); R = [z for z in Z if z["e"] in fc]; n = sum(fc.values())
    for s in (3, 5, 10): a, b = (sum(z["snr"] > s for z in q) for q in (R, C)); L.append(f"same {len(fc)} earthquakes ({n} records), S/N > {s}: at the phase {a} ({100 * a / n:.2f} %), at a false arrival 25 s earlier {b} ({100 * b / n:.2f} %)")
J = t <= 5
for z in Z: z["o"] = others(z["dep"], z["d"]); z["clean"] = z["o"] == []; z["seen"] = 0 <= t[J][np.argmax(z["v"][J])] <= 4
L.append("the phase is the largest signal from -20 to +5 s, and comes 0 to 4 s after PREM (chance: 16 %): " + ", ".join(f"S/N > {s}: {sum(z['seen'] for z in Z if z['snr'] > s)} of {sum(z['snr'] > s for z in Z)}" for s in (3, 5, 10)) + "; S/N > 5 by distance: " + ", ".join(f"{a}-{b} deg {sum(z['seen'] for z in Z if z['snr'] > 5 and a <= z['d'] < b)} of {sum(1 for z in Z if z['snr'] > 5 and a <= z['d'] < b)}" for a, b in zip(B[:-1], B[1:])))
L.append(f"no other ray of PREM from -21 to +3 s: {sum(z['clean'] for z in Z)} traces; most frequent others: " + ", ".join(f"{n} {c}" for n, c in collections.Counter(n for z in Z for n in {x[1] for x in z["o"] or []}).most_common(6)))
m = lambda z, w: float(np.mean(z["v"][(t >= w[0]) & (t < w[1])] ** 2))
def ratio(q):
    E = collections.defaultdict(list); [E[z["e"]].append(np.log(m(z, PB) / m(z, QB))) for z in q]; v = np.array([np.median(x) for x in E.values()]); b = np.exp([rng.choice(v, len(v)).mean() for _ in range(4000)]); return np.exp(v.mean()), *np.percentile(b, [2.5, 97.5]), len(v)
S5 = [z for z in Z if z["snr"] > 5]
fig, ax = plt.subplots(1, 3, figsize=(15, 4.3)); x = np.arange(B[0], B[-1], 2.5) + 1.25
for s, c in ((3, "0.75"), (5, "C0"), (10, "C3")): ax[0].bar(x, [sum(z["snr"] > s and a - 1.25 <= z["d"] < a + 1.25 for z in Z) for a in x], 2.2, color=c, label=f"S/N > {s}")
ax[0].set(xlabel="distance (°)", ylabel="traces", title=f"{fam}: traces kept"); ax[0].legend()
I = np.abs(t) <= 3; pt = lambda z: t[I][np.argmax(z["v"][I])]
for lo, hi, c in ((3, 5, "0.6"), (5, 10, "C0"), (10, 1e9, "C3")): ax[1].hist([pt(z) for z in Z if lo < z["snr"] <= hi], np.arange(-3, 3.1, .5), histtype="step", density=True, color=c, lw=1.6, label=f"S/N {lo}-{hi}" if hi < 1e8 else "S/N > 10")
ax[1].set(xlabel=f"time of the largest envelope, s from {fam}", ylabel="density", title="Where the peak is (chance: flat)"); ax[1].legend(fontsize=8)
for i, (a, b) in enumerate(zip(B[:-1], B[1:])):
    q = [z for z in S5 if a <= z["d"] < b]
    for name, p in (("all", q), ("clean", [z for z in q if z["clean"]]), ("clean and phase seen", [z for z in q if z["clean"] and z["seen"]])):
        if len({z["e"] for z in p}) < 5: L.append(f"{a}-{b} deg, {name}: {len(p)} traces, {len({z['e'] for z in p})} earthquakes: too few"); continue
        r = ratio(p); L.append(f"{a}-{b} deg, {name}: {len(p)} traces S/N > 5, {r[3]} earthquakes; power {PB[0]}..{PB[1]} s over {QB[0]}..{QB[1]} s: {r[0]:.2f} (95 %: {r[1]:.2f}-{r[2]:.2f})")
    if len(q) > 9: ax[2].semilogy(t, np.median([(z["v"] / z["peak"]) ** 2 for z in q], 0), color=plt.cm.viridis(i / (len(B) - 1)), label=f"{a}-{b}°, {len(q)}")
ax[2].axvline(0, color="0.7", lw=.8); ax[2].axvspan(*PB, color="C1", alpha=.15); ax[2].axvspan(*QB, color="0.5", alpha=.12); ax[2].set(xlabel=f"time from {fam} (PREM), s", ylabel="median envelope² / peak²", title="Power before the phase, S/N > 5"); ax[2].legend(fontsize=8); fig.tight_layout(); fig.savefig(f"{out}/{fam}_kept_and_power.png", dpi=160)
E = collections.defaultdict(list); [E[z["e"]].append(z) for z in S5]; best = sorted(E, key=lambda e: -len({round(z["d"], 1) for z in E[e]}))[:2]; fig, ax = plt.subplots(1, 2, figsize=(13, 8.5))
for a, e in zip(ax, best):
    q = sorted(E[e], key=lambda z: z["d"]); A = np.median([z["peak"] for z in q]); bad = [z["k"] for z in q if np.abs(z["w"]).max() > 30 * A]; q = [z for z in q if z["k"] not in bad]; w = q[-1]["d"] - q[0]["d"]; sel = []; [sel.append(z) for z in q if not sel or z["d"] - sel[-1]["d"] > w / 60]
    for z in sel: a.plot(t, z["d"] - w / 45 / A * z["w"], "k", lw=.6)
    a.axvline(0, color="C3", lw=.8); a.invert_yaxis(); a.set(xlabel=f"time from {fam} (PREM), s", ylabel="distance (°)", title=f"{e}, M {q[0]['mag']:.1f}, {q[0]['dep']:.0f} km: {len(sel)} of {len(q)} traces"); L.append(f"record section {e}: {len(q)} traces, left out for a wrong gain: {' '.join(bad) or 'none'}; other rays: {sorted({n for z in q for n in {x[1] for x in z['o'] or []}})}")
fig.suptitle(f"{fam}, Z, S/N > 5, true amplitudes, one scale per earthquake"); fig.tight_layout(); fig.savefig(f"{out}/{fam}_record_section.png", dpi=160)
L.append("earthquakes with most traces (S/N > 5): " + ", ".join(f"{e} {len(E[e])}" for e in sorted(E, key=lambda e: -len(E[e]))[:5])); open(f"{out}/{fam}_numbers.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
