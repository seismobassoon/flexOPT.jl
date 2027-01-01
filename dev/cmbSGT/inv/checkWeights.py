#!/usr/bin/env python
"""Do a few boxes dominate? Predicted precursor power for uniform scattering, 0-200 km, over the PKIKP energy, box by box (Claude, 31 Dec 2026).  python checkWeights.py OUT [REFERENCE.csv]
Writes OUT/node_reference.csv (distance, predicted power). With REFERENCE.csv (that file of a large set) the medians come from there, so the boxes cut for an earthquake do not depend on the other earthquakes of OUT."""
import sys, csv, numpy as np
O = sys.argv[1]; tr = list(csv.DictReader(open(f"{O}/data/traces.csv"))); nc = len(np.loadtxt(f"{O}/cells.csv", delimiter=",")); names = np.array([r["event"] for r in tr]); dist = np.array([float(r["dist"]) for r in tr]); d = np.load(f"{O}/data/power.npy"); T = np.load(f"{O}/data/times.npy"); noise = np.array([float(r["noise"]) for r in tr])
p = np.full(len(tr), np.nan)
for e in sorted(set(names)):
    j = np.where(names == e)[0]; K = np.memmap(f"{O}/K_{e}.bin", np.float32, "r", shape=(53, 3 * nc, len(j)), order="F"); p[j] = np.asarray(K[29:39, :nc], float).sum((0, 1))      # -17..-8 s
obs = np.nansum(d[:, (T >= -17) & (T <= -8)], 1) - noise * ((T >= -17) & (T <= -8)).sum()
print("distance: boxes, predicted per unit strength (10, 50, 90, 99 %), observed median, median strength = observed/predicted")
for a in range(118, 143, 3):
    k = (dist >= a) & (dist < a + 3) & np.isfinite(p) & np.isfinite(obs); q = np.percentile(p[k], [10, 50, 90, 99]); print(f"{a}-{a+3}: {k.sum():4d}  " + " ".join(f"{x:.2e}" for x in q) + f"  {np.median(obs[k]):.2e}  {np.median(obs[k] / p[k]):.2e}")
np.savetxt(f"{O}/node_reference.csv", np.c_[dist, p], delimiter=",", fmt="%.17g"); dr, pr = np.loadtxt(sys.argv[2], delimiter=",").T if len(sys.argv) > 2 else (dist, p)
mb0 = np.array([np.nanmedian(pr[(np.abs(dr - x) < 1.5) & np.isfinite(pr)]) for x in dist]); bad = p > 3 * mb0
open(f"{O}/node_boxes.csv", "w").writelines(f"{tr[i]['event']},{tr[i]['stlat']},{tr[i]['stlon']}\n" for i in np.where(bad)[0]); print("near a node:", bad.sum(), "boxes -> node_boxes.csv")
print("event: boxes, median and largest of predicted/median of its distance bin")
mb = np.array([np.nanmedian(p[np.abs(dist - x) < 1.5]) for x in dist]); r = p / mb
for e in sorted(set(names)): k = names == e; print(e, k.sum(), f"{np.nanmedian(r[k]):.2f} {np.nanmax(r[k]):.1f}")
s = np.sort(np.nan_to_num(p))[::-1]; print("share of sum p^2 carried by the 10, 30, 100, 300 largest boxes:", *[f"{(s[:n]**2).sum() / (s**2).sum():.2f}" for n in (10, 30, 100, 300)])
