#!/usr/bin/env python3
"""Moment tensors of the earthquakes of a list of ids from the USGS event service (Claude, 31 Dec 2026).   python3 momentTensors.py START END IDS.txt OUT.csv [min_depth_km]
Ids are the origin times YYYYMMDDTHHMMSS of the download scripts. One preferred tensor per earthquake; the origin is that of the catalogue. Standard library only."""
import sys, csv, json, urllib.request, datetime as D
from concurrent.futures import ThreadPoolExecutor
a, z, ids, out = sys.argv[1:5]; dmin = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0; ids = {l.strip() for l in open(ids) if l.strip()}
def get(u):
    for k in range(4):
        try: return json.load(urllib.request.urlopen(u, timeout=40))
        except Exception as e: err = e
    raise err
F = get(f"https://earthquake.usgs.gov/fdsnws/event/1/query?format=geojson&starttime={a}&endtime={z}&minmagnitude=6")["features"]
def one(f):
    t = D.datetime.fromtimestamp(f["properties"]["time"] / 1000, D.timezone.utc); i = t.strftime("%Y%m%dT%H%M%S"); lo, la, de = f["geometry"]["coordinates"]
    if i not in ids: return ("other", i)
    if de < dmin: return ("shallow", i)
    P = get(f["properties"]["detail"])["properties"]["products"].get("moment-tensor", [])
    if not P: return ("no tensor", i)
    q = P[0]["properties"]
    return ("ok", dict(id=i, lat=la, lon=lo, depth_km=de, mag=f["properties"]["mag"], agency=q.get("beachball-source", P[0]["source"]).upper(), **{"M" + c: q[f"tensor-m{c}"] for c in ("rr", "rt", "rp", "tt", "tp", "pp")}), t.isoformat())
R = list(ThreadPoolExecutor(6).map(one, F)); ok = sorted((r[1] for r in R if r[0] == "ok"), key=lambda r: r["id"])
with open(out, "w", newline="") as g: w = csv.DictWriter(g, "id lat lon depth_km mag agency Mrr Mrt Mrp Mtt Mtp Mpp".split()); w.writeheader(); w.writerows(ok)
found = {r[1] if isinstance(r[1], str) else r[1]["id"] for r in R}
print(len(F), "in the catalogue;", {k: sum(r[0] == k for r in R) for k in ("ok", "shallow", "no tensor", "other")}, "; ids not found:", sorted(ids - found))
for r in ok: print(r["id"], r["lat"], r["lon"], r["depth_km"], r["mag"], r["agency"])
