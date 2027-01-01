#!/usr/bin/env python
"""Second chance for the data centres that failed during the download of a half-year (Claude, 1 Jan 2027).
   python catchup.py FAMILY START END MAIN OUT PROVIDERS [max_events]      PROVIDERS: names of ObsPy separated by commas, or the log of the download task (every centre with a failure is asked again)
The mass downloader never asks again after a time-out, and cannot read the station list of GEONET (empty fields). Here: station list as text, read by hand; stations already in MAIN (download folder, only read) or in
OUT are skipped; one request at a time per centre, with a pause; waits after "too many requests". New files go to OUT only (same layout: FAMILY/waveforms/EVENT, stations). Can be started again: a centre done for an event
is not asked again (OUT/FAMILY/done). EIDA is left out (gateway to centres asked directly)."""
import sys, os, re, csv, io, time, glob, urllib.request, urllib.error
from concurrent.futures import ThreadPoolExecutor
from obspy import read, UTCDateTime as U
from obspy.clients.fdsn.header import URL_MAPPINGS
fam, a, z, M, O, prov = sys.argv[1:7]; nmax = int(sys.argv[7]) if len(sys.argv) > 7 else 10 ** 6
sys.path.insert(0, os.environ.get("PHASES", "/gpfs/users/nobuaki/github/flexOPT.jl/dev/seismology/global/cmbPrecursors/scripts")); from phases import PHASE_FAMILIES, DOWNLOAD_PAD
F = PHASE_FAMILIES[fam]; PRI = ["BH[ZNE12]", "HH[ZNE12]"] if F.get("rotate") else ["BHZ", "HHZ"]; CH = "BH?,HH?" if F.get("rotate") else "BHZ,HHZ"; LOC = ["", "00", "10", "01", "20", "02"]
if os.path.isfile(prov):
    t = open(prov, errors="replace").read(); prov = set(re.findall(r"Client '([^']+)' - Failed getting", t)) | set(re.findall(r"Failed to initialize client '([^']+)'", t))
else: prov = set(prov.split(","))
prov = sorted({"GFZ" if p == "GEOFON" else p for p in prov} - {"EIDA", "IESDMC"}); PAUSE = {"AUSPASS": 4.0}; dead = {}
def http(p, url, data=None, tries=4):
    for k in range(tries):
        time.sleep(PAUSE.get(p, 0.5))
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=data, headers={"User-Agent": "obspy-catchup"}), timeout=120) as r: return r.read() if r.status == 200 else b""
        except urllib.error.HTTPError as e:
            if e.code in (204, 404): return b""
            err = f"HTTP {e.code}"; time.sleep(60 * (k + 1) if e.code in (429, 503) else 10)
            if e.code in (400, 401, 403, 413): break
        except Exception as e: err = str(e)[:80]; time.sleep(10)
    raise RuntimeError(err)
def one(p, ev):
    i = ev["id"]; mark = f"{O}/{fam}/done/{i}.{p}"
    if os.path.exists(mark): return None
    base = URL_MAPPINGS[p]; t0, t1 = U(ev["time"]) + float(ev["t_start_s"]), U(ev["time"]) + float(ev["t_end_s"]); have = {tuple(os.path.basename(f).split(".")[:2]) for r in (M, O) for f in glob.glob(f"{r}/{fam}/waveforms/{i}/*.mseed")}
    q = f"{base}/fdsnws/station/1/query?level=channel&format=text&channel={CH}&starttime={t0.isoformat()}&endtime={t1.isoformat()}&latitude={float(ev['lat'])}&longitude={float(ev['lon'])}&minradius={F['dist'][0]}&maxradius={F['dist'][1]}"
    sta = {}
    for l in http(p, q).decode("utf-8", "replace").splitlines():
        c = l.split("|")
        if l.startswith("#") or len(c) < 17 or not c[3].strip(): continue
        sta.setdefault((c[0].strip(), c[1].strip()), set()).add((c[2].strip().replace("--", ""), c[3].strip()))
    want = []
    for s, c in sta.items():
        if s in have: continue
        for pr in PRI:
            m = [x for x in c if re.fullmatch(pr, x[1])]
            if m: lo = min((x[0] for x in m), key=lambda v: (LOC.index(v) if v in LOC else 99, v)); want += [(*s, *x) for x in m if x[0] == lo]; break
    n = 0; new = set(); W = f"{O}/{fam}/waveforms/{i}"
    for net in sorted({w[0] for w in want}):                                                                              # one network at a time: a closed network refuses the whole request (403)
      w_ = [w for w in want if w[0] == net]
      for k in range(0, len(w_), 60):
        if (p, net) in dead: break
        body = "".join(f"{w[0]} {w[1]} {w[2] or '--'} {w[3]} {t0.isoformat()} {t1.isoformat()}\n" for w in w_[k:k + 60])
        try: b = http(p, f"{base}/fdsnws/dataselect/1/query", body.encode())
        except RuntimeError as e:
            if str(e) not in ("HTTP 401", "HTTP 403"): raise
            dead[p, net] = 1; print(f"  {p}: network {net} is closed", flush=True); break
        if not b: continue
        st = read(io.BytesIO(b), format="MSEED"); st.merge(method=-1); ids = [x.id for x in st]
        for tr in st:
            if ids.count(tr.id) > 1 or tr.stats.npts * tr.stats.delta < .95 * (t1 - t0): continue                        # gaps or too short: as in the mass downloader
            os.makedirs(W, exist_ok=True); tr.write(f"{W}/{tr.id}__{t0.strftime('%Y%m%dT%H%M%SZ')}__{t1.strftime('%Y%m%dT%H%M%SZ')}.mseed", format="MSEED"); n += 1; new.add(tuple(tr.id.split(".")[:2]))
    need = [s for s in new if not any(os.path.exists(f"{r}/stations/{s[0]}.{s[1]}.xml") for r in (M, O))]
    for s in need:
        x = http(p, f"{base}/fdsnws/station/1/query?level=response&format=xml&network={s[0]}&station={s[1]}&channel={CH}")
        if x: open(f"{O}/stations/{s[0]}.{s[1]}.xml", "wb").write(x)
    open(mark, "w").write(f"{len(sta)} {len(want)} {n}\n"); return len(sta), len(want), n
def centre(p, E):
    tot = [0, 0]; bad = []
    for ev in E:
        if len(bad) >= 3 and tot[0] == 0: bad.append(ev["id"]); continue                                                    # silent from the start: do not wait for every event
        try: r = one(p, ev); tot[0] += 1; tot[1] += r[2] if r else 0
        except Exception as e: bad.append(ev["id"]); print(f"  {p} {ev['id']}: {e}", flush=True)
    return p, tot, bad
os.makedirs(f"{O}/stations", exist_ok=True); os.makedirs(f"{O}/{fam}/done", exist_ok=True); E = {r["id"]: r for r in csv.DictReader(open(f"{M}/{fam}/events.csv")) if a <= r["time"][:10] < z and os.path.isdir(f"{M}/{fam}/waveforms/{r['id']}")}
E = [E[k] for k in sorted(E)][:nmax]; print(f"{fam} {a} {z}: {len(E)} events, centres {' '.join(prov)}", flush=True); miss = 0
for p, tot, bad in ThreadPoolExecutor(len(prov) or 1).map(lambda p: centre(p, E), prov): miss += len(bad); print(f"{p}: {tot[0]} events answered, {tot[1]} new traces, {len(bad)} events still missing", flush=True)
print("END missing", miss)
