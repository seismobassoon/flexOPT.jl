#!/usr/bin/env python
"""Completes a half-year of one family (Claude, 1 Jan 2027).   python finishHalfYear.py FAMILY START END OUT [max_events]
Same windows, channels (phases.py) and folders as download_precursors.py: the mass downloader asks only for what is not there yet, so this adds the horizontals of SKS, SKKS and ScS to events that have the vertical only,
and the events left by a task stopped by its time limit. events.csv is not touched (the next task may be writing it). Then the envelopes of these events are made again, if anything new came.
DONEDIR (folder): remembers the events done (done_FAMILY_START.txt: id, files before, files after; ENV id); MAXH (hours, 36): no new event after that, envelopes, exit 3 if events are left: the next job goes on from there."""
import sys, os, glob, time, resource, multiprocessing as mp; C = mp.get_context("fork")
S = os.environ.get("PHASES", "/gpfs/users/nobuaki/github/flexOPT.jl/dev/seismology/global/cmbPrecursors/scripts"); sys.path.insert(0, S)
import argparse, make_envelopes as M
from download_precursors import get_events, time_bounds
from phases import PHASE_FAMILIES, DOWNLOAD_PAD
from obspy.clients.fdsn.mass_downloader import CircularDomain, MassDownloader, Restrictions
fam, a, z, out = sys.argv[1:5]; nmax = int(sys.argv[5]) if len(sys.argv) > 5 else 10 ** 6; F = PHASE_FAMILIES[fam]; root = f"{out}/{fam}"
E = get_events(argparse.Namespace(event_provider="USGS", start=a, end=z, minmag=6.0, mindepth=None, maxdepth=None))[:nmax]; print(f"{fam} {a} {z}: {len(E)} events", flush=True); mdl = MassDownloader(); new = []; T0 = time.time(); MAXH = float(os.environ.get("MAXH", "36")); left = 0
DF = f"{os.environ['DONEDIR']}/done_{fam}_{a}.txt" if os.environ.get("DONEDIR") else None; R = [l.split() for l in open(DF)] if DF and os.path.exists(DF) else []; before = {x[0]: x for x in R if x[0] != "ENV"}; enved = {x[1] for x in R if x[0] == "ENV"}
def note(*x):
    if DF: print(*x, file=open(DF, "a", buffering=1))
for ev in E:
    tb = time_bounds(fam, ev["depth_km"])
    if tb is None: continue
    if ev["id"] in before:
        if ev["id"] not in enved and int(before[ev["id"]][2]) > int(before[ev["id"]][1]): new.append(ev)
        continue
    if time.time() - T0 > MAXH * 3600: left += 1; continue
    w = f"{root}/waveforms/{ev['id']}"; n0 = len(glob.glob(w + "/*.mseed")); t0, t1 = tb[0] + F["win"][0] - DOWNLOAD_PAD, tb[1] + F["win"][1] + DOWNLOAD_PAD; c = time.time()
    mdl.download(CircularDomain(latitude=ev["lat"], longitude=ev["lon"], minradius=F["dist"][0], maxradius=F["dist"][1]),
                 Restrictions(starttime=ev["time"] + t0, endtime=ev["time"] + t1, channel_priorities=F["channels"].split(","), location_priorities=["", "00", "10", "01", "20", "02"], reject_channels_with_gaps=True,
                              minimum_length=0.95, minimum_interstation_distance_in_m=0.0, sanitize=True), mseed_storage=w, stationxml_storage=f"{out}/stations", threads_per_client=3)
    n1 = len(glob.glob(w + "/*.mseed")); print(f"DONE {ev['id']}: {n0} -> {n1} traces, {time.time() - c:.0f} s", flush=True); note(ev["id"], n0, n1)
    if n1 > n0 or not os.path.exists(f"{root}/envelopes/{ev['id']}.h5"): new.append(ev)
if new and F.get("rotate"):
    inv = M.load_inventory(f"{out}/stations"); os.makedirs(f"{root}/envelopes", exist_ok=True)
    for ev in new:
        o = f"{root}/envelopes/{ev['id']}.h5"; p = o + ".partF"; e = dict(ev, time=str(ev["time"]))
        def child():
            n = M.process_event(e, fam, root, inv, p)
            if os.path.exists(p): os.replace(p, o)
            print(f"ENV {ev['id']}: {n} envelopes ({resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.1f} GB)", flush=True)
        q = C.Process(target=child); q.start(); q.join()          # its own process: a kill (memory) loses this earthquake only
        if q.exitcode: print("FAILED", ev["id"], "process ended with", q.exitcode, flush=True); note("ENV", ev["id"], "failed")
        else: note("ENV", ev["id"])
print("END", fam, a, z, "events left:", left); sys.exit(3 if left else 0)
