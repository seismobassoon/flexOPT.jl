#!/usr/bin/env python
"""Makes the envelopes of one family again in parallel (Claude, 1 Jan 2027).   python envAgain.py FAMILY START END DATA OUT [all|horizontals|missing]
Waveforms and stations from DATA (.../cmb_precursors_all/FAMILY), events.csv of DATA or the list of USGS, envelopes into OUT. "horizontals": only events that have horizontal files already; "missing": only events without envelopes in OUT. Cores: SLURM_CPUS_PER_TASK."""
import sys, os, glob, argparse, multiprocessing as mp
S = os.environ.get("PHASES", "/gpfs/users/nobuaki/github/flexOPT.jl/dev/seismology/global/cmbPrecursors/scripts"); sys.path.insert(0, S)
import make_envelopes as M
from download_precursors import get_events
fam, a, z, data, out = sys.argv[1:6]; hor = sys.argv[6:] == ["horizontals"]; mis = sys.argv[6:] == ["missing"]; root = f"{data}/{fam}"
def one(ev):
    o = f"{out}/{ev['id']}.h5"; p = o + ".partA"
    try: n = M.process_event(dict(ev, time=str(ev["time"])), fam, root, inv, p)
    except Exception as x: return f"FAILED {ev['id']} {x}"
    if os.path.exists(p): os.replace(p, o)
    return f"ENV {ev['id']}: {n} envelopes"
E = get_events(argparse.Namespace(event_provider="USGS", start=a, end=z, minmag=6.0, mindepth=None, maxdepth=None))
E = [e for e in E if not (mis and os.path.exists(f"{out}/{e['id']}.h5")) and glob.glob(f"{root}/waveforms/{e['id']}/*[NE12]__*" if hor else f"{root}/waveforms/{e['id']}/*.mseed")]; print(len(E), "events", flush=True); os.makedirs(out, exist_ok=True)
st = {".".join(os.path.basename(f).split(".")[:2]) for e in E for f in glob.glob(f"{root}/waveforms/{e['id']}/*.mseed")}
load = lambda l: [M.read_inventory(f) for f in l if os.path.exists(f)]
inv = None
for x in sorted(st):
    try: i = M.read_inventory(f"{data}/stations/{x}.xml")
    except Exception: continue
    inv = i if inv is None else inv + i
print(len(st), "stations", flush=True)
with mp.get_context("fork").Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", 1))) as P:
    for r in P.imap_unordered(one, E): print(r, flush=True)
print("END", fam, a, z)
