#!/usr/bin/env python
"""Download Hi-net continuous data around the events already listed by
download_precursors.py (same family, same windows), with HinetPy.

Credentials are read from the environment, never from this file:

    export HINET_USER=...    # set in your Stella shell, e.g. in a chmod 600 file
    export HINET_PASS=...    # that you `source`; do not commit or share it

    python download_hinet.py --family PKP --outdir /gpfs/scratch/$USER/cmb_precursors

Needs the win32 tools (catwin32, win2sac_32) on PATH: see
https://seisman.github.io/HinetPy/ (installation section).

Output per event: <outdir>/<family>/hinet/<event>/ with SAC files (counts)
and SAC_PZ response files. Hi-net times are JST (UTC+9); conversion is done here.
Hi-net stations are short-period (1 Hz geophones): fine for the ~1 Hz
P-phase families, not for the ScS band.
"""
import argparse
import csv
import math
import os

from HinetPy import Client, win32
from obspy import UTCDateTime

from phases import PHASE_FAMILIES

JST = 9 * 3600.0


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--family", required=True, choices=sorted(PHASE_FAMILIES))
    p.add_argument("--outdir", required=True)
    p.add_argument("--code", default="0101", help="0101 = Hi-net, 0103 = F-net")
    args = p.parse_args()

    if args.family == "ScS" and args.code == "0101":
        print("warning: Hi-net short-period sensors are not suited to the ScS band")

    user, password = os.environ.get("HINET_USER"), os.environ.get("HINET_PASS")
    if not user or not password:
        raise SystemExit("set HINET_USER and HINET_PASS in the environment")
    client = Client(user, password)

    fam = PHASE_FAMILIES[args.family]
    root = os.path.join(args.outdir, args.family)
    with open(os.path.join(root, "events.csv")) as f:
        events = list(csv.DictReader(f))

    seen = set()
    for ev in events:
        if ev["id"] in seen:
            continue
        seen.add(ev["id"])
        evdir = os.path.join(root, "hinet", ev["id"])
        if os.path.isdir(evdir) and any(n.endswith(".SAC") for n in os.listdir(evdir)):
            continue
        os.makedirs(evdir, exist_ok=True)
        # only stations in the family's distance range from this event
        client.select_stations(args.code, latitude=float(ev["lat"]),
                               longitude=float(ev["lon"]),
                               minradius=fam["dist"][0], maxradius=fam["dist"][1])
        origin = UTCDateTime(ev["time"])
        t0 = origin + float(ev["t_start_s"])
        t1 = origin + float(ev["t_end_s"])
        start_jst = UTCDateTime(t0 + JST)
        start_jst = UTCDateTime(start_jst.year, start_jst.month, start_jst.day,
                                start_jst.hour, start_jst.minute)  # floor to minute
        span = int(math.ceil((t1 + JST - start_jst) / 60.0))
        try:
            data, ctable = client.get_continuous_waveform(
                args.code, start_jst.datetime, span, outdir=evdir)
        except Exception as exc:
            print(f"{ev['id']}: request failed ({exc})")
            continue
        if data is None:
            print(f"{ev['id']}: no stations in range or no data")
            continue
        win32.extract_sac(data, ctable, outdir=evdir)
        win32.extract_sacpz(ctable, outdir=evdir)
        print(f"{ev['id']}: JST {start_jst} + {span} min -> {evdir}")


if __name__ == "__main__":
    main()
