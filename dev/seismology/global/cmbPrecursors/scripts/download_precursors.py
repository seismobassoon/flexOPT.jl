#!/usr/bin/env python
"""Download raw waveforms for CMB precursor envelope work (ObsPy mass downloader).

One phase family per run (see phases.py). For each event, the download window is
event-relative and covers the reference arrival over the whole distance range,
in both PREM and ak135, plus DOWNLOAD_PAD seconds on each side.

Run on Stella as a Slurm job (not on a login node), e.g.

    python download_precursors.py --family PKP --start 2010-01-01 --end 2011-01-01 \
        --outdir /gpfs/scratch/$USER/cmb_precursors

Splitting by year keeps each job short and restartable: the mass downloader
skips files that already exist.
"""
import argparse
import csv
import os

import numpy as np
from obspy import UTCDateTime
from obspy.clients.fdsn import Client
from obspy.clients.fdsn.mass_downloader import (CircularDomain, MassDownloader,
                                                Restrictions)
from obspy.taup import TauPyModel

from phases import DOWNLOAD_PAD, MODELS, PHASE_FAMILIES

_TAUP = {m: TauPyModel(model=m) for m in MODELS}


def time_bounds(family, depth_km, step_deg=1.0):
    """Earliest and latest reference-arrival time (s after origin) over the
    family's distance range, in all models. Returns (tmin, tmax) or None."""
    fam = PHASE_FAMILIES[family]
    d0, d1 = fam["dist"]
    times = []
    for dist in np.arange(d0, d1 + 1e-6, step_deg):
        for model in _TAUP.values():
            arr = model.get_travel_times(source_depth_in_km=depth_km,
                                         distance_in_degree=float(dist),
                                         phase_list=fam["ref"])
            if arr:
                times.append(arr[0].time)
    if not times:
        return None
    return min(times), max(times)


def get_events(args):
    client = Client(args.event_provider)
    cat = client.get_events(starttime=UTCDateTime(args.start),
                            endtime=UTCDateTime(args.end),
                            minmagnitude=args.minmag,
                            mindepth=args.mindepth,
                            maxdepth=args.maxdepth,
                            orderby="time-asc")
    events = []
    for ev in cat:
        o = ev.preferred_origin() or ev.origins[0]
        m = ev.preferred_magnitude() or ev.magnitudes[0]
        evid = o.time.strftime("%Y%m%dT%H%M%S")
        events.append(dict(id=evid, time=o.time, lat=o.latitude,
                           lon=o.longitude, depth_km=(o.depth or 0.0) / 1000.0,
                           mag=m.mag, magtype=m.magnitude_type or ""))
    return events


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--family", required=True, choices=sorted(PHASE_FAMILIES))
    p.add_argument("--start", required=True, help="e.g. 2010-01-01")
    p.add_argument("--end", required=True, help="e.g. 2011-01-01")
    p.add_argument("--minmag", type=float, default=6.0)
    p.add_argument("--mindepth", type=float, default=None, help="km")
    p.add_argument("--maxdepth", type=float, default=None, help="km")
    p.add_argument("--outdir", required=True)
    p.add_argument("--event-provider", default="USGS")
    p.add_argument("--providers", default=None,
                   help="comma-separated FDSN providers; default: all known to ObsPy")
    p.add_argument("--dry-run", action="store_true",
                   help="list events and windows, download nothing")
    args = p.parse_args()

    fam = PHASE_FAMILIES[args.family]
    root = os.path.join(args.outdir, args.family)
    os.makedirs(root, exist_ok=True)

    events = get_events(args)
    print(f"{len(events)} events, family {args.family}")

    providers = args.providers.split(",") if args.providers else None
    mdl = None if args.dry_run else MassDownloader(providers=providers)

    catalog_path = os.path.join(root, "events.csv")
    new_file = not os.path.exists(catalog_path)
    with open(catalog_path, "a", newline="") as fcat:
        w = csv.writer(fcat)
        if new_file:
            w.writerow(["id", "time", "lat", "lon", "depth_km", "mag", "magtype",
                        "t_start_s", "t_end_s"])
        for ev in events:
            tb = time_bounds(args.family, ev["depth_km"])
            if tb is None:
                print(f"  {ev['id']}: no {fam['ref']} arrival, skipped")
                continue
            t0 = tb[0] + fam["win"][0] - DOWNLOAD_PAD
            t1 = tb[1] + fam["win"][1] + DOWNLOAD_PAD
            w.writerow([ev["id"], str(ev["time"]), ev["lat"], ev["lon"],
                        ev["depth_km"], ev["mag"], ev["magtype"],
                        round(t0, 1), round(t1, 1)])
            print(f"  {ev['id']} M{ev['mag']:.1f} {ev['depth_km']:.0f} km: "
                  f"origin+{t0:.0f} to +{t1:.0f} s")
            if args.dry_run:
                continue
            domain = CircularDomain(latitude=ev["lat"], longitude=ev["lon"],
                                    minradius=fam["dist"][0],
                                    maxradius=fam["dist"][1])
            restr = Restrictions(
                starttime=ev["time"] + t0, endtime=ev["time"] + t1,
                channel_priorities=fam["channels"].split(","),
                location_priorities=["", "00", "10", "01", "20", "02"],
                reject_channels_with_gaps=True,
                minimum_length=0.95,
                minimum_interstation_distance_in_m=0.0,
                sanitize=True)
            mdl.download(domain, restr,
                         mseed_storage=os.path.join(root, "waveforms", ev["id"]),
                         stationxml_storage=os.path.join(args.outdir, "stations"),
                         threads_per_client=3)


if __name__ == "__main__":
    main()
