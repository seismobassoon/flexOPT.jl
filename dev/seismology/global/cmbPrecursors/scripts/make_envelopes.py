#!/usr/bin/env python
"""Turn downloaded waveforms into precursor waveforms and envelopes, one HDF5 file per event.

For every trace within the family's distance range:
  remove response (velocity), rotate to Z/R/T (families with rotate=True: ScS, SKS, SKKS), band-pass,
  envelope = sqrt(u^2 + H[u]^2), resample, cut the analysis window around the
  reference arrival predicted in each 1-D model (PREM and ak135), and store a
  pre-window noise level for SNR.

Output: <outdir>/<family>/envelopes/<event>.h5, readable from Julia (HDF5.jl):
  /<NET.STA.LOC.CHA>/wav_<model>   band-passed velocity waveform in the window
  /<NET.STA.LOC.CHA>/env_<model>   its envelope (both float32, 10 Hz)
  attributes: distance, azimuth, back_azimuth, t_ref_<model> (s after origin),
              t0_rel, dt, snr, noise_rms, peak_ref_<model>, station lat/lon/elev.
Quality check: traces whose main-phase peak / pre-window noise RMS (on the
band-passed waveform) is below --min-snr (default 3) are dropped.
Envelopes are NOT normalised here; keep absolute values and normalise in the
inversion (e.g. by the reference-phase peak, stored as peak_ref).

    python make_envelopes.py --family PKP --outdir /gpfs/scratch/$USER/cmb_precursors
"""
import argparse
import csv
import glob
import os
import traceback

import h5py
import numpy as np
from obspy import UTCDateTime, read, read_inventory
from obspy.geodetics import gps2dist_azimuth, kilometers2degrees
from obspy.signal.filter import envelope
from obspy.taup import TauPyModel

from phases import MODELS, PHASE_FAMILIES

_TAUP = {m: TauPyModel(model=m) for m in MODELS}
OUT_SAMPLING_HZ = 10.0  # envelopes are smooth; >= 2.5x the band's upper corner
PEAK_HALF_WIDTH = 3.0   # s, window around the reference arrival for peak_ref


def ref_time(family, depth_km, dist_deg, model):
    arr = _TAUP[model].get_travel_times(source_depth_in_km=depth_km,
                                        distance_in_degree=dist_deg,
                                        phase_list=PHASE_FAMILIES[family]["ref"])
    return arr[0].time if arr else None


def load_inventory(station_dir):
    inv = None
    for f in glob.glob(os.path.join(station_dir, "*.xml")):
        try:
            i = read_inventory(f)
        except Exception as exc:  # broken StationXML: skip, report
            print(f"  bad StationXML {os.path.basename(f)}: {exc}")
            continue
        inv = i if inv is None else inv + i
    return inv


def process_event(ev, family, root, inv, out_path, min_snr=3.0):
    fam = PHASE_FAMILIES[family]
    wdir = os.path.join(root, "waveforms", ev["id"])
    files = glob.glob(os.path.join(wdir, "*.mseed"))
    if not files:
        return 0
    st = read(os.path.join(wdir, "*.mseed"))
    st.merge(fill_value=None)
    st = st.split()  # drop gappy parts instead of filling them
    origin = UTCDateTime(ev["time"])
    fmin, fmax = fam["band"]
    # channels too slow for the band (e.g. 1 Hz data under a BH code) cannot be filtered: leave them out
    st.traces = [tr for tr in st if 0.45 * tr.stats.sampling_rate > fmax]

    st.detrend("demean")
    st.detrend("linear")
    st.taper(0.05)
    # trace by trace: a failure inside st.remove_response(...) would leave the traces before it already
    # corrected, and a second pass would remove their response twice (amplitudes ~1e9 too small)
    good = []
    for tr in st:
        pre_filt = (0.5 * fmin, fmin, fmax, min(2.0 * fmax, 0.45 * tr.stats.sampling_rate))
        try:
            tr.remove_response(inventory=inv, output="VEL", pre_filt=pre_filt,
                               zero_mean=False, taper=False)
            good.append(tr)
        except Exception:
            pass
    print(f"  {ev['id']}: response removed for {len(good)} of {len(st)} traces")
    st.traces = good

    if fam.get("rotate", False):
        st.rotate("->ZNE", inventory=inv)

    n_written = 0
    with h5py.File(out_path, "w") as h5:
        h5.attrs.update(dict(event=ev["id"], origin=str(origin), lat=ev["lat"],
                             lon=ev["lon"], depth_km=ev["depth_km"],
                             mag=ev["mag"], family=family,
                             band=np.array(fam["band"]),
                             window=np.array(fam["win"])))
        # group by station so the horizontals can be rotated to R/T
        for key in sorted({(tr.stats.network, tr.stats.station, tr.stats.location)
                           for tr in st}):
            net, sta, loc = key
            sub = st.select(network=net, station=sta, location=loc)
            try:
                coords = inv.get_coordinates(sub[0].id, sub[0].stats.starttime)
            except Exception:
                continue
            dist_m, az, baz = gps2dist_azimuth(ev["lat"], ev["lon"],
                                               coords["latitude"], coords["longitude"])
            dist = kilometers2degrees(dist_m / 1000.0)
            if not fam["dist"][0] <= dist <= fam["dist"][1]:
                continue
            if fam.get("rotate", False):
                try:
                    sub.rotate("NE->RT", back_azimuth=baz)
                except Exception:
                    pass  # keep whatever components exist
            t_ref = {m: ref_time(family, ev["depth_km"], dist, m) for m in MODELS}
            if any(v is None for v in t_ref.values()):
                continue
            for raw in sub:
                wav = raw.copy()
                wav.filter("bandpass", freqmin=fmin, freqmax=fmax, corners=4,
                           zerophase=True)
                env = wav.copy()
                env.data = envelope(env.data)
                for tr in (wav, env):
                    tr.filter("lowpass", freq=0.4 * OUT_SAMPLING_HZ, zerophase=True)
                    tr.resample(OUT_SAMPLING_HZ)

                # quality: main-phase peak over pre-window noise, on the waveform.
                # Bad S/N -> ciao.
                tp = origin + t_ref[MODELS[0]]
                pk = wav.slice(tp - PEAK_HALF_WIDTH, tp + PEAK_HALF_WIDTH)
                nz = wav.slice(wav.stats.starttime + 10.0,
                               tp + fam["win"][0] - 10.0)
                if pk.stats.npts == 0 or nz.stats.npts < 10:
                    continue
                noise = float(np.sqrt(np.mean(nz.data ** 2)))
                snr = float(np.abs(pk.data).max()) / noise if noise > 0 else np.inf
                if snr < min_snr:
                    continue

                g = h5.create_group(wav.id)
                ok = False
                for m in MODELS:
                    t0 = origin + t_ref[m] + fam["win"][0]
                    t1 = origin + t_ref[m] + fam["win"][1]
                    cut_e = env.slice(t0, t1)
                    cut_w = wav.slice(t0, t1)
                    if cut_e.stats.npts < 0.95 * (t1 - t0) * OUT_SAMPLING_HZ:
                        continue
                    g.create_dataset(f"env_{m}", data=cut_e.data.astype(np.float32))
                    g.create_dataset(f"wav_{m}", data=cut_w.data.astype(np.float32))
                    g.attrs[f"t_ref_{m}"] = t_ref[m]
                    pke = env.slice(origin + t_ref[m] - PEAK_HALF_WIDTH,
                                    origin + t_ref[m] + PEAK_HALF_WIDTH)
                    g.attrs[f"peak_ref_{m}"] = (float(pke.data.max())
                                                if pke.stats.npts else np.nan)
                    ok = True
                if not ok:
                    del h5[wav.id]
                    continue
                g.attrs["snr"] = snr
                g.attrs["noise_rms"] = noise
                g.attrs.update(dict(distance=dist, azimuth=az, back_azimuth=baz,
                                    t0_rel=fam["win"][0], dt=1.0 / OUT_SAMPLING_HZ,
                                    stlat=coords["latitude"], stlon=coords["longitude"],
                                    stelev=coords["elevation"]))
                n_written += 1
    return n_written


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--family", required=True, choices=sorted(PHASE_FAMILIES))
    p.add_argument("--outdir", required=True)
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--min-snr", type=float, default=3.0,
                   help="drop traces whose main-phase peak / noise RMS is below this")
    args = p.parse_args()

    root = os.path.join(args.outdir, args.family)
    inv = load_inventory(os.path.join(args.outdir, "stations"))
    if inv is None:
        raise SystemExit("no StationXML found; run download_precursors.py first")
    os.makedirs(os.path.join(root, "envelopes"), exist_ok=True)
    with open(os.path.join(root, "events.csv")) as f:
        events = list(csv.DictReader(f))
    for ev in events:
        ev["lat"], ev["lon"] = float(ev["lat"]), float(ev["lon"])
        ev["depth_km"], ev["mag"] = float(ev["depth_km"]), float(ev["mag"])
        out = os.path.join(root, "envelopes", ev["id"] + ".h5")
        if os.path.exists(out) and not args.overwrite:
            continue
        part = out + ".part"  # renamed when complete, so an interrupted event is redone
        try:
            n = process_event(ev, args.family, root, inv, part, args.min_snr)
        except Exception:
            print(f"{ev['id']}: FAILED, going on with the next event")
            traceback.print_exc()
            continue
        if os.path.exists(part):
            os.replace(part, out)
        print(f"{ev['id']}: {n} envelopes")


if __name__ == "__main__":
    main()
