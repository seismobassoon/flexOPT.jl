#!/usr/bin/env python
"""Envelopes with a causal band-pass, for chosen earthquakes (Claude, 2 Jan 2027).   EVENTS="id id ..." python causalEnvelopes.py FAMILY START END DATA OUT
The zero-phase band-pass of make_envelopes.py (and the cosine filter of the response removal) put 1 to 6 % of the peak 3-7 s BEFORE a pulse (0.3-1.5 Hz): a false precursor. Here: gain of the instrument only (no deconvolution), one-pass Butterworth."""
import sys, os; sys.path.insert(0, os.environ.get("PHASES", "/gpfs/users/nobuaki/github/flexOPT.jl/dev/seismology/global/cmbPrecursors/scripts"))
import obspy, download_precursors as Q
T = obspy.Trace; f0 = T.filter; g0 = Q.get_events; chosen = os.environ["EVENTS"].split()
# the phase comes ~2 s after PREM and the filter adds ~0.7 s: window of the S/N test (+-3 s) centred on PREM + 2.5 s. Times of the files: PREM + SHIFT
import make_envelopes as M0
r0 = M0.ref_time; SH = float(os.environ.get("SHIFT", 2.5)); M0.ref_time = lambda *a: None if r0(*a) is None else r0(*a) + SH
def filt(self, type, **o):
    if type == "bandpass": o["zerophase"] = False
    return f0(self, type, **o)
T.filter = filt; T.remove_response = lambda self, inventory=None, **o: self.remove_sensitivity(inventory)
Q.get_events = lambda a: [e for e in g0(a) if e["id"] in chosen]
exec(compile(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "envAgain.py")).read(), "envAgain.py", "exec"))
