"""Phase families for CMB precursor envelopes (shared by download and preprocessing).

Distances, windows and bands are first guesses; tune after looking at data.
Windows are relative to the reference arrival predicted in each 1-D model.
"""

PHASE_FAMILIES = {
    # name: reference phase(s) for TauP, distance range (deg), window (s), band (Hz), channels
    "PKP": dict(ref=["PKIKP"], dist=(118.0, 145.0), win=(-40.0, 20.0),
                band=(0.5, 2.0), channels="BHZ,HHZ"),
    # PKKPdf (TauP name PKIKKIKP) as reference: PKKPbc/ab only exist beyond
    # ~84 deg in PREM (~77 deg in ak135), PKKPdf exists over the whole range.
    "PKKP": dict(ref=["PKIKKIKP"], dist=(60.0, 95.0), win=(-60.0, 20.0),
                 band=(0.5, 2.0), channels="BHZ,HHZ"),
    "PcP": dict(ref=["PcP"], dist=(5.0, 30.0), win=(-20.0, 30.0),
                band=(0.5, 1.5), channels="BHZ,HHZ"),
    "ScP": dict(ref=["ScP"], dist=(30.0, 60.0), win=(-20.0, 30.0),
                band=(0.3, 1.5), channels="BHZ,HHZ"),
    "ScS": dict(ref=["ScS"], dist=(40.0, 80.0), win=(-40.0, 20.0),
                band=(0.05, 0.3), channels="BHZ,BHN,BHE,BH1,BH2,HHZ,HHN,HHE,HH1,HH2", rotate=True),
    # SKS: precursors and companions (SPdKS/SKPdS, ULVZ) mostly at 105-120 deg;
    # starts at 90 deg so that SKS is clearly separated from S.
    "SKS": dict(ref=["SKS"], dist=(90.0, 130.0), win=(-40.0, 30.0),
                band=(0.1, 1.0), channels="BHZ,BHN,BHE,BH1,BH2,HHZ,HHN,HHE,HH1,HH2", rotate=True),
    "SKKS": dict(ref=["SKKS"], dist=(100.0, 140.0), win=(-40.0, 30.0),
                 band=(0.1, 1.0), channels="BHZ,BHN,BHE,BH1,BH2,HHZ,HHN,HHE,HH1,HH2", rotate=True),
}

MODELS = ["prem", "ak135"]

# Extra margin (s) added to the download window on both sides, so that the
# processing taper and filter edge effects stay outside the analysis window,
# and so that the window covers both PREM and ak135 predictions.
DOWNLOAD_PAD = 120.0
