# dev/forWenche/config_example.jl -- copy this file, edit the values, and pass it with --config=
# Everything the kernels depend on is here.  Changing a value marked [SGT] means computing the
# SGTs again (step 1); changing any other value only means computing A again (step 2).
(
    # ---- files
    pairsFile = joinpath(@__DIR__, "pairs_template.csv"),   # one line per measurement
    outDir = joinpath(@__DIR__, "..", "..", "data", "dev", "forWenche", "run1"),   # big disk!

    # ---- 1-D model and operator
    model = "PREM",              # [SGT] any name known to planet1D.getSet1Dmodel!; no ocean layer
    attenuation = true,          # [SGT] complex moduli with the Q of the model (reference 1 Hz)
    scheme = "OPT5",             # [SGT] "OPT3" or "OPT5"
    h = 10.0,                    # [SGT] radial step of the solver (km)

    # ---- filter: EXACTLY the one applied to the data
    filter = (kind = :bandpass,  # :bandpass, :lowpass, :highpass or :none
              fmin = 0.01, fmax = 0.04,   # corner frequencies (Hz)
              poles = 4,         # N of scipy butter / `corners` of obspy / `n` of SAC
              zerophase = true,  # true: forward and backward (obspy zerophase=True, SAC p 2)
              dt = 0.0),         # sampling (s) of the data when they were filtered; 0: analog filter

    # ---- frequencies and length of the synthetics
    sgtFmax = 0.0,               # [SGT] highest frequency (Hz); 0: chosen from the filter (see w0)
    tlen = 2048.0,               # [SGT] length (s); must exceed the end of the last window
    omegaiTlen = 1e-3,           # [SGT] damping that suppresses the wrap-around (keep)

    # ---- source time function and type of record (must match the REFERENCE waveform)
    stf = (kind = :triangle, halfDuration = 0.0),   # s; 0: a step in moment. centred on origin_time
    record = :displacement,      # :displacement, :velocity or :acceleration

    # ---- time window: flat between win_start_s and win_end_s, cosine ramps outside
    ramp = 10.0,                 # s

    # ---- observables and parameters
    amplitude = true,            # also write A_amp for dlnA

    # ---- voxels
    layers = [3480.0, 3530, 3580, 3630, 3730, 3830, 3930, 4030, 4180, 4330, 4480, 4630, 4780,
              4930, 5080, 5230, 5380, 5530, 5701, 5836, 5971, 6151, 6291, 6346.6],   # [SGT] radii (km)
    dlat = vcat(fill(2.0, 10), fill(4.0, 13)),   # deg, one number or one per layer (bottom to top); the longitude
                                 # step follows, for nearly equal areas
    quadR = 2,                   # [SGT] Gauss points per layer (each side of a discontinuity)
    quadKm = 100.0,              # largest distance (km) between the points inside a voxel; keep it
                                 # below the S wavelength at the upper corner frequency (see w0)

    # ---- SGT sampling and source depths
    θstep = 0.25,                # [SGT] deg
    depthStep = 0.0,             # [SGT] round the source depths to this step (km) to share SGTs; 0: no
)
