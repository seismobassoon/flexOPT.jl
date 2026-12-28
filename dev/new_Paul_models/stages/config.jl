# dev/new_Paul_models/stages/config.jl -- edit freely, re-read on every run
PAUL_GRID_N = 701            # Cartesian pixels across the disk
PAUL_SEAM_BLEND_DEG = 0.0    # 0 = raw StagYY data (batchStagYY default elsewhere is 2°)
PAUL_SKIP_CODES = String[]   # e.g. ["phs11"] to skip some files

# Pseudo nₑ (figure <snap>_01_electron_density): end-member compositions of
# Paul's runs (mol%, NCFMAS, from Paul 2026-11-15) -> Yₑ = Σ xᵢZᵢ / Σ xᵢAᵢ
# (harzburgite 0.495573, basalt 0.495049). bs is a MASS fraction (Paul).
PAUL_COMP_HZ = Dict("SiO2" => 36.8777, "MgO" => 55.9288, "FeO" => 5.9150,
    "CaO" => 0.5749, "Al2O3" => 0.7017, "Na2O" => 0.0019)
PAUL_COMP_MORB = Dict("SiO2" => 47.5554, "MgO" => 20.5098, "FeO" => 7.3961,
    "CaO" => 14.3570, "Al2O3" => 9.5499, "Na2O" => 0.6318)
PAUL_YE_HZ = yeFromMolPercent(PAUL_COMP_HZ)
PAUL_YE_MORB = yeFromMolPercent(PAUL_COMP_MORB)
PAUL_BS_IS_VOLUME = false     # bs is a mass fraction
PAUL_DRHO_MORB = 0.02         # only used if PAUL_BS_IS_VOLUME = true
@printf("Yₑ harzburgite = %.6f, basalt = %.6f\n", PAUL_YE_HZ, PAUL_YE_MORB)

# ---- synthetics (step `synthetics`) and phase windows (step `phases`) --------
# FD3 whole-Earth 2-D P-SV disk (as scripts/earth2D_StagYY_neutrino_seismo.jl).
SEISMO = (
    dx = 10e3,                 # m
    period = 30.0,             # s, moment-rate spectrum exp(−(f T)²)
    duration = 2400.0,         # s
    cfl = 0.38,
    surfaceDamping = 2e-3,     # per-step damping on the outermost material cells only
    outputSampling = 1.0,      # s
    snapshotTimes = (300.0, 600.0, 900.0, 1200.0),
    mohoRadius = 6346.6e3,     # LID above (no crust, no ocean)
    clip = 0.10,               # |δlnV|, |δlnρ| ≤ clip
    sourceDepth = 200e3,       # m, every source
    M0 = 1e15,                 # N m per m of out-of-plane length (linear: only a scale)
    dip = 45.0, slip = :thrust,# in-plane dip-slip: Mrr = M0, Mtt = −M0, Mrt = 0 for 45° thrust
    receiverStepDeg = 2.0,     # stations every 2° all around (180 stations)
    receiverDepth = 20e3,      # = 2 dx, below the staircase surface
)
SEISMO_MODELS = [(model = "G1m20_sb11", snap = "03140"), (model = "G1m20_sb21", snap = "03240")]
# sources: station angle φ (°) of the epicentre; 0 north, 90 east (+x), 180 south, 270 west
SEISMO_SOURCE_ANGLES = Dict(:north => 0.0, :east => 90.0, :south => 180.0, :west => 270.0)
SEISMO_POLES = (:north, :east, :south, :west)
SEISMO_CACHE_DIR = joinpath("dev", "new_Paul_models")     # data/dev/new_Paul_models/*.jld2

# Phases (names of dev/raytheory/lib/rayPhases.jl). Last leg P -> vertical
# component, last leg S -> horizontal (radial, SV: no SH in 2-D P-SV).
SEISMO_PHASES = ["P", "pP", "PcP", "PP", "PKP", "PKIKP", "S", "sS", "ScS", "SKS", "SS"]
SEISMO_WINDOW = (pre = 25.0, post = 45.0, maxLag = 15.0)  # s around the PREM time
SEISMO_SECTION_PHASES = ["P", "pP", "PcP", "PP", "PKP", "S", "sS", "ScS", "SKS", "SS"]

# record sections (wiggles): every `every`-th station, trace / max|PREM trace| × gain, clipped
SEISMO_SECTION = (gain = 3.0, clip = 1.2, every = 2)          # section_overlay_*: all stations, 3 models + ray curves
SEISMO_ANR = (everyDeg = 6.0, tRef = 1500.0, clip = 1.6, tmax = 2400.0)  # section_* (ANR-2027 style)

# ---- features (step `features`): which measurement separates sb11 from sb21?
FEATURES = (
    phases = SEISMO_PHASES,     # PREM-predicted phase windows [t − pre, t + post]
    pre = 25.0, post = 45.0,
    slideStart = 200.0, slideStep = 200.0, slideLength = 200.0,  # fixed windows over the record
    maxLag = 15.0,              # s, cross-correlation search
    noiseLevel = 0.05,          # noise rms / rms of the whole PREM trace (station, component)
    nReal = 20,                 # noise realisations per trace
    zThreshold = 2.0,           # |z| > 2: station distinguishes the two models
    seed = 20261115,
    # coda after each phase window: [t_PREM + post, + codaLength]
    codaLength = 150.0, codaThreshold = 0.2, codaMinSep = 15.0,   # s, × phase envelope peak, s
    # phase pairs: amplitude ratio and differential delay at the same station
    # features drawn for every model incl. PREM, per phase (vs φ and as distributions)
    showFeatures = (:kurtosis, :codaCount, :lnRMS, :centroidFreq),
    showPhases = ["P", "PcP", "PP", "S", "ScS", "SKS", "SS"],
    pairs = [("ScS", "S"), ("PcP", "P"), ("SKS", "S"), ("SS", "S"), ("PP", "P"), ("sS", "S"), ("pP", "P"), ("PKIKP", "PKP")],
)

# ---- neutrinos (step `neutrinos`): detectors at the surface at SEISMO_SOURCE_ANGLES
NU = (
    binning = (energies = logrange(1.0, 100.0, 200), cosθgrid = range(-1.0, 0.0, 400)),  # = notebook (cached flux)
    Δbaseline = 50e3,          # m, path segments
    detectorDepth = 2.5e3,     # m
    massKg = 20.0e9,           # perfect detector, 20 Mt
    years = 1.0,               # Δχ² scales with mass × years
    yeCore = 0.466, yeMantle = 0.4955,        # PREM Z/A (core, mantle)
    d670 = 670e3,              # zenith classes: upper / lower mantle / outer / inner core
    energyBands = [(1.0, 3.0), (3.0, 8.0), (8.0, 20.0), (20.0, 100.0)],   # GeV
    coarse = (dlog10E = 0.1, dcos = 0.05, exposureMtYr = 1.0),           # sparse bins as in the ANR figure
)

# ---- OPT5 synthetics (step `synthetics_opt5`, lib/paulOPT5.jl): same disk, models, sources,
# stations as SEISMO, flexOPT OPT5 (famousEquations "2DsismoTimeIsoHeteroSingleForce"),
# explicit lumped predictor–corrector. ENV overrides (feasibility runs; they enter the cache key):
# PAUL_OPT5_DX (km), PAUL_OPT5_DURATION (s), PAUL_OPT5_CFL, PAUL_OPT5_K, PAUL_OPT5_MODELS
# ("PREM,G1m20_sb11_03140,..."), PAUL_OPT5_POLES ("north,east,...").
SEISMO_OPT5 = (
    dx = 1e3 * parse(Float64, get(ENV, "PAUL_OPT5_DX", "20")),   # m (FD3: 10 km)
    duration = parse(Float64, get(ENV, "PAUL_OPT5_DURATION", string(SEISMO.duration))),
    cfl = parse(Float64, get(ENV, "PAUL_OPT5_CFL", "0.30")),     # dt = cfl dx / (√2 vp_max (1 + clip))
    corrections = parse(Int, get(ENV, "PAUL_OPT5_K", "4")),      # corrections per step (ghost: 4, lumped corrector)
    models = split(get(ENV, "PAUL_OPT5_MODELS", "PREM,G1m20_sb11_03140,G1m20_sb21_03240"), ','),
    poles = Symbol.(split(get(ENV, "PAUL_OPT5_POLES", "north,east,south,west"), ',')),
    coreVs = parse(Float64, get(ENV, "PAUL_OPT5_CORE_VS", "0")),   # km/s floor of vs where vs = 0 (outer core); 0 = fluid
    cmbTaper = parse(Float64, get(ENV, "PAUL_OPT5_CMB_TAPER", "1")),  # σ/dx of the Gaussian smoothing of μ across the CMB and ICB; 0 = sharp (unstable)
    surface = Symbol(get(ENV, "PAUL_OPT5_SURFACE", "ghost")),        # ghost (cut circles, u–χ core; default since 20 Dec 2026) | air | cut | zigzag | pinned
    airTaper = parse(Float64, get(ENV, "PAUL_OPT5_AIR_TAPER", "2")), # L/dx of the log-linear air ramp above r = R
    airFactor = parse(Float64, get(ENV, "PAUL_OPT5_AIR_FACTOR", "1e-2")),  # impedance ratio air / LID
    airPad = 12,                                                      # cells of air around the planet
    airDamping = parse(Float64, get(ENV, "PAUL_OPT5_AIR_DAMPING", "0.2")),   # 1/s, velocity damping of the air nodes
    airDampPower = parse(Float64, get(ENV, "PAUL_OPT5_AIR_DAMP_POWER", "0")),  # node rate γ (1 − w(r))^p
)
