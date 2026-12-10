# dev/asama_dec2026/stages/config.jl
#
# Every choice of the Asama teaching example, in one place. `asamaCase`
# (tiny | fine) changes the box, the grid and the wavelet; everything else is shared.

# ---------------------------------------------------------------- the volcano and the box
# Asama summit (Kamayama crater). The box is a true Cartesian frame
# (GeoPoints.constructLocalBox): origin at sea level under the summit,
# x east, y north, z = the geocentric radial direction at the summit (up).
ASAMA = (lat=36.4063, lon=138.5231, summit=2568.0)
BOX_AXIS_AZIMUTH = 90.0           # azimuth of x: 90 -> x east, y north, z up

CASES = Dict(
    # regional box: the 4 Hi-net stations within ±25 km (TUMH, MYTH, SMNH, TKSH)
    "tiny" => (dx=1000.0, halfWidth=25e3, depth=15e3, period=6.0, cerjan=15,
               sheetDepth=11e3, sheetTaper=6e3, duration=30.0, lineStep=2e3, freqDx=1000.0),
    # the summit at 500 m: TUMH and MYTH only
    "fine" => (dx=500.0, halfWidth=12e3, depth=10e3, period=3.0, cerjan=16,
               sheetDepth=7e3, sheetTaper=4e3, duration=18.0, lineStep=1e3, freqDx=500.0),
)
cfg = CASES[asamaCase]
dx = cfg.dx
BOX_HALF_WIDTH = cfg.halfWidth
DEPTH_BELOW_SEA_LEVEL = cfg.depth   # every column reaches this depth below sea level
TOPO_MAX = 3.0e3                    # m: room for the summit (2568 m)
VOID_CAP_CELLS = 3                  # void layers above the highest point (cut-cell extension reach + margin)

# ---------------------------------------------------------------- materials (step `model`)
# Three models on the same grid, each one adding a layer of information:
#   A  iasp91           1-D (planet1D :iasp, by radius): ρ, Vp, Vs, Qμ, Qκ
#   B  + CRUST1.0       1° × 1° crust (Laske et al. 2013): Vp, Vs, ρ between the
#                       surface and the CRUST1.0 Moho (bilinear between cell centres)
#   C  + NIED           NIED 3-D Vp, Vs where its confidence ≤ 0.8 (ρ, Q stay from B)
# Q is iasp91's everywhere (neither CRUST1.0 nor NIED has Q).
CRUST1_URL = "https://igppweb.ucsd.edu/~gabi/crust1/crust1.0.tar.gz"
CRUST1_DIR = joinpath(flexopt_root, "data", "crust1.0")      # data/ is git-ignored
niedVelocitySource = DEFAULT_NIED_VELOCITY_SOURCE[]
NIED_CONFIDENCE_MAX = 0.8
TOPO_PRECISION_KM = dx / 1e3        # GMT earth_relief resolution for the material model (15 s here)
AIR = (ρ=0.001, vp=0.314)           # getParamsAndTopo defaults (km/s, g/cm³)
VS_MIN_SOLID = 1.5                  # km/s: slowest solid allowed on the grid (OPT3, ~4 points per λs)
VP_OVER_VS_MIN = 1.6                # keep λ > 0 after the clamp
MODEL_FOR_WAVES = :C                # which model the propagation uses (:A, :B or :C)

# ---------------------------------------------------------------- topography (level set, normals)
# True surface for the cut cells and for SPECFEM3D: GMT earth_relief at ~ dx/4,
# sampled on a local grid every SURFACE_STEP and turned into the box frame
# (h = DEM elevation − altitude of the tangent plane at that point).
SURFACE_PRECISION_KM = 0.1          # -> @earth_relief_03s (90 m), both cases
SURFACE_STEP = dx / 4
SPECFEM_MARGIN = 10e3               # m around the box in SPECFEM3D (Stacey outside)

# ---------------------------------------------------------------- Hi-net (step `stations`)
# Public station list (no login needed): src/seismicStations.jl fetch_nied_stations.
NORMAL_SCALES = [90.0, 500.0, 1000.0, 2000.0]   # m: baselines of the DEM gradient at each station
NORMAL_DEM_ALL_JAPAN = "@earth_relief_15s"      # normals of ALL Hi-net stations (≈ 450 m DEM)

# ---------------------------------------------------------------- cut cells (step `cutcells`)
SECTION_Y = 0.0                     # m: E-W section through the summit for the node maps

# ---------------------------------------------------------------- plane waves (step `wave`)
# Sheet source as dev/japanTrench_nov2026 (stages/planewave_sheet.jl): moment density
# m = M w(x, y) G(z) r(t − t0 − τ) at z = −sheetDepth; P: f = −∇m (curl-free),
# SV: f = ∇m × a (div-free, polarised in the propagation plane). τ = p (x − x_min)
# for propagation towards the east: incoming from the west.
PLANE_WAVES = [
    (name="P", type=:P, incidence=15.0, azimuth=90.0),
    (name="S", type=:SV, incidence=15.0, azimuth=90.0),
]
PW_AMPLITUDE = 1e6                  # Pa: moment density scale (everything is linear in it)
PW_SIGMA_CELLS = 1.0                # Gaussian half-width of the sheet in z (cells)
CERJAN_CELLS = cfg.cerjan
CERJAN_DAMPING = 0.12 / CERJAN_CELLS^2   # gentle ramp (dev/rawil_dec2026, 8 Dec 2026)
# ENV ASAMA_SPONGE = velocity (default, 9 Dec) | cerjan. `cerjan` (Cerjan weights on past displacements in
# the operator) made the box ring after the direct wave (late arrivals ≥ 17 s absent in SPECFEM3D; same
# finding in dev/rawil_dec2026). `velocity`: operator WITHOUT Cerjan weights, and after every step
# u ← u_prev + G (u − u_prev) on the padding nodes, G = exp(−CERJAN_DAMPING·dist²) (as dev/rawil 9 Dec).
SPONGE_KIND = get(ENV, "ASAMA_SPONGE", "velocity")
SPONGE_KIND in ("velocity", "cerjan") || error("ASAMA_SPONGE must be velocity or cerjan")
COURANT = 0.20                      # dt = COURANT dx / (√3 Vp_max), as dev/cutCells
SOLVER = (tolerance=1e-10, maxIterations=60)   # BiCGStab with the lumped blocks (helpers/cutCellElastic3D.jl)
SURFACE_SAMPLING = 0.25             # s: surface wavefield (every column) for maps and the movie
GEOMETRY = Symbol(get(ENV, "ASAMA_GEOMETRY", "cut"))    # cut | zigzag
OPT_SCHEME = get(ENV, "FLEXOPT_CUT_SCHEME", "OPT3")     # OPT3 (default) | OPT5 (experimental in 3-D)

# ---------------------------------------------------------------- SPECFEM3D (step `specfem`)
SPECFEM = (element=parse(Float64, get(ENV, "ASAMA_SF_ELEMENT", asamaCase == "tiny" ? "2000" : "1000")),
           nproc=Tuple(parse.(Int, split(get(ENV, "ASAMA_SF_NPROC", "4,2"), ","))),
           dt=parse(Float64, get(ENV, "ASAMA_SF_DT", asamaCase == "tiny" ? "0.01" : "0.005")))

# ---------------------------------------------------------------- frequency domain (step `freq`)
# A small buried cube under the summit (no free surface): the place where a sparse LU
# per frequency is affordable today. Constant-Q (viscoelastic) moduli, two anomalies,
# 9 sources on top, receivers on the top and bottom faces; one full-waveform gradient.
# Same for both cases (the model is model C resampled on its own 500 m grid).
FREQ = (dx=500.0, half=3.5e3, centreDepth=8e3,        # physical cube: ±3.5 km around 8 km below sea level
        sponge=6, spongeR=1e-3,                         # (±5 km + 10 sponge cells = 0.21 M unknowns: one LU > 30 min, > 21 GB)
        freqs=[0.5, 0.75, 1.0],                         # Hz (λs ≈ 3.4-7 km, ≥ 7 points per λs)
        Q=(μ=80.0, κ=1000.0), fRef=1.0,
        anomalies=[(x=-1.2e3, y=0.0, z=-7.0e3, r=1.2e3, dlnVs=-0.15, name="low Vs (melt?)"),
                   (x=1.5e3, y=0.5e3, z=-9.0e3, r=1.0e3, dlnVs=+0.08, name="high Vs")],
        nSourcesSide=3, receiverStep=1000.0)

ASAMA_CACHE_DIR = joinpath("dev", "asama_dec2026")
@printf("Asama case = %s: dx = %.0f m, box ±%.0f km, %.0f km below sea level, Ricker %.1f s\n",
    asamaCase, dx, BOX_HALF_WIDTH / 1e3, DEPTH_BELOW_SEA_LEVEL / 1e3, cfg.period)
