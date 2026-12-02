# dev/japanTrench_nov2026/stages/config.jl
#
# Every choice of the Japan Trench box, in one place. `japanTrenchCase`
# (tiny | coarse | quick | standard | full) only changes the grid spacing.

# ---------------------------------------------------------------- box
# Centre 37°N 142°E (off Fukushima / Miyagi), ±200 km east and north.
# GeoPoints.constructLocalBox: axis_angle_deg = azimuth of x (0 = N, 90 = E);
# y = z × x, so 90° gives x -> east, y -> north, z -> up.
BOX_CENTRE = (lat=37.0, lon=142.0)
BOX_AXIS_AZIMUTH = 90.0
BOX_HALF_WIDTH = 200e3            # m, in x (east) and y (north)
DEPTH_BELOW_SEA_LEVEL = 150e3     # m: every column, corners included, reaches 150 km below sea level
                                  # (80 km until 2026-12-01; 150 km keeps the mantle wedge and the slab
                                  #  under the box centre inside, with the plane-wave sheet below them)
TOPO_MAX = 3.0e3                  # m kept above sea level (highest peaks here ~2 km: Azuma, Bandai, Nasu)

# ---------------------------------------------------------------- grids
# Isotropic grid (dx = dy = dz). minPeriod ≈ 4 dx / VS_MIN_SOLID (OPT3, ~4
# points per S wavelength in the slowest solid). The paper works at 20-50 s.
GRID_PRESETS = Dict(
    "tiny"     => (dx=10.0e3, minPeriod=40.0),
    "coarse"   => (dx=8.0e3, minPeriod=32.0),
    "quick"    => (dx=5.0e3, minPeriod=20.0),
    "standard" => (dx=2.5e3, minPeriod=10.0),
    "full"     => (dx=1.0e3, minPeriod=4.0),
)
preset = GRID_PRESETS[japanTrenchCase]
dx = preset.dx
minResolvedPeriod = preset.minPeriod

# ---------------------------------------------------------------- materials
# NIED 3-D model (same archive and same settings as the Kirishima box):
# low-confidence or outside points fall back to planet1D (PREM), which also
# gives ρ, Qμ and Qκ everywhere (NIED has Vp and Vs only).
niedVelocitySource = DEFAULT_NIED_VELOCITY_SOURCE[]
velocitySourceKey = nied_velocity_source_key(niedVelocitySource)
NIED_CONFIDENCE_MAX = 0.8
NIED_OUTSIDE = :planet1D
NIED_LOW_CONFIDENCE = :planet1D
TOPO_PRECISION_KM = 1.0           # GMTprecision -> @earth_relief_15s
WATER = (ρ=1.03, vp=1.5)          # g/cm³, km/s; the paper: constant Vp = 1.5 km/s sea water
AIR = (ρ=0.001, vp=0.314)         # getParamsAndTopo defaults
AIR_DENSITY_CUTOFF = 0.01         # g/cm³, rock/water vs air (Kirishima value)
VS_MIN_SOLID = 1.0                # km/s, as Yamaya et al. (2024) §3 (applied after the cache, Vp kept)

# ---------------------------------------------------------------- step2: OPT3 propagation
# Cerjan layers on the four sides and the bottom (none on top: free surface).
CERJAN_CELLS = Dict("tiny" => 12, "coarse" => 10, "quick" => 12, "standard" => 16, "full" => 20)
cerjanCells = CERJAN_CELLS[japanTrenchCase]
cerjanDamping = 3.0 / cerjanCells^2   # edge factor exp(-3), Kirishima/Greenland value

# Ocean "as a burden": free surface on the sea floor (getParamsAndTopo already
# makes the water air, see README) and the water column's mass per unit area,
# ρw h, added to the top rock cell: ρ_top += ρw h / dx (λ, μ unchanged).
# :none = no load (sea floor is a plain free surface).
OCEAN_LOAD = :top_density

# Plane wave from a smooth horizontal "sheet" at PLANE_WAVE.depth (Cartesian
# z = -depth): moment density m(x,t) = M w(x,y) G(z) r(t - p·x_h), with
#   P : f = -∇m      (curl-free  -> P only, in a homogeneous layer)
#   SV: f = ∇m × e⊥  (div-free   -> S, polarised in the propagation plane)
#   SH: f = ∇m × ẑ   (div-free   -> S, horizontal)
# p = slowness (or sin(incidence)/V(depth), median Vp or Vs of that layer),
# r = Ricker of peak period `period`, w = Tukey taper over `taper` m inside the
# box edges, G = Gaussian of half-width sigmaCells·dx. Geometry shared by the
# time- and frequency-domain runs: stages/planewave_sheet.jl. Both an up- and a down-going wave leave
# the sheet; the down-going one goes into the bottom Cerjan layer.
PLANE_WAVE = (
    type=:P,              # :P | :SV | :SH
    slowness=0.06,        # s/km, teleseismic P at ~60° epicentral distance; `nothing` -> use `incidence`
    incidence=45.0,       # deg from the vertical at the sheet depth (only if slowness === nothing)
    azimuth=340.0,        # deg from N, direction of horizontal propagation: back azimuth 160° (from the south, Tonga-Fiji)
    period=20.0,          # s, Ricker peak period
    depth=130e3,          # m below z = 0 (Cartesian), below the slab under the box centre
    sigmaCells=1.0,       # Gaussian half-width of the sheet in z, in cells
    taper=60e3,           # m, lateral cosine taper inside the physical box
    amplitude=1e6,        # Pa, moment density scale (everything is linear in it)
)
duration = 200.0          # s
courant = 0.25            # dt = courant * dx / (sqrt(3) * Vp_max)
optTimeMarchingScheme = :predictor_corrector
optPredictorMode = :lumped_future
# Dec. 2026 (dev/stencilKernel/HANDOFF_lumping.md): start each step from u = 2uⁿ − uⁿ⁻¹ so the
# lumped corrections only act on the second time difference; 2–3 corrections then match a
# converged solve to 1e-3–1e-4 (3-D cut-cell test). Before: u = P⁻¹b and 8 corrections
# ("3 left accepted residuals up to 4e-2 (median 3e-4) on the quick grid").
# ENV FLEXOPT_PREDICTOR_START=predictor and FLEXOPT_CORRECTIONS=8 give the old march back.
optPredictorStart = Symbol(get(ENV, "FLEXOPT_PREDICTOR_START", "extrapolated"))
optPredictorStart in (:extrapolated, :predictor) || error("FLEXOPT_PREDICTOR_START must be extrapolated or predictor")
optCorrectorIterations = parse(Int, get(ENV, "FLEXOPT_CORRECTIONS", "3"))
optMarchTag = (optPredictorStart === :extrapolated ? "lumpedX" : "lumpedPb") * string(optCorrectorIterations)
optCorrectorTolerance = 1e-6
optCorrectorRelaxation = 1.0
blowupLimit = 1e3         # m
traceSampling = 0.5       # s, surface wavefield (every rock-top node, 3 components)
snapshotEvery = 2.0       # s, vertical E-W and N-S sections (multiple of traceSampling)
optSupplementaryOrder = 2 # OPT3, as Kirishima / Greenland (same recipe cache)
recipeOnGPU = false

# ---------------------------------------------------------------- frequency domain (f2, f3, f4, fcomp)
# Same equation in the frequency domain (src famousEquation "3DsismoFreqIsoHetero",
# e^{iωt}): A(ω̃) u = R F with
#   A = -ω̃² M[ρ] + iω̃ M[ργ] + K[λ, μ] + c(ω) K[κ/Qκ - 2μ/(3Qμ), μ/Qμ],
#   c(ω) = (2/π) ln(ω/ω_ref) + i     (constant Q, Liu-Anderson-Kanamori)
#   ω̃ = ω - iω_I                      (complex frequency as in DSM: damps
#                                      wrap-around and box resonances; undone by e^{ω_I t})
# The four operators are assembled once (linear in the fields) and cached in
# data/operators. Absorbing: the physical box is padded with SPONGE_CELLS on the
# four sides and the bottom (model = nearest edge values) where the mass
# damping γ(d) = γ0 (d/L)², γ0 = 3 Vp_max ln(1/R) / (2L), acts. One sparse LU per
# frequency (UMFPACK); spectra at the rock top and on the two sections only.
SPONGE_CELLS = Dict("tiny" => 12, "coarse" => 12, "quick" => 16, "standard" => 24, "full" => 40)
spongeCells = SPONGE_CELLS[japanTrenchCase]
FREQ = (
    # s: Δf = 1/window = the period of the frequency-domain time series. Everything that has not
    # left the box (or been absorbed) by t = window wraps around to t = 0, reduced only by
    # dampingFactor: the window must cover the wanted traces + the decay of the late energy.
    # ENV FLEXOPT_FREQ_WINDOW (e.g. 512) for the convergence test; ω_I follows (ω_I·window fixed).
    window=parse(Float64, get(ENV, "FLEXOPT_FREQ_WINDOW", "256")),
    fmax=0.15,            # Hz: highest frequency (Ricker 20 s: 3 f_peak, ~3e-3 of the peak spectrum)
    dampingFactor=50.0,   # ω_I = ln(dampingFactor)/window: wrap-around reduced by this factor
    useQ=true,            # constant-Q complex moduli (planet1D Qμ, Qκ); `fcomp` always runs without
    fRef=1.0,             # Hz, reference frequency of the model velocities
    spongeR=1e-3,         # nominal reflection of the sponge (sets γ0)
    sheetInSponge=false,  # false: same tapered sheet as the time-domain run (benchmark);
                          # true: full-amplitude sheet over the whole box, tapered inside the sponge
)

# ---------------------------------------------------------------- figures
DEPTH_SLICES_KM = [5.0, 15.0, 30.0, 50.0, 70.0]   # below sea level

JAPANTRENCH_CACHE_DIR = joinpath("dev", "japanTrench_nov2026")
println("Japan Trench case = ", japanTrenchCase, ": dx = ", dx / 1e3,
    " km, periods ≳ ", minResolvedPeriod, " s resolved with Vs ≥ ", VS_MIN_SOLID, " km/s")
