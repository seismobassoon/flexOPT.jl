# dev/rawil_dec2026/stages/config.jl
#
# Every choice of the Rawil run, in one place. `rawilCase` (tiny | coarse)
# only selects the exported grid (and the Cerjan width).

# ---------------------------------------------------------------- inputs
# ValaisRawilWaves next to flexOPT (override with ENV["RAWIL_REPO"]). Each case
# reads the raw files that bridge/toFlexOPT.jl wrote from one export:
#   tiny   : export_benchmark.jl 2.0 2.0 output/export_2km -> output/flexopt_raw_2km
#   coarse : export_benchmark.jl 1.0 1.0 output/export_1kmiso -> output/flexopt_raw_1km
# (RAWIL_CONFIG=gh200_1hz_full_v2: source low-passed at 1 Hz, as the 1 Hz references).
# OPT3 here works on an isotropic grid (Δ = 1 in scaled coordinates), so the
# export needs dx = dz; the dz = 0.5 km "known answer" export is not usable as is.
VRW_ROOT = get(ENV, "RAWIL_REPO", normpath(joinpath(flexopt_root, "..", "ValaisRawilWaves")))
RAW_DIRS = Dict(
    "tiny"   => joinpath(VRW_ROOT, "output", "flexopt_raw_2km"),
    "coarse" => joinpath(VRW_ROOT, "output", "flexopt_raw_1km"),
)
EXPECTED_SPACING_KM = Dict("tiny" => 2.0, "coarse" => 1.0)
rawDir = RAW_DIRS[rawilCase]
RAWIL_SUBBOX = get(ENV, "RAWIL_SUBBOX", "")       # "E0,E1,N0,N1,zbottom" in km, e.g. "2572,2632,1106,1166,-30"
rawilTag = rawilCase * (isempty(RAWIL_SUBBOX) ? "" : "_sub" * string(hash(RAWIL_SUBBOX); base=16)[1:6])
isdir(rawDir) || error("""no raw input for case '$rawilCase' at $rawDir
    Make it in ValaisRawilWaves (see dev/rawil_dec2026/README.md):
      RAWIL_CONFIG=gh200_1hz_full_v2 julia +1.13 --project=. -t auto benchmark/export_benchmark.jl $(EXPECTED_SPACING_KM[rawilCase]) $(EXPECTED_SPACING_KM[rawilCase]) output/export_<name>
      julia +1.13 --project=. ../flexOPT/dev/rawil_dec2026/bridge/toFlexOPT.jl output/export_<name> $rawDir""")
REFERENCE_RUNS = ("gh200_1hz_full_v2", "cv_gh200_1hz_full")   # A and B at 1 Hz (also gh200_2hz_full, cv_gh200_2hz_full)

# ---------------------------------------------------------------- source
# Point moment tensor -> body force f_i = -M0 M_ij ∂_j g(x - x_s) Mt(t), with g a
# Gaussian of half-width SOURCE_SIGMA_CELLS·dx sampled on the nodes; each ∂_j g
# is rescaled so that its discrete first moment is exact (Σ (x_j - x_sj) ∂_j g ΔV = -1),
# i.e. the discrete force system carries exactly the moment M0 M.
# Spatial low-pass of the Gaussian: exp(-(kσ)²/2), 0.98 for S at 0.2 Hz, σ = 0.5 km.
# Mt(t) = ∫ stf (stf.csv, moment rate, integral 1): displacement source.
# ENV RAWIL_SOURCE_KIND = rate (default, 8 Dec) | moment. With `moment` the source is Mt(t) (a step): the
# static displacement it leaves reaches the Cerjan padding, which multiplies past displacements by
# exp(-d·dist²) and so keeps pulling that static field to zero: a coherent long-period oscillation of the
# whole box (period ≈ 15 s, 80 % common to all stations, as large as the direct wave after 20 s, with
# 10 or 20 Cerjan cells alike). With `rate` the time function is stf = dMt/dt: by linearity the marched
# field is then the ground VELOCITY of the moment source, transient only (no static field), and step3
# writes it directly instead of differencing the displacement.
SOURCE_KIND = get(ENV, "RAWIL_SOURCE_KIND", "rate")
SOURCE_KIND in ("rate", "moment") || error("RAWIL_SOURCE_KIND must be rate or moment")
SOURCE_SIGMA_CELLS = 0.5
SOURCE_RADIUS_SIGMAS = 3.0        # nodes within max(3σ, 1.5 dx) of the source carry force

# ---------------------------------------------------------------- OPT3 propagation
# The 3-D chain of dev/cutCells/run3D.jl, validated against SPECFEM3D (flat3D, oblique10/20),
# through helpers/cutCellElastic3D.jl: weak-form OPT3 recipe, level set of the true topography
# (bridge/topography.jl), cut cells or zigzag (stair-step), void nodes extended / pinned,
# condensed system, BiCGStab with the lumped blocks (tolerance 1e-10).
# ENV RAWIL_GEOMETRY = cut (default) | zigzag. No Dietrich mirror anywhere.
GEOMETRY = Symbol(get(ENV, "RAWIL_GEOMETRY", "cut"))
GEOMETRY in (:cut, :zigzag) || error("RAWIL_GEOMETRY must be cut or zigzag")
OPT_SCHEME = get(ENV, "FLEXOPT_CUT_SCHEME", "OPT3")
VOID_CAP_CELLS = 3        # void layers kept above the highest topography (extension reach + margin)
# Cerjan layers OUTSIDE the exported box (edge columns extended) on the four sides and the bottom.
# Dec 8: the former 10 cells with edge factor exp(-3) per step (3/P², as dev/cutCells) acted as a wall at
# 0.1 Hz (λs ≈ 35 km = 17 cells): on the sub-box, flexOPT kept the direct-wave amplitude after 15 s while
# SPECFEM3D decayed 30×. Now a gentle ramp over about one wavelength: with ~17 steps per cell, the one-way
# cumulated attenuation is ≈ 17·d·P³/3 ≈ 14 for P = 20, d = 3e-4 (edge factor exp(-0.12) per step).
# ENV RAWIL_CERJAN_CELLS, RAWIL_CERJAN_DAMPING override (cached operators and traces follow the values).
CERJAN_CELLS = Dict("tiny" => 20, "coarse" => 24)
cerjanCells = parse(Int, get(ENV, "RAWIL_CERJAN_CELLS", string(CERJAN_CELLS[rawilCase])))
# ENV RAWIL_SPONGE = velocity (default, 9 Dec) | cerjan. `cerjan` multiplies past DISPLACEMENTS in the
# padding by exp(-d·dist²): it also pulls the static displacement of the source to zero there, i.e. it
# acts as a spring under the padding, and the box rings at ~15 s (coherent over all stations, weaker on
# the whole box whose padding is farther from the source). `velocity`: operator built without Cerjan
# weights, and after each step u ← u_prev + G (u - u_prev) on the padding nodes, G = exp(-d·dist²):
# only the increment is damped, a static field is left untouched (as Stacey in SPECFEM3D).
SPONGE_KIND = get(ENV, "RAWIL_SPONGE", "velocity")
SPONGE_KIND in ("velocity", "cerjan") || error("RAWIL_SPONGE must be velocity or cerjan")
cerjanDamping = parse(Float64, get(ENV, "RAWIL_CERJAN_DAMPING", string(0.12 / cerjanCells^2)))
duration = 40.0           # s, as the references
courant = 0.20            # dt = courant * dx / (sqrt(3) * Vp_max), as dev/cutCells (0.20 dx / (√3 · 2 vp) there)
solverTolerance = 1e-10   # BiCGStab, as dev/cutCells
solverMaxIterations = 60
surfaceSampling = 0.5     # s, rock-top wavefield (3 components) for later maps / movies
# Elastic: Qp, Qs of the export are NOT used yet.

# ---------------------------------------------------------------- frequency domain (step freq)
# window: Δf = 1/window; ω_I = ln(dampingFactor)/window (wrap-around damped by that factor);
# spectra to fmax, cosine taper from fTaper (compare at FC_COMPARE ≤ fTaper); sponge outside the box.
FREQ_RAWIL = (window=64.0, fmax=0.25, fTaper=0.15, dampingFactor=50.0,
    spongeCells=parse(Int, get(ENV, "RAWIL_SPONGE_CELLS", "12")), spongeR=1e-3)

# ---------------------------------------------------------------- traces and comparison
OUTPUT_DT = 0.02          # s, sampling of the traces handed back (as the references)
FC_COMPARE = Dict("tiny" => 0.1, "coarse" => 0.2)   # Hz, zero-phase 4th-order Butterworth (as compare.jl)

RAWIL_CACHE_DIR = joinpath("dev", "rawil_dec2026")
println("Rawil case = ", rawilCase, ": raw input ", rawDir, "; compare at ", FC_COMPARE[rawilCase], " Hz")
