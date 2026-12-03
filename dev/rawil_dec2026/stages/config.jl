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
SOURCE_SIGMA_CELLS = 0.5
SOURCE_RADIUS_SIGMAS = 3.0        # nodes within max(3σ, 1.5 dx) of the source carry force

# ---------------------------------------------------------------- OPT3 propagation
# Cerjan layers OUTSIDE the exported box (edge columns extended by the operator
# construction) on the four sides and the bottom; free surface on the rock top
# (apply_free_surface_3d, staircase). Elastic: Qp, Qs of the export are NOT used yet.
CERJAN_CELLS = Dict("tiny" => 10, "coarse" => 12)
cerjanCells = CERJAN_CELLS[rawilCase]
cerjanDamping = 3.0 / cerjanCells^2   # edge factor exp(-3), Kirishima/Greenland/Japan Trench value
duration = 40.0           # s, as the references
courant = 0.25            # dt = courant * dx / (sqrt(3) * Vp_max)
optTimeMarchingScheme = :predictor_corrector
optPredictorMode = :lumped_future
optCorrectorIterations = parse(Int, get(ENV, "RAWIL_PC_ITER", "8"))   # RAWIL_PC_ITER=30 to test convergence
optCorrectorTolerance = 1e-6
optCorrectorRelaxation = 1.0
blowupLimit = 10.0        # m (the largest station displacement should be ~ cm)
surfaceSampling = 0.5     # s, rock-top wavefield (3 components) for later maps / movies
optSupplementaryOrder = 2 # OPT3, same recipe cache as Kirishima / Greenland / Japan Trench
recipeOnGPU = false

# ---------------------------------------------------------------- traces and comparison
OUTPUT_DT = 0.02          # s, sampling of the traces handed back (as the references)
FC_COMPARE = Dict("tiny" => 0.1, "coarse" => 0.2)   # Hz, zero-phase 4th-order Butterworth (as compare.jl)

RAWIL_CACHE_DIR = joinpath("dev", "rawil_dec2026")
println("Rawil case = ", rawilCase, ": raw input ", rawDir, "; compare at ", FC_COMPARE[rawilCase], " Hz")
