# dev/geodynamica_dec2026/run.jl -- figure gallery of the Geodynamica flexOPT.jl software paper
#
# One short demo per item, one figure each (PDF + PNG in outputs/). Coarse grids: every
# step runs in minutes on a laptop. Items that need a heavy computation reuse the
# outputs of the sub-project that made them (see README.md).
#
# Steps:
#   check     the five gallery entries of src/motorsOPT/famousEquations.jl parse, build an OPT3
#             recipe and assemble (3DresistivityERT, 2p5DresistivityERT, 2DradarTMTime,
#             2DradarTMFreq, 3DelastostaticIsoHetero)
#   ert       2.5-D DC resistivity: conductive / resistive blocks, dipole-dipole apparent-
#             resistivity pseudosection, vs the analytic half-space          (stages/ert.jl)
#   ertinv    2.5-D ERT inversion: adjoint gradient (probe matrices), dot-product / Taylor tests,
#             L-BFGS from a homogeneous start                                  (stages/ert_inv.jl)
#   radarimg  GPR imaging: RTM image and frequency-domain FWI of εr (adjoint, data on a finer grid)
#                                                                            (stages/radar_img.jl)
#   radar     2-D GPR, TM mode: radargram (zero-offset) over a buried pipe and a void,
#             frequency domain + inverse FFT                                  (stages/radar.jl)
#   insar     Mogi point inflation under a free surface, 3-D static elasticity, LOS map
#             vs the analytic Mogi solution                                   (stages/insar.jl)
#   insardem  synthetic interferogram on the Asama DEM: OPT3 Mogi LOS + troposphere + decorrelation,
#             wrapped phase and coherence after 1×1, 4×4, 8×8 complex looks  (stages/insar_dem.jl)
#   aniso     21-constant anisotropic elastic waves (rotated olivine), snapshots on the central planes
#             with the Christoffel group-velocity fronts                    (stages/aniso.jl)
#   flute     toy flute: 2-D air column closed by a clamped aluminium plate, rigid lid vs coupled
#             air–metal (explicit fluid–solid rows, helpers/flatSurfaceRows.jl)  (stages/flute.jl)
#   geopoints data -> numerical media: GeoPoints boxes, PREM/NIED/topography, planet1D, StagYY,
#             picture -> model                                              (stages/geopoints.jl)
#   gallery   the items made from existing sub-projects (Poisson 1-D, Marmousi rays, ...)
#             re-plotted / collected into outputs/                            (stages/gallery.jl)
#
# From a terminal, in the repository root:
#   julia --project=. -t auto dev/geodynamica_dec2026/run.jl check
#   julia --project=. -t auto dev/geodynamica_dec2026/run.jl ert
#   julia --project=. -t auto dev/geodynamica_dec2026/run.jl insar --redo=insar
#   julia --project=. -t auto dev/geodynamica_dec2026/run.jl all
# From a REPL:
#   include("dev/geodynamica_dec2026/run.jl")      # default: check
#   geodynamica("ert")                             # afterwards
# Figures: dev/geodynamica_dec2026/outputs/<item>.{png,pdf}
# Cached: data/dev/geodynamica_dec2026/<stage>_<hash>.jld2, recipes in data/semiSymbolic

include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))
GEO_STAGES = joinpath(@__DIR__, "stages")
geodynamica(args...) = devRun(joinpath(@__DIR__, "run.jl"), args...)

GEO_STEP_FILES = Dict("check" => "check.jl", "ert" => "ert.jl", "ertinv" => "ert_inv.jl", "radar" => "radar.jl", "radarimg" => "radar_img.jl", "flute" => "flute.jl", "flutenotes" => "flute_notes.jl", "flutetime" => "flute_time.jl", "fluterender" => "flute_render.jl", "flutetune" => "flute_tune.jl",
    "insar" => "insar.jl", "insardem" => "insar_dem.jl", "aniso" => "aniso.jl", "geopoints" => "geopoints.jl", "gallery" => "gallery.jl")
DEV = parseDevArgs(@isdefined(DEV_ARGS) ? DEV_ARGS : ARGS;
    steps=["check", "ert", "ertinv", "radar", "radarimg", "insar", "insardem", "aniso", "flute", "flutenotes", "flutetime", "fluterender", "flutetune", "geopoints", "gallery"], defaultStep="check")
DEV_OUTPUT_DIR[] = joinpath(@__DIR__, "outputs")
println("geodynamica dev run: ", DEV)

include(joinpath(@__DIR__, "codeVersions.jl"))
include(joinpath(GEO_STAGES, "env.jl"))
geoTimings = Dict{String,Float64}()
for step in DEV.steps
    DEV_STEP[] = step
    println("\n================ ", step, " ================")
    geoTimings[step] = @elapsed include(joinpath(GEO_STAGES, GEO_STEP_FILES[step]))
    @printf("%s: %.1f s\n", step, geoTimings[step])
end
