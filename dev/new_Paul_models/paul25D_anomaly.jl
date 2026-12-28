# dev/new_Paul_models/paul25D_anomaly.jl -- step 1 of the 2.5-D version of Paul's synthetics (Nobu, 20 Dec 2026:
# "tu peux prendre juste le côté droit"): the RIGHT half (x ≥ 0, φ = 0 … 180° from north through east) of each
# StagYY section, sampled on a polar table (r, θ) — θ from the source axis (north, +z) — as δvp, δvs, δρ
# (field/⟨field⟩_r − 1, clipped as the 2-D runs). The 2.5-D model turns this half-plane about the source axis.
# Output: data/dev/new_Paul_models/paul25D_anomaly_<model>.jld2 (r in m, θ in degrees, δ arrays nr × nθ).
include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))
PAUL_STAGES = joinpath(@__DIR__, "stages")
PAUL_MODELS_DIR = get(ENV, "PAUL_MODELS_DIR", "/Users/nobuaki/IPGP Dropbox/nobuaki fuji/PhysChemSelfConsistantModels_for_neutrino_and_seismic")
paulModels = sort(filter(d -> isdir(joinpath(PAUL_MODELS_DIR, d, "Output")), readdir(PAUL_MODELS_DIR)))
DEV = parseDevArgs(["phases"]; steps = ["figures", "synthetics", "synthetics_opt5", "phases", "features", "neutrinos"],
    defaultStep = "figures", cases = paulModels, defaultCases = paulModels)
DEV_OUTPUT_DIR[] = joinpath(@__DIR__, "outputs")
include(joinpath(PAUL_STAGES, "env.jl"))
include(joinpath(@__DIR__, "lib", "paulStagYY.jl"))
include(joinpath(@__DIR__, "codeVersions.jl"))
include(joinpath(PAUL_STAGES, "config.jl"))
include(joinpath(PAUL_STAGES, "seismo_env.jl"))
include(joinpath(@__DIR__, "lib", "paulSeismo.jl"))
include(joinpath(@__DIR__, "lib", "paulInterfaces.jl"))
planetRadius = planet1D.my1DDSMmodel.averagedPlanetRadiusInKilometer * 1e3
cmbRadius = planet1D.my1DDSMmodel.averagedPlanetCMBInKilometer * 1e3
rs = collect(range(cmbRadius, planetRadius, step = 2e3)); θs = collect(0.0:0.1:180.0)
X = [r * sind(θ) for r in rs, θ in θs]; Z = [r * cosd(θ) for r in rs, θ in θs]
grid = (X = X, Z = Z, radius = hypot.(X, Z), mantle = trues(size(X)), material = trues(size(X)))
dir = joinpath(flexopt_root, "data", "dev", "new_Paul_models"); mkpath(dir)
for entry in SEISMO_MODELS
    name = "$(entry.model)_$(entry.snap)"
    files = listStagYYSnapshots(joinpath(PAUL_MODELS_DIR, entry.model, "Output"))[entry.snap]
    an(code) = first(stagyyLateralAnomaly(files[code], grid, planetRadius, cmbRadius; clip = SEISMO.clip, seamBlendDeg = PAUL_SEAM_BLEND_DEG))
    δvp, δvs, δρ = an("Pvel"), an("Svel"), an("rho")
    topo = stagyyTopography(files["cs"])
    jldsave(joinpath(dir, "paul25D_anomaly_$(name).jld2"); r = rs, θ = θs, δvp, δvs, δρ, topoφ = topo.φ, topoTop = topo.top, topoCmb = topo.cmb)
    @printf("%s: δvs %.3f … %.3f, δvp %.3f … %.3f, δρ %.3f … %.3f (right half, %d × %d)\n", name,
        extrema(δvs)..., extrema(δvp)..., extrema(δρ)..., length(rs), length(θs))
end
