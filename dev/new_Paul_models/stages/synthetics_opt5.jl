# dev/new_Paul_models/stages/synthetics_opt5.jl
# OPT5 (flexOPT, famousEquations "2DsismoTimeIsoHeteroSingleForce") version of
# stages/synthetics.jl: same disk geometry, PREM / PREM×(1+δ) models, sources,
# stations; explicit lumped predictor–corrector (lib/paulOPT5.jl). Runs cached in
# data/dev/new_Paul_models/opt5_<model>_<pole>_<hash>.jld2 (--redo=opt5).
# Since 20 Dec 2026 this is THE synthetics engine (the FD3 one is removed): stages/synthetics.jl includes it with
# PAUL_OPT5_AS_MAIN = true and draws the figures under the usual names; alone, it draws them as opt5_*.
include(joinpath(PAUL_STAGES, "seismo_env.jl"))
!@isdefined(flexOPT) && include(joinpath(flexopt_root, "src", "flexOPT.jl"))
include(joinpath(@__DIR__, "..", "lib", "paulOPT5.jl"))
include(joinpath(@__DIR__, "..", "lib", "paulOPT5UChi.jl"))
include(joinpath(@__DIR__, "..", "lib", "paulInterfaces.jl"))
# PAUL_STAGYY_IFACE = 1: cut the surface and the CMB of the StagYY models on their own topography (cs file) with
# the true normals (lib/paulInterfaces.jl) instead of the PREM circles; PREM keeps the circles.
const PAUL_STAGYY_IFACE = get(ENV, "PAUL_STAGYY_IFACE", "0") == "1"
opt5Interfaces = Dict{String,Any}()
using DrWatson: wload
S = SEISMO
O = SEISMO_OPT5
planetRadius = planet1D.my1DDSMmodel.averagedPlanetRadiusInKilometer * 1e3
cmbRadius = planet1D.my1DDSMmodel.averagedPlanetCMBInKilometer * 1e3

# ---- FD3 geometry (dx = S.dx): station and source POINTS are the FD3 nodes, so both codes
# record and excite at the same places (ringReceivers / poleSource are geometry only).
seismoDiskGrid = seismoDisk(S.dx, planetRadius, cmbRadius)
seismoReceivers = ringReceivers(seismoDiskGrid, planetRadius, S.receiverStepDeg, S.receiverDepth, S.dx)
opt5Receivers = merge(seismoReceivers, (position = [(seismoDiskGrid.xs[I[1]], seismoDiskGrid.zs[I[2]])
    for I in seismoReceivers.index],))
Mloc = momentTensorLocal(S.M0, S.dip, S.slip)
seismoSources = Dict(pole => poleSource(seismoDiskGrid, pole, S.sourceDepth, planetRadius, Mloc)
    for pole in SEISMO_POLES)
premFD = premOnDisk(seismoDiskGrid, planetRadius, S.mohoRadius)
vpMax = 1e3 * maximum(premFD.vp) * (1 + S.clip)
seismoDtFD = S.cfl / (vpMax * sqrt(2 / S.dx^2))       # the FD3 dt (cache key of the FD3 runs)

# ---- OPT5 disk and models (dx = O.dx)
optDisk = O.surface === :air ? opt5Disk(O.dx, planetRadius, cmbRadius; pad = O.airPad) :
    O.surface === :ghost ? opt5Disk(O.dx, planetRadius, cmbRadius; pad = 7) :
    seismoDisk(O.dx, planetRadius, cmbRadius)
# ICB radius (surface = :ghost cuts it on its exact circle): top of the solid inner core in planet1D
icbRadius = let rKm = collect(0.0:0.5:cmbRadius / 1e3 - 1.0)
    rr, pp = planet1D.compute1DseismicParamtersFromPolynomialCoefficientsWithGivenRadiiArray(planet1D.my1DDSMmodel, rKm, "below")
    1e3 * rr[findfirst(<=(0.0), pp.Vsv)]
end
premOPT = premOnDisk(optDisk, planetRadius, S.mohoRadius)
opt5Dt = O.cfl * O.dx / (sqrt(2) * vpMax)
opt5ModelNames = String.(O.models)
opt5ModelSet = Dict{String,Any}("PREM" => premOPT)
opt5Anomalies = Dict{String,Any}()
for entry in SEISMO_MODELS
    name = "$(entry.model)_$(entry.snap)"
    name in opt5ModelNames || continue
    files = listStagYYSnapshots(joinpath(PAUL_MODELS_DIR, entry.model, "Output"))[entry.snap]
    an(code) = first(stagyyLateralAnomaly(files[code], optDisk, planetRadius, cmbRadius;
        clip = S.clip, seamBlendDeg = PAUL_SEAM_BLEND_DEG))
    δvp, δvs, δρ = an("Pvel"), an("Svel"), an("rho")
    opt5Anomalies[name] = (δvp = δvp, δvs = δvs, δρ = δρ)
    opt5ModelSet[name] = (ρ = premOPT.ρ .* (1 .+ δρ), vp = premOPT.vp .* (1 .+ δvp), vs = premOPT.vs .* (1 .+ δvs))
    if PAUL_STAGYY_IFACE
        topo = stagyyTopography(files["cs"])
        opt5Interfaces[name] = (surface = RadialInterface(planetRadius, topo.φ, topo.top), cmb = RadialInterface(cmbRadius, topo.φ, topo.cmb))
        @printf("  %s: StagYY interfaces, surface %+.1f … %+.1f km, CMB %+.1f … %+.1f km\n", name,
            extrema(topo.top) ./ 1e3..., extrema(topo.cmb) ./ 1e3...)
    end
end
# points per S wavelength at T = period: LID / upper mantle and inner core (PREM, × (1 − clip))
let vsAt(rKm) = 1e3 * premOnDisk((radius = fill(rKm * 1e3, 1, 1), material = trues(1, 1)), planetRadius, S.mohoRadius).vs[1]
    vsUM = minimum(vsAt(r) for r in 5700.0:5.0:6370.0) * (1 - S.clip)
    vsIC = minimum(vsAt(r) for r in 0.0:5.0:1200.0) * (1 - S.clip)
    @printf("OPT5: dx = %.1f km, dt = %.4f s, %d steps; grid %s\n",
        O.dx / 1e3, opt5Dt, ceil(Int, O.duration / opt5Dt), string(size(optDisk.X)))
    @printf("  points per S wavelength at T = %.0f s: upper mantle (vs %.2f km/s) OPT5 %.1f / FD3 %.1f; inner core (vs %.2f km/s) OPT5 %.1f / FD3 %.1f\n",
        S.period, vsUM / 1e3, vsUM * S.period / O.dx, vsUM * S.period / S.dx, vsIC / 1e3, vsIC * S.period / O.dx, vsIC * S.period / S.dx)
end

# ---- runs (cached); one operator per model, built on the first cache miss
opt5Results = Dict{Tuple{String,Symbol},Any}()
opt5Recipe5 = Ref{Any}(nothing)
opt5Cfg = (dx = O.dx, dt = opt5Dt, airDamping = O.surface === :air ? O.airDamping : 0.0,
    airRamp = (R = planetRadius, L = O.airTaper * O.dx, ε = O.airFactor), airDampPower = O.airDampPower, duration = O.duration, period = S.period, outputSampling = S.outputSampling,
    snapshotTimes = S.snapshotTimes, corrections = O.corrections)
for name in opt5ModelNames
    sysRef = Ref{Any}(nothing)
    for pole in O.poles
        params = Dict{String,Any}(
            "stage" => "opt5", "codeVersion" => CODE_VERSION["opt5"],
            "model" => name, "pole" => string(pole), "planet1D" => string(planet1D.DEFAULT_1D_MODEL[]),
            "dx" => O.dx, "dt" => opt5Dt, "cfl" => O.cfl, "corrections" => O.corrections,
            "coreVs" => O.coreVs, "cmbTaper" => O.cmbTaper, "surface" => string(O.surface),
            "air" => O.surface === :air ? (O.airTaper, O.airFactor, O.airPad, O.airDamping, O.airDampPower) : (),
            "uchi" => O.surface === :ghost ? ("v2", icbRadius, get(ENV, "PAUL_OPT5_PRECOND", "lumped"),
                       (haskey(opt5Interfaces, name) ? ("stagyyIface",) : ())...) : (),
            "duration" => O.duration, "period" => S.period, "outputSampling" => S.outputSampling,
            "snapshotTimes" => collect(S.snapshotTimes), "mohoRadius" => S.mohoRadius,
            "clip" => S.clip, "seamBlendDeg" => PAUL_SEAM_BLEND_DEG,
            "sourceDepth" => S.sourceDepth, "M0" => S.M0, "dip" => S.dip, "slip" => string(S.slip),
            "stationGridDx" => S.dx, "receiverStepDeg" => S.receiverStepDeg, "receiverDepth" => S.receiverDepth,
            "dataDir" => name == "PREM" ? "" : basename(PAUL_MODELS_DIR))
        prefix = "opt5_$(name)_$(pole)"
        devRedo!("opt5", params, SEISMO_CACHE_DIR, prefix)
        println("---- ", prefix, "  -> ", devCacheFile(params, SEISMO_CACHE_DIR, prefix))
        opt5Results[(name, pole)] = myProduceOrLoad(params, SEISMO_CACHE_DIR, prefix) do cfg
            opt5Recipe5[] === nothing && (opt5Recipe5[] = @time "OPT5 recipe" opt5Recipe())
            if sysRef[] === nothing && O.surface === :ghost
                sysRef[] = (sys = buildUChiSystem(opt5ModelSet[name], optDisk, opt5Dt, O.dx; planetRadius = planetRadius,
                    cmbRadius = cmbRadius, icbRadius = icbRadius, label = name,
                    surfaceCurve = haskey(opt5Interfaces, name) ? opt5Interfaces[name].surface : nothing,
                    cmbCurve = haskey(opt5Interfaces, name) ? opt5Interfaces[name].cmb : nothing), rho0 = 0.0)
                GC.gc()
            end
            if O.surface === :ghost
                src = seismoSources[pole]
                r = runSeismoUChi(sysRef[].sys, optDisk, src.position, src.M, opt5Receivers, opt5Cfg; label = "$name $pole")
                r["nnzA"] = nnz(sysRef[].sys.A); r["gridShape"] = sysRef[].sys.shape
                return r
            end
            if sysRef[] === nothing
                models, rho0 = opt5Models(opt5ModelSet[name], optDisk, opt5Dt, O.dx; coreVs = O.coreVs,
                    cmbTaper = O.cmbTaper, cmbRadius = cmbRadius, surface = O.surface,
                    airTaper = O.airTaper, airFactor = O.airFactor, planetRadius = planetRadius)
                probe = CartesianIndex(argmin(abs.(optDisk.xs)), argmin(abs.(optDisk.zs)))   # an uncut node (centre)
                sysRef[] = (sys = buildOPT5System(opt5Recipe5[], models, optDisk; label = name,
                    surface = O.surface, probe = probe), rho0 = rho0)
                GC.gc()
            end
            src = seismoSources[pole]
            r = runSeismoOPT5(sysRef[].sys, optDisk, src.position, src.M, opt5Receivers,
                merge(opt5Cfg, (rho0 = sysRef[].rho0,)); label = "$name $pole")
            r["operatorTimings"] = sysRef[].sys.timings
            r["nnzA"] = nnz(sysRef[].sys.Ar); r["nnzL"] = nnz(sysRef[].sys.Lfast)
            r["gridShape"] = sysRef[].sys.shape
            r
        end
        r = opt5Results[(name, pole)]
        @printf("  %s %s: %d steps, %.0f s march (%.3f s/step)%s\n", name, pole, r["steps"], r["elapsed"],
            r["secondsPerStep"], r["stoppedEarly"] ? "  ** STOPPED EARLY (blow-up) **" : "")
    end
    sysRef[] = nothing; GC.gc()
end

# ---- gallery figures of `synthetics`, from the OPT5 runs (new names, the FD3 ones are kept)
if !@isdefined(PAUL_OPT5_AS_MAIN) && all(n -> n in opt5ModelNames, ["PREM"]) && O.duration == S.duration
    for pole in O.poles
        all(n -> haskey(opt5Results, (n, pole)), opt5ModelNames) || continue
        any(n -> opt5Results[(n, pole)]["stoppedEarly"], opt5ModelNames) && continue
        if length(opt5ModelNames) > 1
            for comp in (:vert, :horiz)
                paulSave(anrSectionFigure(opt5Results, opt5ModelNames, pole, comp), "opt5_section_$(pole)_$(comp)")
                fig = recordSectionFigure(opt5Results, opt5ModelNames, pole, comp)
                paulSave(fig, "opt5_section_overlay_$(pole)_$(comp)")
                save(joinpath(DEV_OUTPUT_DIR[], DEV_STEP[], "opt5_section_overlay_$(pole)_$(comp).pdf"), fig)
            end
        end
        paulSave(snapshotFigure(opt5Results, opt5ModelNames, pole, optDisk), "opt5_snapshots_$(pole)")
    end
end
