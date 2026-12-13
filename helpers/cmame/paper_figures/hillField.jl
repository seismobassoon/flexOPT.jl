#!/usr/bin/env julia
#
# helpers/cmame/paper_figures/hillField.jl   (Claude-authored, Dec 2026; does not modify src/ or dev/)
#
# Re-runs ONE flexOPT case of the dev/cutCells Gaussian-hill benchmark (OPT5, cut cells, lumped
# explicit march with 2 corrections, Δx = 500 m, default Δt) and keeps what the dev cache drops:
# wavefield snapshots, the level set and the cut / solid / pinned node masks, for the
# illustration figure (make_illustrations.jl). Same set-up as costFlexOPT.jl: tiltedPlane.jl is
# loaded with an empty case list and its run function is copied below with the history kept.
# The OPT5 zigzag traces are read from the dev/cutCells result cache when it is on disk.
#
# Usage (repository root, ~5 min on an M1 Max):
#   FLEXOPT_CUT_SCHEME=OPT5 FLEXOPT_MARCH=lumped julia --project=. --threads=8 helpers/cmame/paper_figures/hillField.jl
# Output: helpers/cmame/paper_figures/data/hill/hill_field.jld2

import Pkg
global flexopt_root = normpath(joinpath(@__DIR__, "..", "..", ".."))
Pkg.activate(flexopt_root)
using JLD2, LinearAlgebra, Printf, StaticArrays, SparseArrays

include(joinpath(flexopt_root, "dev", "common", "devBootstrap.jl"))
DEV = parseDevArgs(["tiltedPlane", "eta0"]; steps=["tiltedPlane"], defaultStep="tiltedPlane",
    cases=["eta0"], defaultCases=["eta0"])
DEV_OUTPUT_DIR[] = joinpath(@__DIR__, "data", "hill", "devOutputs")
include(joinpath(flexopt_root, "dev", "cutCells", "tiltedPlane.jl"))   # definitions only (no case)
(CUT_SCHEME == "OPT5" && TILT_MARCH == "lumped") ||
    @warn "expected FLEXOPT_CUT_SCHEME=OPT5 FLEXOPT_MARCH=lumped, got $(CUT_SCHEME) $(TILT_MARCH)"

const SNAP_TIMES = 3.0:0.5:9.0

"runTiltedPlane (dev/cutCells/tiltedPlane.jl) with the wavefield, masks and level set kept."
function runHillField(case="hill")
    dx, dt = dxTilt, dtTilt
    x, z = caseGrid(case, dx)
    nx, nz = length(x), length(z)
    φ = casePhi(case)
    ls = flexOPT.levelSetFromFunction(r -> φ(r[1], r[2]), (x, z))
    geom = flexOPT.CutCellGeometry(ls; maxDegree=scheme2D.maxDegree, zigzag=(CUT_GEOMETRY == "zigzag"))
    solid = flexOPT.sideMask(geom.levelSet)
    cut = flexOPT.cutNodes(geom)
    cutSet = Set(cut)
    aggregation = flexOPT.sliverAggregation(geom; extension=CUT_EXTENSION, reach=CUT_REACH)
    extended = Set(a.node for a in aggregation)
    farVoid = [I for I in CartesianIndices(geom.levelSet.φ) if !solid[I] && !(I in cutSet) && !(I in extended)]

    rhoS = fill(1.0, nx, nz)
    lambdaS = fill((TP.vp^2 - 2TP.vs^2) * (dt / dx)^2, nx, nz)
    muS = fill(TP.vs^2 * (dt / dx)^2, nx, nz)
    models = [rhoS, lambdaS, muS]
    timeMarching = recipe2D["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
    family = (models=models, modelPoints=getModelPoints(models[1], 3, timeMarching),
        Δ=(1.0, 1.0, 1.0), modelName="cutcells_$(case)_dx$(round(Int, dx))")
    numerical = numericalOperatorConstruction(Dict{String,Any}(
        "optRec" => recipe2D, "modelFam" => family, "absorbingBoundaries" => nothing,
        "maskedRegionInSpace" => nothing, "boundaryConditions" => nothing,
        "representation" => "matrixfree"))["numOperators"]
    volume = prepareLinearSystem(numerical)
    rows = flexOPT.cutCellRows(scheme2D, geom, cut, models, volume)
    system = flexOPT.pinRows(flexOPT.applyAggregation(flexOPT.installRows(volume, rows), aggregation), farVoid)

    specs = caseSourceWeights(case, x, z)
    force = caseForce(case)
    steps = ceil(Int, TP.duration / dt)
    nPast = system.timePointsUsedForOneStep - 1
    sourceTimes = ((1-nPast):steps) .* dt
    wavelet = rickerTilt.(sourceTimes)
    scale = TP.force * dt^2 / (TP.rho * dx^2)
    source = zeros(system.NforcePoints, system.NForceField, length(sourceTimes))
    linear = LinearIndices((nx, nz))
    for (i, k, w) in specs
        source[linear[i, k], 1, :] .+= w * scale * force[1] .* wavelet
        source[linear[i, k], 2, :] .+= w * scale * force[2] .* wavelet
    end
    stride = max(1, round(Int, TP.outputSampling / dt))
    marchTime = @elapsed propagation = TILT_MARCH == "lu" ?
        propagateLinearSystem(system, steps, dt; sourceFull=source, output_stride=stride, blowup_limit=1e8,
            solver_name="$(CUT_VARIANT) $(case)", scheme=:direct) :
        condensedLumpedPropagate(system, solid, aggregation, steps, dt; sourceFull=source,
            output_stride=stride, corrections=TILT_K, blowup_limit=1e8)
    propagation.stopped_early && error("blow-up")
    println("  propagation: $(round(marchTime; digits=1)) s")
    history = propagation.history
    times = Float64.(propagation.times)

    traces = Dict{String,Any}()
    for (line, points) in caseReceivers(case), (ir, pt) in enumerate(points)
        ux, _ = bilinearTrace(history, x, z, 1, SVector(pt...))
        uz, _ = bilinearTrace(history, x, z, 2, SVector(pt...))
        traces["$(line)_$(ir)"] = (x_km=TP.receiversX[ir] / 1e3, z_km=pt[2] / 1e3, line=String(line), ut=ux, un=uz)
    end
    isnap = [argmin(abs.(times .- t)) for t in SNAP_TIMES]
    mask(v) = [I in v for I in CartesianIndices((nx, nz))]
    Dict{String,Any}("x" => x, "z" => z, "phi" => Array(geom.levelSet.φ), "solid" => Array(solid),
        "cut" => mask(cutSet), "extended" => mask(extended), "pinned" => mask(Set(farVoid)),
        "times" => times, "traces" => traces,
        "snapTimes" => times[isnap], "snapUx" => Float32.(history[:, :, 1, isnap]),
        "snapUz" => Float32.(history[:, :, 2, isnap]),
        "source" => collect(caseSource(case)),
        "receivers" => Dict(String(k) => [collect(p) for p in v] for (k, v) in caseReceivers(case)),
        "scheme" => CUT_SCHEME, "geometry" => CUT_GEOMETRY, "march" => TILT_MARCH, "corrections" => TILT_K,
        "dx" => dx, "dt" => dt, "marchTime" => marchTime, "vp" => TP.vp, "vs" => TP.vs, "rho" => TP.rho)
end

out = runHillField("hill")

# OPT5 zigzag (LU march) from the dev/cutCells cache, when present (same key as compareAll.jl)
zz = Dict{String,Any}("stage" => "tiltedPlane", "theta" => 0.0, "dx" => 500.0, "halfWidth" => GC.halfWidth,
    "duration" => GC.duration, "extension" => "cubic", "codeVersion" => "v1-2026-11-24", "case" => "hill",
    "scheme" => "OPT5", "geometry" => "zigzag")
for root in (flexopt_root, normpath(joinpath(flexopt_root, "..", "..", "..")))   # worktree, then main checkout
    f = joinpath(root, "data", "dev", "cutCells", "tiltedPlane_$(commonBatchs.hash_parameters(zz)).jld2")
    println("zigzag cache? ", f)
    if isfile(f)
        d = load(f)
        r = haskey(d, "times") ? d : first(v for v in values(d) if v isa AbstractDict && haskey(v, "times"))
        out["zigzag"] = Dict{String,Any}("times" => r["times"], "traces" => r["traces"], "file" => f)
        println("zigzag traces: ", f)
        break
    end
end
haskey(out, "zigzag") || println("zigzag cache not found")

mkpath(joinpath(@__DIR__, "data", "hill"))
jldsave(joinpath(@__DIR__, "data", "hill", "hill_field.jld2"); field=out)
println("-> ", joinpath(@__DIR__, "data", "hill", "hill_field.jld2"))
