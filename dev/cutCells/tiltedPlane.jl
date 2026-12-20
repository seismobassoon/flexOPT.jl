# dev/cutCells/tiltedPlane.jl -- step `tiltedPlane` of dev/cutCells/run.jl
#
# The validated flat point-force benchmark (dev/freeSurfacePointSource/run.jl:
# homogeneous half-space vp 6000, vs 3464, ρ 2700; Gaussian vertical force at
# 20 km depth, Ricker 0.65 Hz; dx 500 m; 9 s) rotated by θ on the SAME
# Cartesian grid: the free surface becomes the plane n̂·r = 0,
# n̂ = (-sin θ, cos θ), cut by the grid; source, force direction (along n̂)
# and receivers rotate with it. The exact answer is the flat solution
# rotated, so case tilt0 (same code, surface on grid nodes) is the
# reference; tilt10/20/30 measure what the cut-cell surface adds. Tilt0 is
# itself compared with the cached SPECFEM2D flat run when it is on disk.
#
# Receivers (flat frame): x' = -30, -20, -10, 0, 10 km at depth 10 km
# ("deep", the SPECFEM2D stations) and 1 km ("shallow", Rayleigh wave);
# components rotated back to (tangential u_t, normal u_n).
# No absorbing layer: every comparison stops before the first return from
# an artificial grid edge (computed for both grids, printed).
#
# Cached per case in data/dev/cutCells (prefix tiltedPlane); --redo=tilt
# recomputes. ENV FLEXOPT_TILT_DX changes Δx (500 m default).

include(joinpath(@__DIR__, "env.jl"))
include(joinpath(@__DIR__, "geometryCases.jl"))
using LinearAlgebra, StaticArrays, Statistics

const TP = (vp=6000.0, vs=3464.0, rho=2700.0, halfWidth=60e3, voidCapCells=3, duration=9.0,
    sourceFlat=(-10e3, -20e3), receiversX=(-30e3, -20e3, -10e3, 0.0, 10e3),
    lines=(deep=-10e3, shallow=-1e3), force=1.0e10, sigma=500.0, cutoff=2.0,
    outputSampling=0.10, referenceDx=500.0, pointsPerSWavelength=16, rickerSharpness=1.5,
    temporalRefinement=2)
TILT_CODE_VERSION = "v1-2026-11-24"   # results unchanged by the v2 metric/control additions
# perf step 3: ENV FLEXOPT_MARCH=lumped -> lumped explicit step on the condensed system
# (dev/stencilKernel/lumpedMarch.jl), FLEXOPT_CORRECTIONS=k (default 2), instead of LU.
TILT_MARCH = get(ENV, "FLEXOPT_MARCH", "lu")
TILT_MARCH in ("lu", "bicgstab", "lumped") || error("FLEXOPT_MARCH must be lu or lumped")
TILT_MARCH == "bicgstab" && (TILT_MARCH = "lu")          # same switch name as run3D.jl
TILT_K = parse(Int, get(ENV, "FLEXOPT_CORRECTIONS", "2"))
TILT_MARCH == "lumped" && include(joinpath(flexopt_root, "dev", "stencilKernel", "lumpedMarch.jl"))
dxTilt = parse(Float64, get(ENV, "FLEXOPT_TILT_DX", "500.0"))
fTilt = TP.rickerSharpness * TP.vs / (TP.pointsPerSWavelength * TP.referenceDx)
delayTilt = 1.5 / fTilt
dtTilt = 0.20 * dxTilt / (sqrt(2) * TP.vp * TP.temporalRefinement)
rickerTilt(t) = (a = π * fTilt * (t - delayTilt); (1 - 2a^2) * exp(-a^2))
thetaOfCase(case) = parse(Float64, replace(replace(case, "tilt" => ""), "full" => ""))
referenceOf(case) = startswith(case, "full") ? "full0" : "tilt0"

optParameters2D = Dict{String,Any}(
    "famousEquationType" => "2DsismoTimeIsoHeteroSingleForce",
    "Δ" => (1.0, 1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1,
    "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => 2,
    "variationalForm" => DEFAULT_FORM[],
    "taylor_inverse_mode" => :weak_operator_optimized,
    "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "recipe_backend" => backend,
)
optParameters2D = schemeParameters(optParameters2D, CUT_SCHEME)
recipe2D = cachedRecipe(optParameters2D, "elastic2D_$(CUT_SCHEME)")
@time scheme2D = flexOPT.CutCellScheme(optParameters2D)
@show scheme2D.maxDegree scheme2D.pointsShape

# 20 Dec 2026 (Nobu): ENV FLEXOPT_REC_INTERP=cubic -> receivers by tensor Lagrange cubic interpolation (16 nodes)
# instead of bilinear, as run3D.jl: at Δx = 375 m the receivers lie between nodes and bilinear adds O(Δx²).
const TILT_REC_INTERP = get(ENV, "FLEXOPT_REC_INTERP", "linear")
# 20 Dec 2026 (Nobu): ENV FLEXOPT_GHOST=1 -> free surface by the boundary-condition ghosts of
# src/cutCells/ghostBoundaries.jl (σ·n = 0 at the foot point with the exact normal, ghost polynomial q = 2,
# test side transposed) instead of the aggregation / column extrapolation (lumped march only).
const TILT_GHOST = get(ENV, "FLEXOPT_GHOST", "0") != "0"
# FLEXOPT_TILT_DURATION (s): longer march for stability tests (default TP.duration = 9 s; max|u| printed)
const TILT_DURATION = parse(Float64, get(ENV, "FLEXOPT_TILT_DURATION", string(TP.duration)))
const TILT_GHOST_BAND = parse(Float64, get(ENV, "FLEXOPT_GHOST_BAND", "5"))   # cells (Nobu, 20 Dec: band = 5)
"Foot point on {φ = 0}, unit outward normal and signed distance, by Newton projection (numerical gradient)."
function ghostFoot(φ, p; h=1e-3, iters=8)
    grad(q) = ((φ(q[1] + h, q[2]) - φ(q[1] - h, q[2])) / 2h, (φ(q[1], q[2] + h) - φ(q[1], q[2] - h)) / 2h)
    q = (p[1], p[2])
    for _ in 1:iters
        g = grad(q); v = φ(q[1], q[2]); g2 = g[1]^2 + g[2]^2
        q = (q[1] - v * g[1] / g2, q[2] - v * g[2] / g2)
    end
    g = grad(q); gn = hypot(g...); n = (g[1] / gn, g[2] / gn)
    d = (p[1] - q[1]) * n[1] + (p[2] - q[2]) * n[2]
    return q, n, d
end
function cubicTrace(history, x, z, field, p; solid=nothing)
    dx = x[2] - x[1]
    fi = (p[1] - x[1]) / dx; fk = (p[2] - z[1]) / dx
    i0, k0 = floor(Int, fi) + 1, floor(Int, fk) + 1          # node at or left of p (1-based)
    # Lagrange weights on 4 consecutive nodes starting at offset o (o = -1: centred, -2: shifted away from +)
    lag(t, o) = (n = o:o+3; Tuple(prod((t - n[m]) / (n[l] - n[m]) for m in 1:4 if m != l) for l in 1:4))
    # near the surface the centred stencil may reach the void: shift it (still cubic) until it is all solid
    ok(oi, ok_) = solid === nothing || all(solid[i0 + a, k0 + b] for a in oi:oi+3, b in ok_:ok_+3)
    oi, ok_ = -1, -1
    if !ok(oi, ok_)
        cands = [(a, b) for b in (-1, -2, 0) for a in (-1, -2, 0)]
        j = findfirst(c -> ok(c...), cands); j === nothing && error("no all-solid cubic stencil around $p")
        oi, ok_ = cands[j]
    end
    wa = lag(fi - (i0 - 1), oi); wb = lag(fk - (k0 - 1), ok_)
    values = zeros(size(history, 4)); nodes = CartesianIndex{2}[]
    for (a, di) in enumerate(oi:oi+3), (b, dk) in enumerate(ok_:ok_+3)
        I = CartesianIndex(i0 + di, k0 + dk)
        values .+= (wa[a] * wb[b]) .* history[I[1], I[2], field, :]
        push!(nodes, I)
    end
    return Float64.(values), nodes
end
receiverTrace(history, x, z, field, p; solid=nothing) = TILT_REC_INTERP == "cubic" ? cubicTrace(history, x, z, field, p; solid) : bilinearTrace(history, x, z, field, p)

function bilinearTrace(history, x, z, field, p)
    dx = x[2] - x[1]
    fi = (p[1] - x[1]) / dx
    fk = (p[2] - z[1]) / dx
    i, k = floor(Int, fi) + 1, floor(Int, fk) + 1
    a, b = fi - (i - 1), fk - (k - 1)
    values = (1 - a) * (1 - b) .* history[i, k, field, :] .+ a * (1 - b) .* history[i+1, k, field, :] .+
        (1 - a) * b .* history[i, k+1, field, :] .+ a * b .* history[i+1, k+1, field, :]
    nodes = [CartesianIndex(i, k), CartesianIndex(i + 1, k), CartesianIndex(i, k + 1), CartesianIndex(i + 1, k + 1)]
    return Float64.(values), nodes
end

"""
    checkFactorization(prepared)

Residual of one solve with the factor the solver will use
(`flexOPT.prepareConstantMatrix`, which renumbers the equations of multi-field
sparse systems since 2026-11-25: UMFPACK's LU of the original point-major ordering
returned garbage, relative residual 1e13-1e15, which made OPT5 tilt20 (cut) and
tilt10 (zigzag) blow up). Errors if the residual is not small.
"""
function checkFactorization(prepared)
    A, F = flexOPT.prepareConstantMatrix(prepared; sparse_output=true)
    b = randn(size(A, 1))
    residual = norm(A * (F \ b) - b) / norm(b)
    println("  linear system: LU check residual = ", round(residual; sigdigits=2))
    residual < 1e-8 || error("sparse LU inaccurate (residual $residual)")
    prepared
end

function runTiltedPlane(case)
    θdeg = caseTheta(case)
    freeSurface = hasFreeSurface(case)
    dx, dt = dxTilt, dtTilt
    x, z = caseGrid(case, dx)
    nx, nz = length(x), length(z)
    println("  grid $(nx) × $(nz), Δx = $dx m, Δt = $(round(dt; sigdigits=4)) s")

    φ = casePhi(case)
    ls = flexOPT.levelSetFromFunction(r -> φ(r[1], r[2]), (x, z))
    geom = flexOPT.CutCellGeometry(ls; maxDegree=scheme2D.maxDegree, zigzag=(CUT_GEOMETRY == "zigzag"))
    solid = flexOPT.sideMask(geom.levelSet)          # zigzag: the staircase nodes
    cut = flexOPT.cutNodes(geom)
    cutSet = Set(cut)
    # legacy aggregation only without ghosts (src/cutCells/legacy, archived 20 Dec 2026)
    aggregation = TILT_GHOST ? NamedTuple[] : flexOPT.legacyCutCells().sliverAggregation(geom; extension=CUT_EXTENSION, reach=CUT_REACH)
    extended = Set(a.node for a in aggregation)
    farVoid = [I for I in CartesianIndices(geom.levelSet.φ) if !solid[I] && !(I in cutSet) && !(I in extended)]
    nMerged = count(a -> a.aggregate, aggregation)
    println("  $(length(cut)) cut nodes ($(count(I -> solid[I], cut)) solid), $(nMerged) void nodes merged, ",
        "$(length(aggregation) - nMerged) extended, $(length(farVoid)) pinned")

    # material: homogeneous, scaled as the volume benchmark, extended over the void
    rhoS = fill(1.0, nx, nz)
    lambdaS = fill((TP.vp^2 - 2TP.vs^2) * (dt / dx)^2, nx, nz)
    muS = fill(TP.vs^2 * (dt / dx)^2, nx, nz)
    models = [rhoS, lambdaS, muS]
    timeMarching = recipe2D["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
    family = (models=models, modelPoints=getModelPoints(models[1], 3, timeMarching),
        Δ=(1.0, 1.0, 1.0), modelName="cutcells_$(case)_dx$(round(Int, dx))")
    tVolume = @elapsed begin    # 20 Dec 2026: printed for Table 7 (construction = volume + cut-cell rows + ghosts + set-up)
    numerical = numericalOperatorConstruction(Dict{String,Any}(
        "optRec" => recipe2D, "modelFam" => family, "absorbingBoundaries" => nothing,
        "maskedRegionInSpace" => nothing, "boundaryConditions" => nothing,
        "representation" => "matrixfree"))["numOperators"]
    volume = prepareLinearSystem(numerical)
    end
    if get(ENV, "FLEXOPT_TIME_TWICE", "0") == "1"    # second build: the time without the compilation of the first call
        tVolume = @elapsed begin
            numerical = numericalOperatorConstruction(Dict{String,Any}(
                "optRec" => recipe2D, "modelFam" => family, "absorbingBoundaries" => nothing,
                "maskedRegionInSpace" => nothing, "boundaryConditions" => nothing,
                "representation" => "matrixfree"))["numOperators"]
            volume = prepareLinearSystem(numerical)
        end
    end
    println("  volume operator: $(round(tVolume; digits=2)) s")
    volume.spaceShape == (nx, nz) || error("operator grid $(volume.spaceShape) differs from ($nx, $nz)")

    src = SVector(caseSource(case)...)
    probe = CartesianIndex(argmin(abs.(x .- src[1])), argmin(abs.(z .- src[2])))
    selfCheck = flexOPT.cutCellSelfCheck(scheme2D, volume, models, probe)
    @show selfCheck
    maximum(values(selfCheck)) < selfCheckTolerance(recipe2D) || error("cut-cell rows of an uncut node differ from the volume rows: $selfCheck")
    rowsTime = @elapsed rows = flexOPT.cutCellRows(scheme2D, geom, cut, models, volume)
    println("  cut-cell rows: $(round(rowsTime; digits=1)) s")
    ghost = nothing
    if TILT_GHOST && freeSurface
        TILT_MARCH == "lumped" || error("FLEXOPT_GHOST=1 needs FLEXOPT_MARCH=lumped")
        system = flexOPT.installRows(volume, rows)
        tg = @elapsed begin
            Eg, ownIdx = flexOPT.ghostMapElastic((x, z), solid, p -> ghostFoot(φ, p), _ -> (lambdaS[1], muS[1]);
                fit=flexOPT.GhostFit(band=TILT_GHOST_BAND))
            ghost = (E=Eg, rowMask=flexOPT.supportRowMask(geom; side=:minus))
        end
        if get(ENV, "FLEXOPT_TIME_TWICE", "0") == "1"
            tg = @elapsed flexOPT.ghostMapElastic((x, z), solid, p -> ghostFoot(φ, p), _ -> (lambdaS[1], muS[1]);
                fit=flexOPT.GhostFit(band=TILT_GHOST_BAND))
        end
        println("  ghosts (σ·n = 0, q = 2, band $(TILT_GHOST_BAND)): $(nnz(Eg)) entries, $(round(tg; digits=1)) s")
        rowsTime += tg
    else
        system = freeSurface ?
            flexOPT.pinRows(flexOPT.legacyCutCells().applyAggregation(flexOPT.installRows(volume, rows), aggregation), farVoid) : volume
    end
    TILT_MARCH == "lu" && checkFactorization(system)

    # source: Gaussian weights around the source point, force along caseForce
    specs = caseSourceWeights(case, x, z)
    all(solid[i, k] for (i, k, _) in specs) || error("source touches the void")
    force = caseForce(case)
    steps = ceil(Int, TILT_DURATION / dt)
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
        propagateLinearSystem(system, steps, dt; sourceFull=source,
            output_stride=stride, blowup_limit=1e8, solver_name="$(CUT_VARIANT) $(case)", scheme=:direct) :
        condensedLumpedPropagate(system, freeSurface ? solid : trues(nx, nz), (freeSurface && !TILT_GHOST) ? aggregation : [],
            steps, dt; sourceFull=source, output_stride=stride, corrections=TILT_K, blowup_limit=1e8, ghost=ghost)
    propagation.stopped_early && error("propagation stopped early (blow-up) for $case")
    println("  propagation: $(round(marchTime; digits=1)) s")
    # device march (FLEXOPT_GPU, 20 Dec 2026): march time without the device initialisation and set-up
    deviceSetup = 0.0; deviceInit = 0.0
    if hasproperty(propagation, :timing) && hasproperty(propagation.timing, :device_init_s)
        deviceInit = propagation.timing.device_init_s
        deviceSetup = propagation.timing.setup_s
        marchTime = propagation.timing.marching_wall_time_s
        println("  device march: $(round(marchTime; digits=2)) s (set-up $(round(deviceSetup; digits=1)) s, initialisation $(round(deviceInit; digits=1)) s, not counted in the march)")
    end
    history = propagation.history                 # (nx, nz, 2, nt)
    if TILT_DURATION > TP.duration     # stability test: max |u| over the grid, in ten windows
        nt = size(history, 4); amps = [maximum(abs, view(history, :, :, :, j)) for j in 1:nt]
        for w in 1:10
            r = max(1, (w - 1) * nt ÷ 10 + 1):max(1, w * nt ÷ 10)
            println("  max|u| t = ", round(propagation.times[r[end]]; digits=1), " s: ", maximum(amps[r]))
        end
    end

    # receivers, rotated components, first return from an artificial edge
    edges = [SVector(x[I[1]], z[I[2]]) for I in CartesianIndices((nx, nz))
             if solid[I] && (I[1] in (1, nx) || I[2] in (1, nz))]
    start = delayTilt - 1 / fTilt
    traces = Dict{String,Any}()
    for (line, points) in caseReceivers(case), (ir, pt) in enumerate(points)
        p = SVector(pt...)
        ux, nodesUsed = receiverTrace(history, x, z, 1, p; solid)
        uz, _ = receiverTrace(history, x, z, 2, p; solid)
        all(solid[I] for I in nodesUsed) || error("receiver $(line) $(ir) interpolates from the void")
        tReturn = start + minimum(norm(src - e) + norm(e - p) for e in edges) / TP.vp
        ut, un = caseRotate(case, ux, uz)
        traces["$(line)_$(ir)"] = (x_km=TP.receiversX[ir] / 1e3, line=String(line), ut=ut, un=un, tReturn=tReturn)
    end
    Dict{String,Any}("theta" => θdeg, "times" => Float64.(propagation.times), "traces" => traces,
        "selfCheck" => selfCheck, "nCut" => length(cut), "nMerged" => nMerged,
        "nExtended" => length(aggregation) - nMerged, "rowsTime" => rowsTime, "marchTime" => marchTime,
        "deviceSetupTime" => deviceSetup, "deviceInitTime" => deviceInit,
        # running DFT of the whole field (FLEXOPT_DFT_FREQS, device march): (nx, nz, 2, nf)
        (hasproperty(propagation, :freqs) && !isempty(propagation.freqs) ?
            ("spectrum" => propagation.spectrum, "freqs" => propagation.freqs, "x" => x, "z" => z, "solid" => solid) : ())...)
end

"Cache parameters of a flexOPT topography run (unchanged keys for the tilt cases)."
function topoCacheParams(case)
    params = Dict{String,Any}("stage" => "tiltedPlane", "theta" => caseTheta(case), "dx" => dxTilt,
        "halfWidth" => TP.halfWidth, "duration" => TP.duration, "extension" => String(CUT_EXTENSION),
        "codeVersion" => TILT_CODE_VERSION)
    hasFreeSurface(case) || (params["freeSurface"] = false)     # key only for the control, so tilt* caches stay valid
    caseKind(case) == :hill && (params["case"] = "hill")
    CUT_SCHEME == "OPT3" || (params["scheme"] = CUT_SCHEME)
    CUT_GEOMETRY == "cut" || (params["geometry"] = CUT_GEOMETRY)
    TILT_MARCH == "lumped" && (params["march"] = "lumpedX$(TILT_K)")
    TILT_REC_INTERP == "cubic" && (params["receivers"] = "cubic")
    TILT_GHOST && (params["boundary"] = "ghost"; params["ghostBand"] = TILT_GHOST_BAND)
    TILT_DURATION == TP.duration || (params["duration"] = TILT_DURATION)
    params
end

allCases = filter(c -> startswith(c, "tilt") || startswith(c, "full") || c == "hill", DEV.cases)
tiltCases = filter(c -> c != "hill", allCases)
for ref in unique(referenceOf.(tiltCases))
    ref in tiltCases || pushfirst!(tiltCases, ref)
end
resultsTilt = Dict{String,Any}()
for case in vcat(tiltCases, filter(==("hill"), allCases))
    println("\n== $(CUT_VARIANT): ", caseKind(case) == :hill ? "Gaussian hill" :
        hasFreeSurface(case) ? "tilted plane, θ = $(caseTheta(case))°" : "no free surface (control), θ = $(caseTheta(case))°")
    params = topoCacheParams(case)
    devRedo!("tilt", params, "dev/cutCells", "tiltedPlane")
    resultsTilt[case] = myProduceOrLoad(cfg -> runTiltedPlane(case), params, "dev/cutCells", "tiltedPlane")
end

if !isempty(tiltCases)   # tilted-plane self-comparison (the hill is compared in compareAll.jl)
# ------------------------------------------------------------- comparison
# errors are normalised by the size of the WHOLE reference displacement at the receiver (both
# components), so a component that is ~0 by symmetry (u_t above the source) does not blow up
function windowMetrics(times, a, ref, tEnd, refNorm, refMax)
    keep = times .<= tEnd
    ta, aa, rr = times[keep], a[keep], ref[keep]
    scale = max(refMax, eps())
    relL2 = norm(aa .- rr) / max(refNorm, eps())
    sample(v, t) = (k = clamp(searchsortedlast(ta, t), 1, length(ta) - 1);
        w = clamp((t - ta[k]) / (ta[k+1] - ta[k]), 0.0, 1.0); (1 - w) * v[k] + w * v[k+1])
    lags = -0.3:0.005:0.3
    inner = filter(t -> t + 0.3 <= ta[end] && t - 0.3 >= ta[1], ta)
    scores = [sum(sample(aa, t + lag) * sample(rr, t) for t in inner) for lag in lags]
    (relL2=relL2, maxErr=maximum(abs, aa .- rr) / scale, lag=lags[argmax(scores)],
        corr=dot(aa .- mean(aa), rr .- mean(rr)) / max(norm(aa .- mean(aa)) * norm(rr .- mean(rr)), eps()))
end

reference = resultsTilt["tilt0"]
println("\n== rotated runs vs their θ = 0 reference (tilt* vs tilt0: cut-cell surface; full* vs full0: no surface,\n   grid anisotropy only); window ends before any artificial-edge return; errors relative to |u| (both components)")
@printf("  %-7s %-8s %-7s %-4s %-9s %-10s %-10s %-8s %-8s\n", "case", "line", "x' km", "comp", "t_end s",
    "rel. L2", "max err", "lag s", "corr")
summaryTilt = []
for case in tiltCases
    case == referenceOf(case) && continue
    r = resultsTilt[case]
    refRun = resultsTilt[referenceOf(case)]
    for key in sort(collect(keys(r["traces"])))
        tr, rf = r["traces"][key], refRun["traces"][key]
        tEnd = min(TP.duration, tr.tReturn, rf.tReturn)
        keepRef = refRun["times"] .<= tEnd
        refNorm = sqrt(sum(abs2, rf.un[keepRef]) + sum(abs2, rf.ut[keepRef]))
        refMax = max(maximum(abs, rf.un[keepRef]), maximum(abs, rf.ut[keepRef]))
        for comp in (:un, :ut)
            m = windowMetrics(r["times"], getproperty(tr, comp), getproperty(rf, comp), tEnd, refNorm, refMax)
            @printf("  %-7s %-8s %-7.0f %-4s %-9.2f %-10.3e %-10.3e %+-8.3f %-8.4f\n", case, tr.line, tr.x_km,
                String(comp), tEnd, m.relL2, m.maxErr, m.lag, m.corr)
            push!(summaryTilt, (case=case, theta=r["theta"], line=tr.line, x_km=tr.x_km, comp=comp, m...))
        end
    end
end

# tilt0 against the cached SPECFEM2D flat run (deep line, u_z = u_n)
specfemOutputTilt = joinpath(flexopt_root, "data", "specfem2d_benchmarks",
    "homogeneous_flat_free_surface_dx500m_nrec23", "OUTPUT_FILES")
if dxTilt == 500.0 && isdir(specfemOutputTilt)
    !@isdefined(specfemBenchmark) && include(joinpath(flexopt_root, "src", "specfemBenchmark.jl"))
    stations = ["S0016", "S0022", "S0017", "S0023", "S0018"]      # x = -30, -20, -10, 0, 10 km at z = -10 km
    files = specfemBenchmark.find_specfem2d_traces(specfemOutputTilt; component=:z, seismotype=2,
        network="FX", stations=stations)
    byStation = Dict(split(basename(f), '.')[2] => f for f in files)
    println("\n== tilt0 (cut-cell flat surface) vs SPECFEM2D, deep line, u_z")
    specfemTraces = Dict{Int,Any}()
    for (ir, name) in enumerate(stations)
        raw = specfemBenchmark.read_specfem2d_trace(byStation[name]; time_shift=1.2 / fTilt)
        disp = zeros(length(raw.values))
        disp[2:end] .= cumsum(((raw.values[1:end-1] .+ raw.values[2:end]) ./ 2) .* diff(raw.time))
        specfemTraces[ir] = (time=Float64.(raw.time), values=disp)
        mine = (time=reference["times"], values=reference["traces"]["deep_$(ir)"].un)
        # raw comparison: no normalisation, no amplitude fit
        sp = specfemTraces[ir]
        keep = sp.time .<= TP.duration
        mineAt = [begin k = clamp(searchsortedlast(mine.time, t), 1, length(mine.time) - 1)
            w = (t - mine.time[k]) / (mine.time[k+1] - mine.time[k]); (1 - w) * mine.values[k] + w * mine.values[k+1] end
            for t in sp.time[keep]]
        @printf("  x' = %4.0f km   raw rel. L2 %.3f   raw max error / max|SPECFEM| %.3f   peak ratio %.4f\n",
            TP.receiversX[ir] / 1e3, norm(mineAt .- sp.values[keep]) / norm(sp.values[keep]),
            maximum(abs, mineAt .- sp.values[keep]) / maximum(abs, sp.values[keep]),
            maximum(abs, mineAt) / maximum(abs, sp.values[keep]))
    end
end

# ---------------------------------------------------------------- figures
colorsTilt = Dict("tilt10" => :dodgerblue, "tilt20" => :darkorange, "tilt30" => :crimson, "tilt45" => :purple)
for line in ("deep", "shallow")
    fig = Figure(size=(1500, 230 * length(TP.receiversX) + 80))
    Label(fig[0, 1:2], "Tilted free surface ($(CUT_VARIANT)), $(line) receivers ($(round(Int, -TP.lines[Symbol(line)] / 1e3)) km below the surface): " *
        "rotated components vs θ = 0 (black)"; fontsize=14)
    for (ir, xp) in enumerate(TP.receiversX), (ic, comp) in enumerate((:un, :ut))
        key = "$(line)_$(ir)"
        ax = Axis(fig[ir, ic]; ylabel="x' = $(round(Int, xp / 1e3)) km", title=ir == 1 ? (comp == :un ? "u_n (normal)" : "u_t (tangential)") : "",
            xlabel=ir == length(TP.receiversX) ? "time (s)" : "")
        lines!(ax, reference["times"], getproperty(reference["traces"][key], comp); color=:black, linewidth=2.5, label="θ = 0°")
        for case in tiltCases
            (case == "tilt0" || !startswith(case, "tilt")) && continue
            r = resultsTilt[case]
            lines!(ax, r["times"], getproperty(r["traces"][key], comp); color=get(colorsTilt, case, :gray),
                linestyle=:dash, label="θ = $(round(Int, r["theta"]))°")
            vlines!(ax, [min(TP.duration, r["traces"][key].tReturn, reference["traces"][key].tReturn)];
                color=get(colorsTilt, case, :gray), linestyle=:dot, linewidth=1)
        end
        ir == 1 && ic == 1 && axislegend(ax; position=:lt)
    end
    devSave(fig, CUT_VARIANT == "OPT3" ? "tilted_plane_$(line)" : "tilted_plane_$(CUT_VARIANT)_$(line)")
end
println("\n(dotted lines: end of the comparison window, first return from an artificial grid edge)")
end
