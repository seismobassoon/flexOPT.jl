# dev/asama_dec2026/stages/wave.jl -- STEP 4: OPT3 cut-cell elastic waves, P and S plane waves
#
# The 3-D chain validated against SPECFEM3D in dev/cutCells (helpers/cutCellElastic3D.jl),
# as dev/rawil_dec2026 uses it on real topography:
#   1. weak-form OPT recipe (data/semiSymbolic, built once);
#   2. volume operator on the box + Cerjan padding (4 sides + bottom), cached in data/operators;
#   3. level set φ = z − h(x, y) of the true topography on the whole grid -> cut-cell rows
#      (or the zigzag staircase: ASAMA_GEOMETRY=zigzag), void nodes extended / merged / pinned,
#      condensed system;
#   4. the march: A_r u_r = −L_r u_known + R_r f, BiCGStab with the lumped blocks (1e-10).
# The SAME system is marched once per plane wave of PLANE_WAVES (P, then SV): only the
# force changes. Displacement is stored at the receivers (stations.jl) every step, on the
# top solid node of every column every SURFACE_SAMPLING, and on the E-W section every 1 s.
# Cached (one file for all plane waves): data/dev/asama_dec2026/wave_<case>_<scheme>_<geometry>_<hash>.jld2

include(joinpath(ASAMA_STAGES, "planewave_sheet.jl"))
dtOPT = COURANT * dx / (sqrt(3) * vpMaximum * 1e3)
optSteps = ceil(Int, cfg.duration / dtOPT)
sheets = Dict(pw.name => asamaSheet(pw) for pw in PLANE_WAVES)
for pw in PLANE_WAVES
    sg = sheets[pw.name]
    @printf("plane wave %s: %d sheet nodes at z = %.1f km, V = %.2f km/s, p = %.4f s/km (%.0f°), delays 0-%.2f s\n",
        pw.name, length(sg.W), sg.z0 / 1e3, sg.vRef / 1e3, sg.p * 1e3, sg.incidence, maximum(sg.Tau))
end
@printf("OPT: dt = %.4f s, %d steps for %.0f s; whole grid %d × %d × %d (%d Cerjan cells)\n", dtOPT, optSteps, cfg.duration,
    Nx + 2CERJAN_CELLS, Ny + 2CERJAN_CELLS, Nz + CERJAN_CELLS, CERJAN_CELLS)

waveParams = Dict{String,Any}("stage" => "wave", "codeVersion" => CODE_VERSION["wave"],
    "model" => waveModelHash, "surface" => string(hash(surfH); base=16), "case" => asamaCase,
    "scheme" => OPT_SCHEME, "geometry" => string(GEOMETRY), "cerjan" => (CERJAN_CELLS, CERJAN_DAMPING), "sponge" => SPONGE_KIND,
    "dt" => dtOPT, "duration" => cfg.duration, "planeWaves" => [merge(pw, (type=string(pw.type),)) for pw in PLANE_WAVES],
    "sheet" => (cfg.period, cfg.sheetDepth, cfg.sheetTaper, PW_SIGMA_CELLS, PW_AMPLITUDE),
    "receivers" => string(hash([(r.name, r.x, r.y, r.z) for r in receivers]); base=16), "solver" => SOLVER,
    "cpuRecipe" => get(ENV, "FLEXOPT_CPU_RECIPE", "0"))
wavePrefix = "wave_$(asamaCase)_$(OPT_SCHEME)_$(GEOMETRY)"
devRedo!("wave", waveParams, ASAMA_CACHE_DIR, wavePrefix)
waveFile = devCacheFile(waveParams, ASAMA_CACHE_DIR, wavePrefix)
println("wave cache: ", waveFile, isfile(waveFile) ? "  (hit)" : "  (miss -> computing)")

waveResult = myProduceOrLoad(waveParams, ASAMA_CACHE_DIR, wavePrefix) do c
    # ---------------------------------------------------------------- 1. recipe + scheme
    cutSetup = cutCell3DSetup(; scheme=OPT_SCHEME)
    # ---------------------------------------------------------------- 2. volume operator
    rhoSI = rhoW .* 1e3
    rho0 = median(rhoSI[solidModel])
    scale2 = (dtOPT / dx)^2
    modelsOPT = [rhoSI ./ rho0, rhoSI .* ((vpW .* 1e3) .^ 2 .- 2 .* (vsW .* 1e3) .^ 2) ./ rho0 .* scale2,
                 rhoSI .* (vsW .* 1e3) .^ 2 ./ rho0 .* scale2]
    P = CERJAN_CELLS
    padLower = CartesianIndex(P, P, P)
    Nwhole = (Nx + 2P, Ny + 2P, Nz + P)
    # src/ CerjanBoundarySpec: kind :velocity (default) builds the operator without weights and carries
    # the sponge factors (volume.sponge, applied by cutCell3DMarch); :displacement = weights in the operator
    cerjanSpec = CerjanBoundarySpec((P, P, P), (P, P, 0); damping=CERJAN_DAMPING,
        kind=(SPONGE_KIND == "velocity" ? :velocity : :displacement))
    operatorDamping = flexOPT.operator_cerjan_damping(cerjanSpec)      # weight of the cut rows: 0 for the sponge
    timeMarching = cutSetup.recipe["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
    family = (models=modelsOPT, modelPoints=getModelPoints(modelsOPT[1], 3, timeMarching),
        Δ=(1.0, 1.0, 1.0, 1.0), modelName="asama_$(asamaCase)_$(waveModelHash)")
    opKey = volumeOperatorKey(cutSetup.parameters, modelsOPT; shape=Nwhole, Δ=family.Δ, cerjan=cerjanSpec,
        modelName=family.modelName, representation="matrixfree")
    volume, opInfo = cachedVolumeOperator(opKey; label="asama_$(OPT_SCHEME)_$(asamaCase)") do
        prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}(
            "optRec" => cutSetup.recipe, "modelFam" => family, "absorbingBoundaries" => nothing,
            "maskedRegionInSpace" => nothing,
            "boundaryConditions" => BoundaryConditionSet(free_surface=nothing, cerjan=cerjanSpec, material_mask=nothing),
            "representation" => "matrixfree"))["numOperators"])
    end
    println(opInfo.loaded ? "  volume operator loaded: $(opInfo.file)" : "  volume operator built in $(round(opInfo.seconds)) s: $(opInfo.file)")
    # ---------------------------------------------------------------- 3. level set on the whole grid, cut-cell system
    xw = [xBox[1] + (i - 1 - P) * dx for i in 1:Nwhole[1]]
    yw = [yBox[1] + (j - 1 - P) * dx for j in 1:Nwhole[2]]
    zw = [zBox[1] + (k - 1 - P) * dx for k in 1:Nwhole[3]]
    clampModel(I) = CartesianIndex(clamp(I[1] - P, 1, Nx), clamp(I[2] - P, 1, Ny), clamp(I[3] - P, 1, Nz))
    modelsWhole = [[m[clampModel(I)] for I in CartesianIndices(Nwhole)] for m in modelsOPT]
    hWhole = [surfaceAt(x, y) for x in xw, y in yw]
    levelSet = flexOPT.CutLevelSet([zw[k] - hWhole[i, j] for i in 1:Nwhole[1], j in 1:Nwhole[2], k in 1:Nwhole[3]], (xw, yw, zw))
    LIw = LinearIndices(Nwhole)
    NFP, NFF = volume.NforcePoints, volume.NForceField
    # union of the sheet nodes of all plane waves (same depth: same nodes) -> force columns
    sheetNodes = sort!(unique(vcat([sheets[pw.name].idx for pw in PLANE_WAVES]...)))
    nodeSlot = Dict(I => q for (q, I) in enumerate(sheetNodes))
    srcCols = Int[]; srcNode = Int[]; srcSlot = Int[]; srcComp = Int[]
    for (q, I) in enumerate(sheetNodes), s in 1:3, c in 1:3
        push!(srcCols, LIw[I+padLower] + (c - 1) * NFP + (s - 1) * NFP * NFF)
        push!(srcNode, q); push!(srcSlot, s); push!(srcComp, c)
    end
    selfCheckNode = sheetNodes[argmin([abs(xBox[I[1]]) + abs(yBox[I[2]]) for I in sheetNodes])] + padLower
    println("  building the $(GEOMETRY) free surface on the whole grid ..."); flush(stdout)
    sys = cutCell3DSystem(cutSetup, volume, levelSet, modelsWhole; geometry=GEOMETRY, padLower=padLower,
        Nmodel=(Nx, Ny, Nz), cerjanDamping=operatorDamping, selfCheckNode=selfCheckNode, sourceColumns=srcCols)
    volume = nothing; modelsWhole = nothing; GC.gc()
    # ---------------------------------------------------------------- receivers (trilinear, moved down off pinned void)
    usable(I) = checkbounds(Bool, sys.solid, I) && (sys.solid[I] || I in sys.extended)
    recNodes = Vector{Tuple{Vector{Int},Vector{Float64}}}(undef, nReceivers)
    recShift = zeros(nReceivers)
    for (k, r) in enumerate(receivers)
        for shift in 0:16
            nodes, w = cutCell3DTrilinear(xw, yw, zw, (r.x, r.y, r.z - shift * dx / 8))
            if all(usable, nodes)
                recNodes[k] = ([LIw[I] for I in nodes], w); recShift[k] = shift * dx / 8
                break
            end
            shift == 16 && error("receiver $(r.name): no usable nodes within 2 dx below the surface")
        end
    end
    @printf("  receivers: %d, %d moved down (max %.0f m) to avoid pinned void nodes\n",
        nReceivers, count(>(0), recShift), maximum(recShift))
    topWhole = [findlast(k -> sys.solid[i+P, j+P, k], 1:Nwhole[3]) for i in 1:Nx, j in 1:Ny]
    surfaceLinear = [LIw[i+P, j+P, topWhole[i, j]] for i in 1:Nx, j in 1:Ny]
    surfStride = max(1, round(Int, SURFACE_SAMPLING / dtOPT))
    sectStride = max(1, round(Int, 1.0 / dtOPT))
    NP = sys.NP
    out = Dict{String,Any}("dt" => dtOPT, "receiverShift" => recShift, "rho0" => rho0, "freeSurface" => sys.stats,
        "receiverNames" => [r.name for r in receivers], "topWhole" => topWhole, "zw" => zw)
    sys.sponge === nothing || @printf("  velocity sponge: %d padding nodes, G %.4f-%.4f per step\n",
        length(sys.sponge.idx), extrema(sys.sponge.G)...)
    out["sponge"] = SPONGE_KIND
    # ---------------------------------------------------------------- 4. march, once per plane wave
    for pw in PLANE_WAVES
        sg = sheets[pw.name]
        q2sheet = Dict(nodeSlot[I] => k for (k, I) in enumerate(sg.idx))
        scale = PW_AMPLITUDE * dtOPT^2 / rho0                  # f' = f Δt² / ρ0
        colA = [haskey(q2sheet, srcNode[m]) ? scale * sg.Fr[q2sheet[srcNode[m]], srcComp[m]] : 0.0 for m in eachindex(srcCols)]
        colB = [haskey(q2sheet, srcNode[m]) ? scale * sg.Frd[q2sheet[srcNode[m]], srcComp[m]] : 0.0 for m in eachindex(srcCols)]
        colTau = [haskey(q2sheet, srcNode[m]) ? sg.Tau[q2sheet[srcNode[m]]] : 0.0 for m in eachindex(srcCols)]
        force! = (fvals, n) -> begin
            @inbounds for m in eachindex(fvals)
                τ = (n - 3 + srcSlot[m]) * dtOPT - sg.t0 - colTau[m]
                fvals[m] = colA[m] * rickerR(τ, sg.fPeak) + colB[m] * rickerRd(τ, sg.fPeak)
            end
            fvals
        end
        recU = zeros(Float32, optSteps + 1, 3, nReceivers)
        surfU = zeros(Float32, 3, Nx, Ny, optSteps ÷ surfStride + 1)
        sectU = zeros(Float32, 3, Nx, Nz + P, optSteps ÷ sectStride + 1)
        record! = (u, n) -> begin
            @inbounds for k in 1:nReceivers, c in 1:3
                lps, w = recNodes[k]
                acc = 0.0
                for q in eachindex(lps)
                    acc += w[q] * u[lps[q]+(c-1)*NP]
                end
                recU[n+1, c, k] = acc
            end
            if n % surfStride == 0
                @inbounds for j in 1:Ny, i in 1:Nx, c in 1:3
                    surfU[c, i, j, n÷surfStride+1] = u[surfaceLinear[i, j]+(c-1)*NP]
                end
            end
            if n % sectStride == 0
                @inbounds for k in 1:Nz+P, i in 1:Nx, c in 1:3
                    sectU[c, i, k, n÷sectStride+1] = u[LIw[i+P, jc+P, k]+(c-1)*NP]
                end
            end
            nothing
        end
        println("  marching the $(pw.name) plane wave ..."); flush(stdout)
        march = cutCell3DMarch(sys, optSteps, dtOPT; forceValues! = force!, onStep! = record!,
            tol=SOLVER.tolerance, maxit=SOLVER.maxIterations)   # sponge = the operator's
        march.stopped && @warn "the $(pw.name) run stopped early (blow-up guard)"
        out[pw.name] = Dict{String,Any}("recU" => recU, "surfU" => surfU, "sectU" => sectU,
            "times" => collect(0:optSteps) .* dtOPT, "surfTimes" => collect(0:size(surfU, 4)-1) .* surfStride .* dtOPT,
            "sectTimes" => collect(0:size(sectU, 4)-1) .* sectStride .* dtOPT,
            "iterations" => march.iterations, "residuals" => march.residuals, "marchTime" => march.marchTime,
            "stopped" => march.stopped, "sheet" => (z0=sg.z0, p=sg.p, incidence=sg.incidence, vRef=sg.vRef, t0=sg.t0, nodes=length(sg.W)))
        @printf("  %s: march %.0f s, BiCGStab iterations %d-%d\n", pw.name, march.marchTime, extrema(march.iterations)...)
    end
    out["peakRSS_GB"] = Sys.maxrss() / 2^30
    out
end
@printf("wave: free surface %s; peak memory %.1f GB\n", string(waveResult["freeSurface"]), waveResult["peakRSS_GB"])
