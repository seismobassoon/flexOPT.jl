# dev/rawil_dec2026/stages/step2_build.jl
# Runs ONLY on a cache miss of step2_opt.jl. The 3-D chain of dev/cutCells/run3D.jl
# (validated against SPECFEM3D), through helpers/cutCellElastic3D.jl:
#   1. weak-form OPT3 recipe (same cache entry as dev/cutCells: data/semiSymbolic/elastic3D_OPT3);
#   2. volume operator on the model + Cerjan padding outside the box (sides, bottom), cached
#      in data/operators (shared by the cut and zigzag runs);
#   3. level set φ = z - h(E, N) of the true topography on the WHOLE grid, cut-cell (or zigzag)
#      rows, void nodes extended / pinned, condensed system.

# ---- 1. recipe and cut-cell scheme
cutSetup = cutCell3DSetup(; scheme=OPT_SCHEME)

# ---- 2. volume operator (scaled models as dev/cutCells: ρ/ρ0, (λ, μ)/ρ0 (Δt/Δx)²)
rho0 = median(rhoSI[materialFS])
scale2 = (dtOPT / dx)^2
rhoOPT = rhoOp ./ rho0
muOPT = (rhoOp .* (vsOp .* 1e3) .^ 2 ./ rho0) .* scale2
lambdaOPT = (rhoOp .* ((vpOp .* 1e3) .^ 2 .- 2 .* (vsOp .* 1e3) .^ 2) ./ rho0) .* scale2
@assert all(isfinite, lambdaOPT) && all(isfinite, muOPT) && minimum(rhoOPT) > 0
@assert minimum(lambdaOPT .+ (2 / 3) .* muOPT) > 0 "negative bulk modulus"
modelsOPT = [rhoOPT, lambdaOPT, muOPT]
operatorDamping = SPONGE_KIND == "cerjan" ? cerjanDamping : 0.0   # velocity sponge: no weight in the operator
cerjanSpec = CerjanBoundarySpec((cerjanCells, cerjanCells, cerjanCells),
    (cerjanCells, cerjanCells, 0); damping=operatorDamping,
    kind=(SPONGE_KIND == "cerjan" ? :displacement : :velocity))   # src default is :velocity since 10 Dec 2026
P = cerjanCells
padLower = CartesianIndex(P, P, P)
Nwhole = (Nx + 2P, Ny + 2P, Nz + P)
timeMarching = cutSetup.recipe["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
familyOPT = (models=modelsOPT, modelPoints=getModelPoints(modelsOPT[1], 3, timeMarching),
    Δ=(1.0, 1.0, 1.0, 1.0), modelName="rawil_$(rawilCase)_$(modelHash)")
opKey = flexOPT.volumeOperatorKey(cutSetup.parameters, modelsOPT; shape=Nwhole, Δ=familyOPT.Δ, cerjan=cerjanSpec,
    modelName=familyOPT.modelName, representation="matrixfree")
volume, opInfo = flexOPT.cachedVolumeOperator(opKey; label="rawil_$(OPT_SCHEME)_$(rawilCase)") do
    prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}(
        "optRec" => cutSetup.recipe, "modelFam" => familyOPT, "absorbingBoundaries" => nothing,
        "maskedRegionInSpace" => nothing,
        "boundaryConditions" => BoundaryConditionSet(free_surface=nothing, cerjan=cerjanSpec, material_mask=nothing),
        "representation" => "matrixfree"))["numOperators"])
end
println(opInfo.loaded ? "  volume operator loaded from cache: $(opInfo.file)" : "  volume operator built ($(round(opInfo.seconds; digits=0)) s) and cached: $(opInfo.file)")
volume.spaceShape == Nwhole || error("operator grid $(volume.spaceShape) differs from $Nwhole")

# ---- 3. whole grid (m), models on it (padding = edge values), level set, cut-cell system
xw = [xBox[1] + (i - 1 - P) * dx for i in 1:Nwhole[1]]
yw = [yBox[1] + (j - 1 - P) * dx for j in 1:Nwhole[2]]
zw = [zBox[1] + (k - 1 - P) * dx for k in 1:Nwhole[3]]
@assert isapprox(zw[end], zBox[end])
clampModel(I) = CartesianIndex(clamp(I[1] - P, 1, Nx), clamp(I[2] - P, 1, Ny), clamp(I[3] - P, 1, Nz))
modelsWhole = [[m[clampModel(I)] for I in CartesianIndices(Nwhole)] for m in modelsOPT]
# φ = z - h(E, N): E, N in km (LV95) for surfaceAt; outside the topography grid h is held
surfaceWhole = [surfaceAt(xKm[1] + xw[i] / 1e3, yKm[1] + yw[j] / 1e3) * 1e3 for i in 1:Nwhole[1], j in 1:Nwhole[2]]
φWhole = [zw[k] - surfaceWhole[i, j] for i in 1:Nwhole[1], j in 1:Nwhole[2], k in 1:Nwhole[3]]
levelSet = flexOPT.CutLevelSet(φWhole, (xw, yw, zw))

# ---- source nodes (moment tensor as body force, see step2_march.jl) -> force columns
σs = SOURCE_SIGMA_CELLS * dx
srcRadius = max(SOURCE_RADIUS_SIGMAS * σs, 1.5dx)
srcIdx = CartesianIndex{3}[]                      # whole-grid nodes
for k in 1:Nwhole[3], j in 1:Nwhole[2], i in 1:Nwhole[1]
    (xw[i] - xs)^2 + (yw[j] - ys)^2 + (zw[k] - zs)^2 <= srcRadius^2 && push!(srcIdx, CartesianIndex(i, j, k))
end
all(φWhole[I] < 0 for I in srcIdx) || error("the source touches the void")
LIw = LinearIndices(Nwhole)
NFP, NFF = volume.NforcePoints, volume.NForceField
srcCols = Int[]; srcSlot = Int[]; srcComp = Int[]; srcNode = Int[]
for (q, I) in enumerate(srcIdx), s in 1:3, c in 1:3            # as run3D.jl: s outer, c inner
    push!(srcCols, LIw[I] + (c - 1) * NFP + (s - 1) * NFP * NFF)
    push!(srcSlot, s); push!(srcComp, c); push!(srcNode, q)
end
selfCheckNode = srcIdx[argmin([(xw[I[1]] - xs)^2 + (yw[I[2]] - ys)^2 + (zw[I[3]] - zs)^2 for I in srcIdx])]

println("  building the $(GEOMETRY) free surface ..."); flush(stdout)
sys = cutCell3DSystem(cutSetup, volume, levelSet, modelsWhole; geometry=GEOMETRY, padLower=padLower,
    Nmodel=(Nx, Ny, Nz), cerjanDamping=operatorDamping, selfCheckNode=selfCheckNode, sourceColumns=srcCols)
volume = nothing; modelsWhole = nothing; φWhole = nothing
GC.gc()
operatorTimings = (volume=opInfo.seconds, volumeFromCache=opInfo.loaded, rows=sys.stats.rowsTime)
