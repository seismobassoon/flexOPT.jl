# dev/new_Paul_models/opt5_stability_check.jl -- diagnostic (not a stage): is a growing mode of the
# OPT5 whole-disk system a property of the operator (then an implicit LU march grows too) or of the
# explicit lumped predictor–corrector? PREM, north source, LU march (one factorisation, no
# condensation, the system exactly as installRows/applyAggregation/pinRows leave it).
#   ENV: PAUL_CHECK_DX (km, 40), PAUL_CHECK_CFL (0.3), PAUL_CHECK_SURFACE (cut|zigzag|pinned),
#        PAUL_CHECK_DURATION (s, 2400), PAUL_CHECK_TAPER (σ/dx, 1)
#   OPENBLAS_NUM_THREADS=1 julia --project=. -t 4 dev/new_Paul_models/opt5_stability_check.jl
include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))
DEV = (redo = Set{String}(),)
PAUL_STAGES = joinpath(@__DIR__, "stages")
PAUL_MODELS_DIR = get(ENV, "PAUL_MODELS_DIR", "/Users/nobuaki/IPGP Dropbox/nobuaki fuji/PhysChemSelfConsistantModels_for_neutrino_and_seismic")
include(joinpath(PAUL_STAGES, "env.jl"))
include(joinpath(@__DIR__, "lib", "paulStagYY.jl"))
include(joinpath(@__DIR__, "codeVersions.jl"))
include(joinpath(PAUL_STAGES, "config.jl"))
include(joinpath(PAUL_STAGES, "seismo_env.jl"))
include(joinpath(@__DIR__, "lib", "paulSeismo.jl"))
!@isdefined(flexOPT) && include(joinpath(flexopt_root, "src", "flexOPT.jl"))
include(joinpath(@__DIR__, "lib", "paulOPT5.jl"))

S = SEISMO
dx = 1e3 * parse(Float64, get(ENV, "PAUL_CHECK_DX", "40"))
cfl = parse(Float64, get(ENV, "PAUL_CHECK_CFL", "0.3"))
surface = Symbol(get(ENV, "PAUL_CHECK_SURFACE", "cut"))
duration = parse(Float64, get(ENV, "PAUL_CHECK_DURATION", "2400"))
taper = parse(Float64, get(ENV, "PAUL_CHECK_TAPER", "1"))
R = planet1D.my1DDSMmodel.averagedPlanetRadiusInKilometer * 1e3
Rc = planet1D.my1DDSMmodel.averagedPlanetCMBInKilometer * 1e3
disk = seismoDisk(dx, R, Rc)
prem = premOnDisk(disk, R, S.mohoRadius)
vpMax = 1e3 * maximum(prem.vp) * (1 + S.clip)
dt = cfl * dx / (sqrt(2) * vpMax)
models, rho0 = opt5Models(prem, disk, dt, dx; cmbTaper = taper, cmbRadius = Rc, surface = surface)
recipe = opt5Recipe()
tm = recipe["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
family = (models = models, modelPoints = getModelPoints(models[1], 5, tm), Δ = (1.0, 1.0, 1.0), modelName = "check")
bc = surface === :pinned ? BoundaryConditionSet(free_surface = flexOPT.FreeSurfacePointSet(diskSurfaceNodes(disk)...),
    cerjan = nothing, material_mask = BitArray(disk.material), free_surface_mode = :pinned_void) : nothing
volume = prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe, "modelFam" => family,
    "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing, "boundaryConditions" => bc,
    "representation" => "matrixfree"))["numOperators"]; free_surface_spacing = (1.0, 1.0))
solid = BitArray(disk.material)
system = if surface === :pinned
    volume
else
    Rl = round(maximum(disk.radius[disk.material]) / 1e3) * 1e3 + 1.0
    ls = flexOPT.levelSetFromFunction(r -> hypot(r[1], r[2]) - Rl, (disk.xs, disk.zs))
    scheme = flexOPT.CutCellScheme(opt5RecipeParameters())
    geom = flexOPT.CutCellGeometry(ls; maxDegree = scheme.maxDegree, zigzag = surface === :zigzag)
    solid = BitArray(flexOPT.sideMask(geom.levelSet))
    cut = flexOPT.cutNodes(geom); cutSet = Set(cut)
    agg = flexOPT.sliverAggregation(geom; extension = :cubic, reach = 2)
    ext = Set(a.node for a in agg)
    far = [I for I in CartesianIndices(solid) if !solid[I] && !(I in cutSet) && !(I in ext)]
    rows = flexOPT.cutCellRows(scheme, geom, cut, models, volume)
    flexOPT.pinRows(flexOPT.applyAggregation(flexOPT.installRows(volume, rows), agg), far)
end
A, F = flexOPT.prepareConstantMatrix(system; sparse_output = true)
let b = randn(size(A, 1)); @printf("LU check residual %.1e\n", norm(A * (F \ b) - b) / norm(b)); end
Np = system.NpointsSpace
src = poleSource(seismoDisk(S.dx, R, Rc), :north, S.sourceDepth, R, momentTensorLocal(S.M0, S.dip, S.slip))
mdisk = merge(disk, (material = solid,))
nodes = opt5MomentSource(mdisk, src.position, src.M, dx)
LI = LinearIndices(size(solid))
cols = Int[]; dens = Float64[]
for s in 1:3, c in 1:2, o in nodes
    push!(cols, LI[o.index] + (c - 1) * Np + (s - 1) * Np * 2); push!(dens, c == 1 ? o.fx : o.fz)
end
Rsrc = system.R_force[:, cols]; fv = zeros(length(cols))
known = zeros(Np, 2, 2); u = zeros(2Np); rhs = zeros(size(A, 1))
steps = ceil(Int, duration / dt)
@printf("LU march: dx %.0f km, cfl %.2f, dt %.3f s, %d steps, surface %s, CMB taper %.1f\n", dx / 1e3, cfl, dt, steps, surface, taper)
inMantleBottom = [I for I in CartesianIndices(solid) if solid[I] && disk.radius[I] < Rc + 300e3]
t0 = time()
for n in 1:steps
    for s in 1:3
        mt = momentFunction((n - 3 + s) * dt, S.period)
        for j in eachindex(fv); fv[j] = dt^2 / rho0 * dens[j] * mt; end
    end
    mul!(rhs, system.L_known, vec(known), -1.0, 0.0); mul!(rhs, Rsrc, fv, 1.0, 1.0)
    u .= F \ rhs
    known[:, :, 1] .= @view known[:, :, 2]; known[:, :, 2] .= reshape(u, Np, 2)
    if n % max(1, steps ÷ 24) == 0 || n == steps
        amp, i = findmax(abs, u)
        @printf("  t = %7.1f s  max|u| = %.3e m at r = %.0f km   (%.0f s)\n", n * dt, amp,
            disk.radius[CartesianIndices(solid)[mod1(i, Np)]] / 1e3, time() - t0); flush(stdout)
        (!isfinite(amp) || amp > 1e3) && (println("  ** LU march blew up **"); break)
    end
end
