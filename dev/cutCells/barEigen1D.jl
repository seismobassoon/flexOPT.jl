# dev/cutCells/barEigen1D.jl -- 1-D analogue of diskEigen.jl: OPT5 bar, left end pinned, right end a cut-cell free
# end η Δx beyond the last solid node; eigenvalues of the one-step amplification matrix (|λ| > 1 = growth).
#   ENV BAR_ETA (0.37), BAR_EXT (cubic), BAR_N (solid nodes, 40), BAR_CFL (0.3)
if !@isdefined(flexopt_root)
    flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
    import Pkg; Pkg.activate(flexopt_root; io=devnull)
end
ENV["FLEXOPT_CUT_SCHEME"] = "OPT5"; ENV["FLEXOPT_CPU_RECIPE"] = "1"
include(joinpath(@__DIR__, "env.jl"))
using LinearAlgebra, SparseArrays, Printf
η = parse(Float64, get(ENV, "BAR_ETA", "0.37")); ext = Symbol(get(ENV, "BAR_EXT", "cubic"))
nS = parse(Int, get(ENV, "BAR_N", "40")); cfl = parse(Float64, get(ENV, "BAR_CFL", "0.3"))
p1 = Dict{String,Any}("famousEquationType" => "1DsismoTime", "Δ" => (1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1,
    "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => 2, "variationalForm" => :weak,
    "taylor_inverse_mode" => :weak_operator_optimized,
    "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1))
p5 = schemeParameters(p1, "OPT5")
recipe = cachedRecipe(p5, "elastic1D_OPT5"); scheme = flexOPT.CutCellScheme(p5)
dt = cfl
x = collect(Float64, -(nS - 1):6); nx = length(x)
ls = flexOPT.levelSetFromFunction(r -> r[1] - η, (x,))
geom = flexOPT.CutCellGeometry(ls; maxDegree = scheme.maxDegree)
solid = flexOPT.sideMask(geom.levelSet); cut = flexOPT.cutNodes(geom)
agg = flexOPT.sliverAggregation(geom; extension = ext, reach = 2); extd = Set(a.node for a in agg)
far = [I for I in CartesianIndices(solid) if !solid[I] && !(I in cut) && !(I in extd)]
append!(far, [CartesianIndex(i) for i in 1:3])                     # pinned left end
models = [fill(1.0, nx), fill(dt^2, nx)]
tm = recipe["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
family = (models = models, modelPoints = getModelPoints(models[1], 5, tm), Δ = (1.0, 1.0), modelName = "barEigen")
volume = prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe, "modelFam" => family,
    "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing, "boundaryConditions" => nothing,
    "representation" => "matrixfree"))["numOperators"])
rows = flexOPT.cutCellRows(scheme, geom, cut, models, volume)
system = flexOPT.pinRows(flexOPT.applyAggregation(flexOPT.installRows(volume, rows), agg), far)
A = Matrix(flexOPT.materializeConstantMatrix(system; sparse_output = true)); L = Matrix(system.L_known)
N = size(A, 1); L1 = L[:, 1:N]; L2 = L[:, N+1:2N]
G = [zeros(N, N) I; -(A \ L1) -(A \ L2)]
mags = sort(abs.(eigvals(G)), rev = true)
for a in agg; println("  void x = $(x[a.node[1]]): u = ", join(["$(round(w, digits=3)) u($(x[n[1]]))" for (n, w) in a.extension], " + ")); end
@printf("1-D OPT5 bar, η = %.2f, extension %s: largest |λ| %s; growth per unit time %.3e\n", η, ext,
    join([@sprintf("%.6f", m) for m in mags[1:4]], " "), log(mags[1]) / dt)
