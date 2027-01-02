# dev/notebooksBoundaries/cutRowsVariableCheck.jl -- helpers/cutRowsVariable.jl against flexOPT.cutCellRows, variable material, 3-D
#   SCHEME=OPT3|OPT5|OPT7 NODES=4 REFERENCE=1 julia -t4 --project=. dev/notebooksBoundaries/cutRowsVariableCheck.jl
import Pkg
root = normpath(joinpath(@__DIR__, "..", "..")); flexopt_root = root; Pkg.activate(root); get!(ENV, "FLEXOPT_CPU_RECIPE", "1")
using KernelAbstractions, LinearAlgebra, SparseArrays, Statistics, JLD2, Printf
include(joinpath(root, "src", "commonBatchs.jl")); using .commonBatchs
include(joinpath(root, "src", "flexOPT.jl")); using .flexOPT
backend = KernelAbstractions.CPU()
foreach(f -> include(joinpath(root, "helpers", f)), ("ghostFreeSurface.jl", "cutCellElastic3D.jl"))
scheme = get(ENV, "SCHEME", "OPT3"); setup = cutCell3DSetup(; scheme); cut = setup.scheme
@printf("%s ready, peak %.1f GB\n", scheme, Sys.maxrss() / 1e9); flush(stdout)
n = 16; x = collect(1.0:n); φ(p) = p[3] - 8.3 - 1.5sin(0.5p[1]) * cos(0.4p[2])
geom = flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(φ, (x, x, x)); maxDegree=cut.maxDegree)
models = [[c * (1 + 0.1sin(0.7i + 0.3j) + 0.02k) for i in x, j in x, k in x] for c in (1.0, 0.09, 0.05)]
prepared = (timePointsUsedForOneStep=3, NpointsSpace=n^3, NField=3, NForceField=3, spaceShape=(n, n, n))
nodes = flexOPT.cutNodes(geom); nodes = nodes[round.(Int, range(1, length(nodes), parse(Int, get(ENV, "NODES", "4"))))]
variableCutCellRows(cut, geom, nodes[1:1], models, prepared)
seconds = @elapsed mine = variableCutCellRows(cut, geom, nodes, models, prepared)
@printf("CUT ROWS %s: %d nodes in %.2f s, peak %.1f GB\n", scheme, length(nodes), seconds, Sys.maxrss() / 1e9); flush(stdout)
if get(ENV, "REFERENCE", "1") == "1"
    seconds = @elapsed reference = flexOPT.cutCellRows(cut, geom, nodes, models, prepared)
    worst = maximum(maximum(begin
        d = Dict{Int,Float64}(); foreach(((c, v),) -> d[c] = get(d, c, 0.0) + v, b[r]); top = maximum(abs, values(d); init=0.0)
        foreach(((c, v),) -> d[c] = get(d, c, 0.0) - v, a[r]); maximum(abs, values(d); init=0.0) / max(top, 1e-300)
    end for r in keys(b)) for (a, b) in zip(mine, reference))
    @printf("  general construction %.1f s, largest relative difference %.1e\n", seconds, worst)
end
