# dev/cutCells/testRecipeSrc.jl (Claude, 21 Dec 2026): the recipe rows of src/cutCells/cutCellOperators.jl (uniform material)
# against the general construction (`recipe=false`), on the 3-D benchmark grids.
#   FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 CMAME_3D_SET=ph FLEXOPT_3D_DX=500 FLEXOPT_CUT_SCHEME=OPT5 \
#     julia --project=. -t 8 dev/cutCells/testRecipeSrc.jl flat3D hill3D [--nodes=200]
# --nodes=n: n random cut nodes (the general construction of OPT5 costs ~0.4 s per node on 8 threads); 0 = all.
if !@isdefined(flexopt_root)
    import Pkg
    global flexopt_root = abspath(joinpath(@__DIR__, "..", ".."))
    Pkg.activate(flexopt_root; io=devnull)
end
include(joinpath(@__DIR__, "env.jl")); include(joinpath(@__DIR__, "geometryCases3D.jl"))
using StaticArrays, SparseArrays, LinearAlgebra, Printf, Random
opt(name, default) = (i = findfirst(startswith("--$name="), ARGS); i === nothing ? default : parse(Int, split(ARGS[i], "=")[2]))
NNODES = opt("nodes", 200)

p = schemeParameters(Dict{String,Any}("famousEquationType" => "3DsismoTimeIsoHeteroForce",
    "Δ" => (1.0, 1.0, 1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1, "pointsInSpace" => 3, "pointsInTime" => 3,
    "supplementaryOrder" => 2, "variationalForm" => DEFAULT_FORM[], "taylor_inverse_mode" => :weak_operator_optimized,
    "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "recipe_backend" => backend), CUT_SCHEME)
scheme = flexOPT.CutCellScheme(p)
BLAS.set_num_threads(1)

"Largest |difference| of a row relative to the largest entry of that row, and same set of rows."
function compareRows(a, b)
    worst = Dict(k => 0.0 for k in (:A, :L, :R)); same = true
    for key in (:A, :L, :R)
        x, y = getproperty(a, key), getproperty(b, key)
        same &= keys(x) == keys(y)
        for (row, ex) in x
            isempty(ex) && isempty(y[row]) && continue
            d = Dict{Int,Float64}(); m = 0.0
            for (c, v) in ex; d[c] = get(d, c, 0.0) + v; end
            m = maximum(abs, values(d); init=0.0)
            for (c, v) in y[row]; d[c] = get(d, c, 0.0) - v; end
            worst[key] = max(worst[key], maximum(abs, values(d)) / max(m, eps()))
        end
    end
    same, worst
end
"Largest |difference| relative to the largest entry of the matrix; for the row of largest relative difference: its max / that of the matrix."
function compareGlobal(a, b, key)
    x, y = getproperty(a, key), getproperty(b, key); dense(e) = (d = Dict{Int,Float64}(); for (c, v) in e; d[c] = get(d, c, 0.0) + v; end; d)
    top = 0.0; dmax = 0.0; w = (0.0, 0.0)
    for (row, ex) in x
        d, e = dense(ex), dense(y[row]); m = maximum(abs, values(d); init=0.0); top = max(top, m)
        δ = maximum(abs(get(d, c, 0.0) - get(e, c, 0.0)) for c in union(keys(d), keys(e)); init=0.0); dmax = max(dmax, δ)
        m > 0 && δ / m > w[1] && (w = (δ / m, m))
    end
    dmax / max(top, eps()), w[2] / max(top, eps())
end
rows(geom, nodes, models, stub; recipe) = begin    # as flexOPT.cutCellRows, choosing the construction
    q = scheme.maxDegree; full = flexOPT._sMoments(flexOPT.fullCellMoments(3, q)); none = zeros(q + 1, q + 1, q + 1)
    function look(c)
        checkbounds(Bool, geom.state, c) || return full
        st = geom.state[c]
        st == 2 ? flexOPT._sMoments(geom.moments[c][1:q+1, 1:q+1, 1:q+1]) : st == 1 ? full : none
    end
    flexOPT._cutCellRowsWithMoments(scheme, look, nodes, models, stub; recipe=recipe)
end
function check(label, geom, nodes, models, stub)
    rows(geom, nodes[1:min(end, 16)], models, stub; recipe=true)                                       # compilation
    tNew = @elapsed new = rows(geom, nodes, models, stub; recipe=true)
    tOld = @elapsed old = rows(geom, nodes, models, stub; recipe=false)
    same, w = compareRows(old, new); worst = maximum(values(w))
    @printf("%s %-28s %5d nodes: same rows %s, max |Δ|/max|row|  A %.1e  L %.1e  R %.1e  %s   (recipe %.1f s, general %.1f s)\n",
        CUT_SCHEME, label, length(nodes), same, w[:A], w[:L], w[:R], same && worst <= 1e-14 ? "OK" : "above 1e-14 (see the lines below: rows close to zero)", tNew, tOld)
    for key in (:A, :L, :R); g, r = compareGlobal(old, new, key); @printf("      %s: max |Δ| / max|matrix| %.1e; the worst row has max|row| / max|matrix| = %.1e\n", key, g, r); end
    flush(stdout)
end

for case in filter(a -> !startswith(a, "--"), ARGS)
    dx = GC3.dx; g = case3DGrid(case); shape = (length(g.xw), length(g.yw), length(g.zw)); s2 = (0.3 / GC3.vp)^2
    φ = case3DPhi(case)
    geom = flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(r -> φ(r[1], r[2], r[3]), (g.xw, g.yw, g.zw)); maxDegree=scheme.maxDegree)
    cut = flexOPT.cutNodes(geom)
    nodes = NNODES == 0 || NNODES >= length(cut) ? cut : shuffle(MersenneTwister(1), cut)[1:NNODES]
    stub = flexOPT.mfPreparedStub(shape)
    mod = [case3DModuli(case, z, dx) for z in g.zw]
    models = [repeat(reshape([m[1] / GC3.rho for m in mod], 1, 1, :), shape[1], shape[2], 1),
        repeat(reshape([m[2] / GC3.rho * s2 for m in mod], 1, 1, :), shape[1], shape[2], 1),
        repeat(reshape([m[3] / GC3.rho * s2 for m in mod], 1, 1, :), shape[1], shape[2], 1)]
    check(case, geom, nodes, models, stub)
    # two materials side by side (x) with a gradient strip between them: both constructions are used together
    if case == "flat3D"
        mixed = copy.(models); n1 = shape[1]
        for i in 1:n1, m in mixed; m[i, :, :] .*= 1 + 0.3 * clamp((i - 0.45n1) / 4, 0, 1); end
        check("$case, variable material", geom, nodes[1:min(end, 100)], mixed, stub)
    end
end
