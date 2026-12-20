# dev/stencilKernel/lumping1D.jl -- perf step 3, validation 1-D: lumped explicit step vs LU vs exact
#
# The paper 1-D free-end benchmark (dev/cutCells/paper1D.jl: elastic bar, cut-cell free end at
# η Δx beyond the last node, Gaussian point force, exact solution = direct wave + even image),
# marched with
#   * LU (scheme=:direct), the reference march,
#   * the lumped explicit step (dev/stencilKernel/lumpedMarch.jl: condensed system, lumped blocks,
#     extrapolated start, k Richardson corrections), k = 1, 2, 3.
# Raw rel. L2 against the exact solution (discretisation error) and against LU (lumping error),
# vs points per wavelength (convergence order) for OPT3 / OPT5 cut cell, at CFL 0.1 (paper value)
# and a larger CFL (stability). No normalisation.
#
# Run:  julia --project=. -t auto dev/stencilKernel/lumping1D.jl
#       ENV FLEXOPT_LUMP1D_CFL="0.1 0.5" (CFL list), FLEXOPT_LUMP1D_K="1 2 3"
# Output: dev/stencilKernel/outputs/lumping1D/ (table CSV, figure PNG)

if !@isdefined(flexopt_root)
    import Pkg
    global flexopt_root = abspath(joinpath(@__DIR__, "..", ".."))
    Pkg.activate(flexopt_root)
end
include(joinpath(flexopt_root, "dev", "common", "devBootstrap.jl"))
include(joinpath(flexopt_root, "dev", "cutCells", "env.jl"))
include(joinpath(@__DIR__, "lumpedMarch.jl"))
using CairoMakie, Printf, LinearAlgebra, DelimitedFiles
CairoMakie.activate!()

base1D = Dict{String,Any}(
    "famousEquationType" => "1DsismoTime",
    "Δ" => (1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1,
    "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => 2,
    "variationalForm" => DEFAULT_FORM[],
    "taylor_inverse_mode" => :weak_operator_optimized,
    "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "recipe_backend" => backend,
)
schemes1D = Dict{String,Any}()
for s in ("OPT3", "OPT5")
    p = schemeParameters(base1D, s)
    schemes1D[s] = (params=p, recipe=cachedRecipe(p, "elastic1D_$s"), cut=flexOPT.CutCellScheme(p),
        reach=s == "OPT5" ? 2 : 1, extension=s == "OPT5" ? :cubic : :linear)
end

"One 1-D cut-cell run (same set-up as paper1D.jl); march = :lu or k::Int (lumped, k corrections)."
function lumpRun1D(s, march, η; ppw=16, receiverWavelengths=1.25, dx=1.0, c=1.0, rho=1.0, cfl=0.1)
    sc = schemes1D[s]
    λ = ppw * dx
    f0 = c / λ
    t0 = 1.5 / f0
    sourceDistance = 2.5λ
    receiverDistance = receiverWavelengths * λ
    xs = η * dx
    x = collect(-(sourceDistance + 4λ):dx:6dx)
    nx = length(x)
    duration = t0 + (sourceDistance + receiverDistance) / c + 1.2 / f0
    dt = cfl * dx / c
    ricker(t) = (a = π * f0 * (t - t0); (1 - 2a^2) * exp(-a^2))
    S(t) = (a = π * f0 * (t - t0); (t - t0) * exp(-a^2))
    ls = flexOPT.levelSetFromFunction(r -> r[1] - xs, (x,))
    geom = flexOPT.CutCellGeometry(ls; maxDegree=sc.cut.maxDegree, zigzag=false)
    solid = flexOPT.sideMask(geom.levelSet)
    cut = flexOPT.cutNodes(geom)
    aggregation = flexOPT.legacyCutCells().sliverAggregation(geom; extension=sc.extension, reach=sc.reach)
    extended = Set(a.node for a in aggregation)
    farVoid = [I for I in CartesianIndices(geom.levelSet.φ) if !solid[I] && !(I in cut) && !(I in extended)]
    models = [fill(1.0, nx), fill(c^2 * (dt / dx)^2, nx)]
    tm = sc.recipe["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
    family = (models=models, modelPoints=getModelPoints(models[1], 3, tm), Δ=(1.0, 1.0),
        modelName="lumping1D_$(s)_ppw$(ppw)")
    numerical = numericalOperatorConstruction(Dict{String,Any}("optRec" => sc.recipe, "modelFam" => family,
        "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing, "boundaryConditions" => nothing,
        "representation" => "matrixfree"))["numOperators"]
    volume = prepareLinearSystem(numerical)
    rows = flexOPT.cutCellRows(sc.cut, geom, cut, models, volume)
    system = flexOPT.pinRows(flexOPT.legacyCutCells().applyAggregation(flexOPT.installRows(volume, rows), aggregation), farVoid)
    xsrc = xs - sourceDistance
    w = [exp(-(xi - xsrc)^2 / 2) for xi in x]
    w[abs.(x .- xsrc) .> 3] .= 0.0
    w ./= sum(w)
    steps = ceil(Int, duration / dt)
    nPast = system.timePointsUsedForOneStep - 1
    st = ((1-nPast):steps) .* dt
    source = zeros(system.NforcePoints, system.NForceField, length(st))
    for i in eachindex(w)
        w[i] == 0 && continue
        source[i, 1, :] .= w[i] * dt^2 / (rho * dx) .* ricker.(st)
    end
    stride = max(1, round(Int, 0.02λ / dt))
    prop = march === :lu ?
        propagateLinearSystem(system, steps, dt; sourceFull=source, output_stride=stride,
            blowup_limit=1e8, solver_name="lumping1D", scheme=:direct) :
        condensedLumpedPropagate(system, solid, aggregation, steps, dt; sourceFull=source,
            output_stride=stride, corrections=march, blowup_limit=1e8, verbose=false)
    ir = argmin(abs.(x .- (xs - receiverDistance)))
    xr = x[ir]
    times = Float64.(prop.times)
    numeric = Float64.(prop.history[ir, 1, :])
    direct(t) = sum(w[j] * S(t - abs(xr - x[j]) / c) for j in eachindex(x) if w[j] != 0) / (2rho * c)
    image(t) = sum(w[j] * S(t - abs(xr - (2xs - x[j])) / c) for j in eachindex(x) if w[j] != 0) / (2rho * c)
    exact = [direct(t) + image(t) for t in times]
    (times=times, numeric=numeric, exact=exact, stopped=prop.stopped_early, steps=steps,
        relL2=prop.stopped_early ? Inf : norm(numeric .- exact) / norm(exact))
end

cfls = parse.(Float64, split(get(ENV, "FLEXOPT_LUMP1D_CFL", "0.1 0.5")))
Ks = parse.(Int, split(get(ENV, "FLEXOPT_LUMP1D_K", "1 2 3")))
marches = vcat([:lu], Ks)
mlabel(m) = m === :lu ? "LU" : "lumped k=$m"
ppws = [8, 10, 12, 16, 20, 24, 32]
η = 0.37
table = Any[["scheme" "cfl" "march" "ppw" "relL2_exact" "relL2_vsLU" "stopped"]]
res = Dict{Any,Any}()
for s in ("OPT3", "OPT5"), cfl in cfls, p in ppws
    lu = lumpRun1D(s, :lu, η; ppw=p, cfl=cfl)
    res[(s, cfl, :lu, p)] = (r=lu, vsLU=0.0)
    for m in marches
        m === :lu && continue
        r = lumpRun1D(s, m, η; ppw=p, cfl=cfl)
        vs = r.stopped ? Inf : norm(r.numeric .- lu.numeric) / norm(lu.numeric)
        res[(s, cfl, m, p)] = (r=r, vsLU=vs)
    end
    for m in marches
        e = res[(s, cfl, m, p)]
        push!(table, [s cfl mlabel(m) p e.r.relL2 e.vsLU e.r.stopped])
    end
end

println("\n== raw rel. L2 at the receiver (η = $η): vs exact | vs LU")
for s in ("OPT3", "OPT5"), cfl in cfls
    @printf("\n%s, CFL %.2f\n  %-12s", s, cfl, "ppw")
    foreach(p -> @printf("%20d", p), ppws); println()
    for m in marches
        @printf("  %-12s", mlabel(m))
        for p in ppws
            e = res[(s, cfl, m, p)]
            e.r.stopped ? @printf("%20s", "BLOW-UP") :
                (m === :lu ? @printf("%20.2e", e.r.relL2) : @printf("%10.2e |%8.1e", e.r.relL2, e.vsLU))
        end
        println()
    end
    for m in marches
        e1, e2 = res[(s, cfl, m, 16)].r.relL2, res[(s, cfl, m, 32)].r.relL2
        isfinite(e1) && isfinite(e2) && @printf("  order (ppw 16→32) %-12s %.2f\n", mlabel(m), log2(e1 / e2))
    end
end

outdir = joinpath(@__DIR__, "outputs", "lumping1D")
mkpath(outdir)
writedlm(joinpath(outdir, "lumping1D_table.csv"), vcat(table...), ',')

fig = Figure(size=(600 * length(cfls), 900), fontsize=14)
colors = Dict(:lu => :black, 1 => :darkorange, 2 => :dodgerblue, 3 => :crimson)
for (j, cfl) in enumerate(cfls), (i, s) in enumerate(("OPT3", "OPT5"))
    ax = Axis(fig[i, j]; xscale=log10, yscale=log10, xlabel="points per wavelength",
        ylabel="raw rel. L2", title="$s cut cell, CFL $cfl: vs exact (solid), vs LU (dashed)")
    for m in marches
        ok = [p for p in ppws if isfinite(res[(s, cfl, m, p)].r.relL2)]
        isempty(ok) && continue
        scatterlines!(ax, ok, [res[(s, cfl, m, p)].r.relL2 for p in ok]; color=get(colors, m, :gray), label=mlabel(m))
        m === :lu && continue
        scatterlines!(ax, ok, [max(res[(s, cfl, m, p)].vsLU, 1e-16) for p in ok]; color=get(colors, m, :gray),
            linestyle=:dash, marker=:xcross)
    end
    axislegend(ax; position=:lb)
end
save(joinpath(outdir, "lumping1D.png"), fig)
println("\n-> ", joinpath(outdir, "lumping1D.png"))
