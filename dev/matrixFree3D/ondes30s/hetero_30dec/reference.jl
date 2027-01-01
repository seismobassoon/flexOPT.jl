# Reference products of the ASSEMBLED heterogeneous operator (numericalOperatorConstruction, the volume path of
# run3D.jl) and of the existing z-only matrix-free stencils; saved to outputs/reference_<scheme>_<n>.jld2.
#   julia --project=dev/matrixFree3D/hetero/env -t 6 reference.jl OPT3 24
include("scheme.jl"); include("models.jl")
using Random, SparseArrays
using .flexOPT: BoundaryConditionSet, mfPreparedStub, mfStencils
sc = ARGS[1]; n = ntuple(_ -> parse(Int, ARGS[2]), 3)
par = schemeParams(sc); @time recipe = cachedRecipe(par, "elastic3D_$sc")
timeMarching = recipe["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
Random.seed!(1); u = randn(n..., 3, 3)                            # (x, y, z, field, time level)
out = Dict{String,Any}("u" => u, "n" => n)
for (name, kw) in (("smooth4", (amp=0.04, wl=24.0)), ("strong15", (amp=0.15, wl=12.0)), ("zonly", (amp=0.04, wl=24.0, zonly=true)))
    m = heteroModel(n; kw...)
    fam = (models=m, modelPoints=getModelPoints(m[1], 3, timeMarching), Δ=(1.0, 1.0, 1.0, 1.0), modelName="hetero_$name")
    t = @elapsed sys = prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe, "modelFam" => fam,
        "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing,
        "boundaryConditions" => BoundaryConditionSet(free_surface=nothing, cerjan=nothing, material_mask=nothing),
        "representation" => "matrixfree"))["numOperators"])
    sys.spaceShape == n || error("grid $(sys.spaceShape)")
    yA = sys.A_unknown * vec(u[:, :, :, :, 3]); yL = sys.L_known * vec(u[:, :, :, :, 1:2])
    out["$name/yA"] = reshape(yA, 3, n...); out["$name/yL"] = reshape(yL, 3, n...)
    @printf("%s %s: assembled in %.1f s, nnz A %d, max|Au| %.3e max|Lu| %.3e\n", sc, name, t, nnz(sys.A_unknown), maximum(abs, yA), maximum(abs, yL)); flush(stdout)
    if name == "zonly"
        st, lev = mfStencils(flexOPT.CutCellScheme(par), m, n, mfPreparedStub(n))
        out["zonly/stA"] = st.A; out["zonly/stL"] = st.L; out["zonly/off"] = st.off; out["zonly/lev"] = lev
    end
    jldsave(joinpath(@__DIR__, "outputs", "reference_$(sc)_$(n[1]).jld2"); out)
end
