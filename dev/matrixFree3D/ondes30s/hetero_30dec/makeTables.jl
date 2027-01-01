# outputs/tables_<scheme>.jld2 : julia --project=dev/matrixFree3D/hetero/env makeTables.jl OPT3|OPT5
include("scheme.jl")
for sc in ARGS
    t = buildTables(sc)
    jldsave(joinpath(@__DIR__, "outputs", "tables_$sc.jld2"); W=t.W, R=t.R, off=t.off, n=t.n, T=t.T)
end
