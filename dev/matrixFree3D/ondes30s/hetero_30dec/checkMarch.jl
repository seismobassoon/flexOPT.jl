# The reorganised march against mfDeviceMarch (src, z-only) on the KA CPU backend, Float64, small box:
#   checkMarch.jl OPT3|OPT5 40 80
include("scheme.jl"); include("march.jl"); include("models.jl"); include("zonly.jl")
sc = ARGS[1]; N = parse(Int, ARGS[2]); steps = parse(Int, ARGS[3]); n = (N, N, N); P = parse(Int, get(ARGS, 4, "6")); near27 = sc == "OPT5"
c = CartesianIndex(cld.(n, 2)); rec = [c + CartesianIndex(5, 2, 3), c + CartesianIndex(-4, 6, 1), c + CartesianIndex(0, 0, min(8, N ÷ 2 - P - 1))]
for (name, kw) in (("homogeneous", (amp=0.0,)), ("zonly 4%", (amp=0.04, wl=24.0, zonly=true)))
    m = heteroModel(n; kw...)
    ref = zonlyMarch(sc, m, steps; P, src=c, rec, near27, backend=KA.CPU(), T=Float64)
    for d in (sc == "OPT5" ? (2,) : (-1, 2))
        F = marchFunctions(sc, Float64; degree=d)
        r = Base.invokelatest(heteroMarch, F, m, steps; P, source=(node=c, dir=(0.3, 0.5, 0.8), values=sourceValues(steps)), receivers=rec)
        @printf("%s %s degree %d: max|u| at receivers %.3e, max difference to mfDeviceMarch %.2e (relative)  massLeft %.1e t1-t3 %.1e\n", sc, name, d,
            maximum(abs, ref.traces), maximum(abs, r.traces - ref.traces) / maximum(abs, ref.traces), F.massLeft, F.symm); flush(stdout)
    end
end
