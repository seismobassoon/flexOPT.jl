# Stage 2, Metal Float32, uncut box: ms/step of the heterogeneous march (three repeats, compilation excluded).
#   stage2.jl OPT3 "-1,2" "100,171,216"
include("march.jl"); include("models.jl"); using Metal
sc = ARGS[1]; degs = parse.(Int, split(ARGS[2], ",")); Ns = parse.(Int, split(ARGS[3], ",")); bk = MetalBackend()
target = parse(Float64, get(ENV, "TARGET_S", "4")); P = 10
gb(x) = x / 2^30
for d in degs
    F = marchFunctions(sc, Float32; degree=d)
    for N in Ns
        n = (N, N, N); c = CartesianIndex(cld.(n, 2)); m = heteroModel(n; amp=0.04, wl=32.0)
        go(steps, rep) = Base.invokelatest(heteroMarch, F, m, steps; backend=bk, P, source=(node=c, dir=(0.3, 0.5, 0.8), values=sourceValues(steps)),
            receivers=[c + CartesianIndex(5k, 2k, 3k) for k in 1:5], repeats=rep)
        base = Metal.device().currentAllocatedSize
        t1 = go(10, 1).times[1] / 10; GC.gc(); steps = clamp(round(Int, target / t1), 20, 2000)
        r = go(steps, 3); s = sort(r.times); v = prod(n) * steps ./ s ./ 1e6; dev = Metal.device().currentAllocatedSize
        @printf("STAGE2 %s hetero degree %2d %4d^3 = %6.2f M nodes, %4d steps: %.2f ms/step, median %.1f (min %.1f, max %.1f) M nodes*steps/s, arrays %.0f B/node, device %.2f GB, process peak %.1f GB, load %.0f, max|u| %.2e\n",
            sc, d, N, prod(n) / 1e6, steps, 1e3s[2] / steps, v[2], v[3], v[1], r.bytes / prod(n), gb(dev), gb(Sys.maxrss()), Sys.loadavg()[1], r.amax); flush(stdout)
        m = nothing; GC.gc()
    end
end
