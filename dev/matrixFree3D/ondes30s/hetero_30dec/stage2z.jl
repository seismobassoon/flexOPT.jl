# Stage 2, reference: the existing z-only matrix-free march (mfDeviceMarch) on Metal Float32, homogeneous box: stage2z.jl OPT3 "100,171,216"
include("scheme.jl"); include("march.jl"); include("models.jl"); include("zonly.jl"); using Metal
sc = ARGS[1]; Ns = parse.(Int, split(ARGS[2], ",")); bk = MetalBackend(); near27 = sc == "OPT5"; P = 10; target = parse(Float64, get(ENV, "TARGET_S", "4"))
for N in Ns
    n = (N, N, N); c = CartesianIndex(cld.(n, 2)); m = heteroModel(n; amp=0.0)
    ts = @elapsed s = zonlySetup(sc, m; P, near27, quickCentre=!near27); m = nothing; GC.gc()
    run(k) = zonlyRun(s, k; src=c, rec=[c + CartesianIndex(5k, 2k, 3k) for k in 1:5], near27, backend=bk, T=Float32).seconds
    steps = clamp(round(Int, target / (run(20) / 20)), 20, 2000); GC.gc(); t = Float64[]
    for _ in 1:3; load = Sys.loadavg()[1]; push!(t, run(steps)); @printf("    z-only run %.3f s (load %.0f)\n", t[end], load); dev = Metal.device().currentAllocatedSize; global DEV = dev; GC.gc(); end
    sort!(t); v = prod(n) * steps ./ t ./ 1e6
    @printf("STAGE2 %s z-only (mfDeviceMarch) %4d^3 = %6.2f M nodes, %4d steps: %.2f ms/step, median %.1f (min %.1f, max %.1f) M nodes*steps/s, device %.2f GB = %.0f B/node, process peak %.1f GB, setup %.0f s\n",
        sc, N, prod(n) / 1e6, steps, 1e3t[2] / steps, v[2], v[3], v[1], DEV / 2^30, DEV / prod(n), Sys.maxrss() / 2^30, ts); flush(stdout)
    s = nothing; GC.gc()
end
