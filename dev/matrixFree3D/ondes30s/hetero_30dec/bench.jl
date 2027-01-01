# Product-level timing on Metal Float32: julia --project=... bench.jl OPT3 128 [degrees]
include("hetero.jl"); include("models.jl"); using Metal
sc = ARGS[1]; N = parse(Int, ARGS[2]); degs = parse.(Int, split(get(ARGS, 3, "-1,0,1,2"), ","))
t = loadTables(sc); g = HGrid((N, N, N), (t.n - 1) ÷ 2); bk = MetalBackend(); T = Float32
A5 = t.W[:, :, :, :, :, 3]
mv = MtlArray(padMaterial(g, heteroModel(g.n; wl=32.0), T)); x = MtlArray(padField(g, randn(T, N, N, N, 3), T)); y = similar(x); y .= 0
for d in degs, split in (false, true)
    tg = @elapsed f, info = rowFunction(A5, t.n, T; degree=d, split)
    tc = @elapsed (Base.invokelatest(product!, bk, y, x, mv, f, g); KA.synchronize(bk))
    for wg in ((32, 4, 2), (64, 1, 1))
        Base.invokelatest(product!, bk, y, x, mv, f, g; wg); KA.synchronize(bk)
        ts = [(@elapsed (for _ in 1:5; Base.invokelatest(product!, bk, y, x, mv, f, g; wg); end; KA.synchronize(bk))) / 5 for _ in 1:3]
        @printf("%s %d^3 degree %2d split %d nnz %5d wg %-11s compile %.1f s  %.2f ms (min %.2f max %.2f)  %.0f M node-products/s\n", sc, N, d, split, info.nnz, wg, tc,
            1e3sort(ts)[2], 1e3minimum(ts), 1e3maximum(ts), N^3 / sort(ts)[2] / 1e6); flush(stdout)
    end
end
