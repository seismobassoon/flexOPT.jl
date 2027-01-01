# Rotated-loop row functions, Metal Float32, product level + check against rowFunction: benchRot.jl OPT5 96 degrees
include("hetero.jl"); include("models.jl"); using Metal
sc = ARGS[1]; N = parse(Int, ARGS[2]); degs = parse.(Int, Base.split(ARGS[3], ","))
t = loadTables(sc); g = HGrid((N, N, N), (t.n - 1) ÷ 2); bk = MetalBackend(); T = Float32; A5 = t.W[:, :, :, :, :, 3]
mv = MtlArray(padMaterial(g, heteroModel(g.n; wl=32.0), T)); x = MtlArray(padField(g, randn(T, N, N, N, 3), T)); y = similar(x); y .= 0; y2 = similar(y)
for d in degs
    f0, _ = rowFunction(A5, t.n, T; degree=d, split=false); y2 .= 0; Base.invokelatest(product!, bk, y2, x, mv, f0, g); KA.synchronize(bk)
    for split in (false, true), wg in ((32, 4, 2),)
        f, info = rowFunctionRot(A5, t.n, T; degree=d, split)
        tc = @elapsed (Base.invokelatest(product!, bk, y, x, mv, f, g; wg); KA.synchronize(bk))
        r = sort([(@elapsed (for _ in 1:5; Base.invokelatest(product!, bk, y, x, mv, f, g; wg); end; KA.synchronize(bk))) / 5 for _ in 1:3])
        @printf("%s %d^3 rot degree %2d split %d nnz %5d compile %.1f s  %.2f ms (min %.2f max %.2f)  %.0f M node-products/s  vs unrotated %.1e (sym %.0e)\n", sc, N, d, split, info.nnz,
            tc, 1e3r[2], 1e3r[1], 1e3r[3], N^3 / r[2] / 1e6, maximum(abs, y .- y2) / maximum(abs, y2), info.symmetry); flush(stdout)
    end
end
