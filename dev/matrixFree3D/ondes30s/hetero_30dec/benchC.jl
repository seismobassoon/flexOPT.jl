# Variant c (stored coefficients), Metal Float32, product level: benchC.jl OPT3 128
include("hetero.jl"); include("models.jl"); using Metal
sc = ARGS[1]; N = parse(Int, ARGS[2]); t = loadTables(sc); g = HGrid((N, N, N), (t.n - 1) ÷ 2); bk = MetalBackend(); T = Float32; nq = t.n^3
A5 = t.W[:, :, :, :, :, 3]; mv = MtlArray(padMaterial(g, heteroModel(g.n; wl=32.0), T))
x = MtlArray(padField(g, randn(T, N, N, N, 3), T)); y = similar(x); y .= 0; y2 = similar(x); y2 .= 0
sc == "OPT3" && (Base.invokelatest(product!, bk, y2, x, mv, rowFunction(A5, t.n, T)[1], g); KA.synchronize(bk))
for soa in (true, false)
    ts = @elapsed C, lin = storeC(bk, A5, t.n, t.off, mv, g, T; soa)
    productC!(bk, y, x, C, lin, nq, g; soa); KA.synchronize(bk)
    sc == "OPT3" && @printf("   vs variant a in Float32: %.1e\n", maximum(abs, y .- y2) / maximum(abs, y2))
    for wg in ((32, 4, 2), (8, 8, 4))
        productC!(bk, y, x, C, lin, nq, g; soa, wg); KA.synchronize(bk)
        r = sort([(@elapsed (for _ in 1:5; productC!(bk, y, x, C, lin, nq, g; soa, wg); end; KA.synchronize(bk))) / 5 for _ in 1:3])
        @printf("%s %d^3 stored %s wg %-10s %.2f ms (min %.2f max %.2f)  %.0f M node-products/s, %d B/node per table, store %.1f s\n", sc, N, soa ? "SoA" : "AoS", wg,
            1e3r[2], 1e3r[1], 1e3r[3], N^3 / r[2] / 1e6, 36nq, ts); flush(stdout)
    end
    C = nothing; GC.gc()
end
