# Variant a by coefficient list, Metal Float32, product level: benchList.jl OPT5 64
include("hetero.jl"); include("models.jl"); using Metal
sc = ARGS[1]; N = parse(Int, ARGS[2]); t = loadTables(sc); g = HGrid((N, N, N), (t.n - 1) ÷ 2); bk = MetalBackend(); T = Float32
L = rowList(bk, t.W[:, :, :, :, :, 3], t.n, T); mv = MtlArray(padMaterial(g, heteroModel(g.n; wl=32.0), T))
x = MtlArray(padField(g, randn(T, N, N, N, 3), T)); y = similar(x); y .= 0
Base.invokelatest(productList!, bk, y, x, mv, L, t.n, g); KA.synchronize(bk)
r = sort([(@elapsed (Base.invokelatest(productList!, bk, y, x, mv, L, t.n, g); KA.synchronize(bk))) for _ in 1:3])
C, lin = storeC(bk, t.W[:, :, :, :, :, 3], t.n, t.off, mv, g, T; soa=false); y2 = similar(y); y2 .= 0; productC!(bk, y2, x, C, lin, t.n^3, g; soa=false)
@printf("%s %d^3 full nodal, list nnz %d: %.1f ms (min %.1f max %.1f) %.2f M node-products/s; vs stored %.1e\n", sc, N, L.nnz, 1e3r[2], 1e3r[1], 1e3r[3], N^3 / r[2] / 1e6, maximum(abs, y .- y2) / maximum(abs, y2))
