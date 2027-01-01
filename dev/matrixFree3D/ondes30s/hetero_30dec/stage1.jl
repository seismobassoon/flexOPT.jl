# Stage 1: every variant against the assembled operator, interior nodes, KA CPU backend Float64 (and Float32 with "32").
#   julia --project=dev/matrixFree3D/hetero/env -t 4 stage1.jl OPT3 20
include("hetero.jl"); include("models.jl")
sc = ARGS[1]; N = parse(Int, ARGS[2]); degs = length(ARGS) > 2 ? parse.(Int, split(ARGS[3], ",")) : [-1, 0, 1, 2]
ref = load(joinpath(HDIR, "outputs", "reference_$(sc)_$N.jld2"))["out"]; t = loadTables(sc); W = t.W
g = HGrid((N, N, N), (t.n - 1) ÷ 2); bk = KA.CPU(); u = ref["u"]; rg = 4:N-3
cases = (("smooth4", (amp=0.04, wl=24.0)), ("strong15", (amp=0.15, wl=12.0)), ("zonly", (amp=0.04, wl=24.0, zonly=true)))
cmp(y, r) = (r = permutedims(r, (2, 3, 4, 1)); maximum(abs, (y - r)[rg, rg, rg, :]) / maximum(abs, r[rg, rg, rg, :]))
# variant c (stored coefficients) and, for OPT5, variant a by coefficient list
lists = sc == "OPT5" ? [rowList(bk, W[:, :, :, :, :, k], t.n, Float64; tol=1e-13) for k in 1:3] : nothing
Ks = dropdims(sum(W; dims=6); dims=6); Ks[:, 1, :, :, :] .= 0; static = Dict{String,Any}()
for (name, kw) in cases
    m = padMaterial(g, heteroModel(g.n; kw...), Float64); x3 = [padField(g, u[:, :, :, :, k], Float64) for k in 1:3]
    ys = map(1:3) do k; C, lin = storeC(bk, W[:, :, :, :, :, k], t.n, t.off, m, g, Float64; soa=false); y = zero(x3[k]); productC!(bk, y, x3[k], C, lin, t.n^3, g; soa=false); unpadField(g, y); end
    @printf("%s stored coefficients (c) %-9s A %.2e   L %.2e\n", sc, name, cmp(ys[3], ref["$name/yA"]), cmp(ys[1] + ys[2], ref["$name/yL"])); flush(stdout)
    C, lin = storeC(bk, Ks, t.n, t.off, m, g, Float64; soa=false); y = zero(x3[1]); productC!(bk, y, x3[1], C, lin, t.n^3, g; soa=false); static[name] = unpadField(g, y)
    lists === nothing && continue
    ys = map(1:3) do k; y = zero(x3[k]); Base.invokelatest(productList!, bk, y, x3[k], m, lists[k], t.n, g); unpadField(g, y); end
    @printf("%s full, coefficient list (a) %-9s A %.2e   L %.2e\n", sc, name, cmp(ys[3], ref["$name/yA"]), cmp(ys[1] + ys[2], ref["$name/yL"])); flush(stdout)
end
for d in degs
    fS = bestRow(Ks, t.n, Float64; degree=d)[1]
    tg = @elapsed fs = [bestRow(W[:, :, :, :, :, k], t.n, Float64; degree=d)[1] for k in 1:3]
    for (name, kw) in cases
        m = padMaterial(g, heteroModel(g.n; kw...), Float64)
        ys = map(1:3) do k
            x = padField(g, u[:, :, :, :, k], Float64); y = zero(x); Base.invokelatest(product!, bk, y, x, m, fs[k], g); unpadField(g, y)
        end
        x = padField(g, u[:, :, :, :, 1], Float64); y = zero(x); Base.invokelatest(product!, bk, y, x, m, fS, g); yS = unpadField(g, y)
        @printf("%s degree %2d %-9s  A %.2e   L %.2e   static stiffness %.2e\n", sc, d, name, cmp(ys[3], ref["$name/yA"]), cmp(ys[1] + ys[2], ref["$name/yL"]),
            maximum(abs, (yS-static[name])[rg, rg, rg, :]) / maximum(abs, static[name][rg, rg, rg, :])); flush(stdout)
        if name == "zonly"          # the existing z-only matrix-free stencils (src mfStencils)
            sA, sL, off, lev = ref["zonly/stA"], ref["zonly/stL"], ref["zonly/off"], ref["zonly/lev"]
            yA = zeros(3, N, N, N); yL = zero(yA)
            for I in CartesianIndices((rg, rg, rg)), (q, o) in enumerate(off), f in 1:3, e in 1:3
                yA[e, I] += sA[e, f, q, lev[I]] * u[I+o, f, 3]
                yL[e, I] += sL[e, f, q, 1, lev[I]] * u[I+o, f, 1] + sL[e, f, q, 2, lev[I]] * u[I+o, f, 2]
            end
            @printf("%s degree %2d vs mfStencils  A %.2e   L %.2e\n", sc, d, cmp(ys[3], yA), cmp(ys[1] + ys[2], yL))
        end
    end
end
