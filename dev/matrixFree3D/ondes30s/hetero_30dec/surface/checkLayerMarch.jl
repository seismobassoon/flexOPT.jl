# The march against the matrices of layers.jl: periodic box, field exp(i(kx x + ky y)) f(z), 60 steps, Float64 on the KA CPU backend.
include("layers.jl"); include("layerMarch.jl"); W = W3(); BLAS.set_num_threads(1)
mat(rho, vp, vs) = (rho / 3.3, rho / 3.3 * (vp^2 - 2vs^2), rho / 3.3 * vs^2); s = (0.3 / 10.9)^2; sc(m) = (m[1], m[2] * s, m[3] * s)
crust, lid, tz, lm = sc.((mat(2.75, 6.2, 3.2), mat(3.38, 8.1, 4.5), mat(3.75, 9.3, 5.05), mat(4.4, 10.9, 6.05)))
nx, ny, nz = 8, 6, 18; node = [k <= 5 ? lm : k <= 10 ? tz : k <= 15 ? lid : crust for k in 1:nz]; bk = Dict(5 => backus([j <= 3 ? lm : tz for j in 1:10]), 10 => backus([j <= 7 ? tz : lid for j in 1:10]), 15 => backus([j <= 5 ? lid : crust for j in 1:10])); push!(bk, 17 => backus([j <= 2 ? lid : crust for j in 1:10], 0.7)); gap = Dict(k => v[1] for (k, v) in bk); an = Dict(k => v[2] for (k, v) in bk); sp = [1, 5, 6, 10, 11, 15, 16, 17, nz]
F, H = marchFunctions("OPT3", Float64; degree=2), halfFunctions(Float64); mods = [[node[k][v] for i in 1:nx, j in 1:ny, k in 1:nz] for v in 1:3]
for (load, kw, w2) in ((0.0, 0.0, 0.0), (0.6, 0.0, 0.0), (0.02, 0.09 * 0.01, 0.01))
    rows = layerRows(W, node, gap, Set(sp); load, aniso=an); kx, ky = 2π / nx, 2 * 2π / ny; A, L1, L2 = (bloch(rows[m], nz, kx, ky) for m in 1:3); Q = predictor(rows[1], nz, kx, ky)
    c0 = randn(ComplexF64, 3nz); c1 = c0 .+ 0.01 .* randn(ComplexF64, 3nz); fld(c) = [real(c[3(k-1)+f] * cis(kx * i + ky * j)) for i in 1:nx, j in 1:ny, k in 1:nz, f in 1:3]
    r = Base.invokelatest(layerMarch, F, H, mods, 60; gaps=gap, aniso=an, special=sp, load, osc=(kw > 0 ? (kw, w2) : nothing), P=(0, 0, 0, 0), init=(fld(c0), fld(c1)), periodicXY=true, keepField=true)
    u, um = c0, c1; et = eo = 0.0im; for _ in 1:60; f = zeros(ComplexF64, 3nz); f[end] = kw * (u[end] - et); en = 2et - eo + w2 * (u[end] - et); x = 2u - um; for _ in 1:2; x = x - Q * (L1 * um + L2 * u + A * x + f); end; um = u; u = x; eo = et; et = en; end
    @printf("load %.2f, oscillator %s: max difference march / matrices %.1e of the maximum %.2f\n", load, kw > 0, maximum(abs, r.field - fld(u)) / maximum(abs, fld(u)), maximum(abs, fld(u)))
end

# material varying in x, y, z (+-15 %, also inside the gaps and at the surface): symmetry of the special rows, translation, and a 20000-step march
nx, ny, nz = 12, 10, 14; f(i, j, k, a) = 1 + 0.15 * sin(2π * i / nx + a) * cos(2π * j / ny + 2a) * cos(0.4k + a)
nd = [k <= 7 ? tz : crust for k in 1:nz]; md = [[nd[k][v] * f(i, j, k, v) for i in 1:nx, j in 1:ny, k in 1:nz] for v in 1:3]
g7, d7 = backus([j <= 4 ? tz : crust for j in 1:10]); an7 = Dict(7 => ntuple(v -> [d7[v] * f(i, j, 7.4, v) for i in 1:nx, j in 1:ny], 12)); gp = Dict(7 => ntuple(v -> [g7[v] * f(i, j, 7.4, v) for i in 1:nx, j in 1:ny], 3)); sp = [1, 7, 8, nz]
function applyK(x)                                                # K u on the periodic box: full rows and special planes
    g = HGrid((nx, ny, nz), 1); w(a) = (y = zeros(nx + 2, ny + 2, nz + 2, 3); for c in 1:3, k in 1:nz, j in 0:ny+1, i in 0:nx+1; y[i+1, j+1, k+1, c] = a[mod1(i, nx), mod1(j, ny), k, c]; end; vec(permutedims(y, (4, 1, 2, 3))))
    u = w(x); mh = vec([md[v][mod1(i, nx), mod1(j, ny), clamp(k, 1, nz)] for v in 1:3, i in 0:nx+1, j in 0:ny+1, k in 0:nz+1]); y = zero(x); X, XY = Int32(nx + 2), Int32((nx + 2) * (ny + 2))
    gapOf(k) = haskey(gp, k) ? gp[k] : 1 <= k < nz ? ntuple(v -> (md[v][:, :, k] .+ md[v][:, :, k+1]) ./ 2, 3) : ntuple(v -> zeros(nx, ny), 3)
    for k in 1:nz; ml, mu_ = (PlaneMat(vec([gapOf(q)[v][mod1(i, nx), mod1(j, ny)] for v in 1:3, i in 0:nx+1, j in 0:ny+1, _ in 1:3]), Int32(3 * (k - 1) * XY)) for q in (k - 1, k)); dl, du = (haskey(an7, q) ? vec([an7[q][v > 4 ? v : v + (q < k ? 6 : 0)][mod1(i, nx), mod1(j, ny)] for v in 1:6, i in 0:nx+1, j in 0:ny+1]) : zeros(6) for q in (k - 1, k))
        for j in 1:ny, i in 1:nx; p = padIndex(i, j, k, Int32(1), X, XY)
            y[i, j, k, :] .= k in sp ? planeRow(u, H.Kl, H.Ku, ml, mu_, 1.0, p, X, XY, dl, du, Int32(k * XY), (haskey(an7, k - 1), haskey(an7, k))) : F.fK(u, mh, p, X, XY); end; end
    y
end
a, b = randn(nx, ny, nz, 3), randn(nx, ny, nz, 3); Ka, Kb = Base.invokelatest(applyK, a), Base.invokelatest(applyK, b)
@printf("varying material: asymmetry (b.Ka - a.Kb)/(|b||Ka|) %.1e\n", abs(dot(b, Ka) - dot(a, Kb)) / norm(b) / norm(Ka))
for c in 1:3; e = zeros(nx, ny, nz, 3); e[:, :, :, c] .= 1; y = Base.invokelatest(applyK, e); @printf("  translation %d: |K 1| special planes %.1e, others %.1e of |K a|\n", c, maximum(abs, y[:, :, sp, :]) / maximum(abs, Ka), maximum(abs, y[:, :, setdiff(1:nz, sp), :]) / maximum(abs, Ka)); end
r = Base.invokelatest(layerMarch, F, H, md, 20000; gaps=gp, aniso=an7, special=sp, load=0.4, P=(0, 0, 0, 0), init=(a, a), periodicXY=true, report=2000)
println("20000 steps, no sponge, random start, max|u| every 2000 steps: ", round.(r.amps; sigdigits=3))
