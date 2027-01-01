# dev/matrixFree3D/hetero/surface/relief.jl  (Claude, 23 Dec 2026)
# Seafloor of any height across several cells, steps included (a height field zs(x, y)), symmetric. The OPT3 cell operator is a finite-element form with corrections: along each direction d without derivative, f g -> f g + (h^2/12) d_d f d_d g
# (this turns the weights 1/3, 1/6 of a linear element into 5/12, 1/12, the OPT weights). Each term is a positive form, so it can be integrated over the solid part of a cut cell only: K and M stay symmetric and positive for every relief.
# Nodes with too little rock around them (weight < theta) are not unknowns: u = linear extrapolation E of the first two good nodes below; K -> E' K E, M -> E' M E (symmetric again, linear fields kept). Lumped mass D = row sums of E' M E.
# March: y = -D^-1 K u, u+ = 2u - u- + 2y - D^-1 (M + K/12) y, energy conserved if 2D - (M + K/12) > 0 and the eigenvalues of (2 D^-1 - D^-1 A D^-1) K stay below 4.
# Material: in every quadrature column of every cell the VTI Backus average of the solid part. Water and load act along the normal (-zx, -zy, 1) of the seafloor.
# Units: h = 1; mat(i, j, z) = (rho, lam, mu) already scaled (sc of box30.jl); heights in node planes (z = k on plane k).
using LinearAlgebra, Random
const GX3 = ((0.5 - sqrt(0.15), 5 / 18), (0.5, 8 / 18), (0.5 + sqrt(0.15), 5 / 18)); const GX2 = ((0.5 - sqrt(1 / 12), 0.5), (0.5 + sqrt(1 / 12), 0.5))
function vti(q)                                                     # thin layers -> (rho, A, C, F, L, N)
    n = length(q); r = a = c = f = l = m = 0.0; for (rho, lam, mu) in q; M = lam + 2mu; r += rho; a += 4mu * (lam + mu) / M; c += 1 / M; f += lam / M; l += 1 / mu; m += mu; end
    C = n / c; f /= n; (r / n, a / n + f^2 * C, C, f * C, n / l, m / n)
end
"stiffness (3 x 3 x 8 x 8) and mass (8 x 8) of one cell; zs = seafloor heights at the 4 corners (x first), relative to the bottom of the cell; mt(x, y, z) material in the cell"
function cell!(Ke, Me, zs, mt; ns=6)
    fill!(Ke, 0.0); fill!(Me, 0.0); minimum(zs) <= 0 && maximum(zs) <= 0 && return false; G = zeros(8, 8); full = minimum(zs) >= 1; w12 = (1.0, 1 / 12, 1 / 144, 1 / 1728)
    for (x, wx) in GX3, (y, wy) in GX3
        s = clamp(zs[1] * (1 - x) * (1 - y) + zs[2] * x * (1 - y) + zs[3] * (1 - x) * y + zs[4] * x * y, 0.0, 1.0); s <= 1e-9 && continue
        rho, A, C, F, L, N = vti([mt(x, y, s * (i - 0.5) / ns) for i in 1:ns])
        for (zq, wz) in GX2; z = s * zq; w = wx * wy * wz * s
            for a in 0:7; X = (a & 1, (a >> 1) & 1, a >> 2); p = (x, y, z); for m in 0:7; v = 1.0; for d in 1:3; one_ = X[d] == 1; v *= (m >> (d - 1)) & 1 == 1 ? (one_ ? 1.0 : -1.0) : (one_ ? p[d] : 1 - p[d]); end; G[a+1, m+1] = v; end; end
            for m in 0:7; c = w * rho * w12[count_ones(m)+1]; @inbounds for b in 1:8, a in 1:8; Me[a, b] += c * G[a, m+1] * G[b, m+1]; end; end
            for d in 1:3; o = 7 & ~(1 << (d - 1)); for m in 0:7; m & ~o == 0 || continue; q = m | (1 << (d - 1)); c = w * w12[count_ones(m)+1]        # d_d f d_d g, corrections along the two others
                k = d == 1 ? (A, N, L) : d == 2 ? (N, A, L) : (L, L, C); @inbounds for b in 1:8, a in 1:8; g = c * G[a, q+1] * G[b, q+1]; for e in 1:3; Ke[e, e, a, b] += k[e] * g; end; end; end; end
            for (d, e, l, mu) in ((1, 2, A - 2N, N), (1, 3, F, L), (2, 3, F, L)); o = 6 - d - e; for m in (0, 1 << (o - 1)); c = w * w12[count_ones(m)+1]; p, q = m | (1 << (d - 1)), m | (1 << (e - 1))
                @inbounds for b in 1:8, a in 1:8; g = c * (l * G[a, p+1] * G[b, q+1] + mu * G[a, q+1] * G[b, p+1]); Ke[d, e, a, b] += g; Ke[e, d, b, a] += g; end; end; end
        end
    end
    true
end
wrapi(i, n, per) = per ? mod1(i, n) : i
"""
    relief(zs, mat, kb, nz; theta, per, load, osc): operator of all the cells above plane kb. zs = nx x ny heights in planes; load = mass per area, osc = (kw, w1^2) per point (nx x ny arrays) or nothing.
skin = mass per area of a thin soft sediment (rho H / (rho0 h)) moving with the rock, on the three components: zs is then the top of the HARD rock. A soft layer must not enter the Backus average of the top cell (it carries no stress at the
sea floor: delays wrong by seconds).
K[c, d, q, i, j, l], M[c, d, q, ...] couple node (i, j, kb - 1 + l) with its neighbour q (27, x first)."""
function relief(zs, mat, kb, nz; theta=0.15, per=(true, true), load=nothing, skin=nothing, osc=nothing)
    nx, ny = size(zs); nl = nz - kb + 1; K = zeros(Float32, 3, 3, 27, nx, ny, nl); M = zeros(Float32, 3, 3, 27, nx, ny, nl); W = zeros(nx, ny, nl); ed(i, n, p) = p ? mod1(i, n) : clamp(i, 1, n); H(i, j) = zs[ed(i, nx, per[1]), ed(j, ny, per[2])]
    maximum(zs) <= nz + 1e-9 && minimum(zs) >= kb + 1 || error("the seafloor must stay between planes $(kb + 1) and $nz")
    for ci in 0:1, cj in 0:1; Threads.@threads for j0 in (per[2] ? (1+cj:2:ny) : (cj:2:ny)); Ke, Me = zeros(3, 3, 8, 8), zeros(8, 8)            # four colours: no two threads on the same column (ny even if periodic)
        for i0 in (per[1] ? (1+ci:2:nx) : (ci:2:nx)), l in 1:nl-1; z0 = kb + l - 1; h4 = (H(i0, j0), H(i0 + 1, j0), H(i0, j0 + 1), H(i0 + 1, j0 + 1)) .- z0
            cell!(Ke, Me, h4, (x, y, z) -> mat(i0 + x, j0 + y, z0 + z)) || continue
            for a in 0:7; X = (a & 1, (a >> 1) & 1, a >> 2); i, j, k = wrapi(i0 + X[1], nx, per[1]), wrapi(j0 + X[2], ny, per[2]), l + X[3]; (1 <= i <= nx && 1 <= j <= ny) || continue
                for b in 0:7; Y = (b & 1, (b >> 1) & 1, b >> 2); q = 14 + (Y[1] - X[1]) + 3(Y[2] - X[2]) + 9(Y[3] - X[3]); for d in 1:3, c in 1:3; K[c, d, q, i, j, k] += Ke[c, d, a+1, b+1]; end; for c in 1:3; M[c, c, q, i, j, k] += Me[a+1, b+1]; end; end; end; end; end; end
    Threads.@threads for j in 1:ny; for i in 1:nx, l in 1:nl; W[i, j, l] = sum(M[1, 1, q, i, j, l] for q in 1:27) / mat(i, j, min(kb + l - 1, H(i, j)) - 1e-6)[1]; end; end
    # water: weights of u at the seafloor point of each column, along the normal
    sea = [(l = clamp(floor(Int, zs[i, j] + 1e-9) - kb + 1, 1, nl - 1); f = zs[i, j] - (kb + l - 1); (l, f, -(H(i + 1, j) - H(i - 1, j)) / 2, -(H(i, j + 1) - H(i, j - 1)) / 2)) for i in 1:nx, j in 1:ny]
    load === nothing || for (I, s) in zip(CartesianIndices(sea), sea); i, j = I[1], I[2]; l, f, gx, gy = s; g = (gx, gy, 1.0); for (a, wa) in ((0, 1 - f), (1, f)), (b, wb) in ((0, 1 - f), (1, f)), d in 1:3, c in 1:3; M[c, d, 14+9(b-a), i, j, l+a] += load[i, j] * wa * wb * g[c] * g[d]; end; end
    skin === nothing || for (I, s) in zip(CartesianIndices(sea), sea); i, j = I[1], I[2]; l, f = s; for (a, wa) in ((0, 1 - f), (1, f)), (b, wb) in ((0, 1 - f), (1, f)), c in 1:3; M[c, c, 14+9(b-a), i, j, l+a] += skin[i, j] * wa * wb; end; end
    # nodes without enough rock: chain[l] = (l1, a) u_l = (1 + a) u_l1 - a u_(l1 - 1); 0: a good node; -1: outside
    ext = zeros(Int8, nx, ny, nl); for j in 1:ny, i in 1:nx, l in 3:nl; ok = W[i, j, l] >= theta; ok && continue; any(q -> M[1, 1, q, i, j, l] != 0, 1:27) || (ext[i, j, l] = -1; continue); g = l - 1; while g > 2 && W[i, j, g] < theta; g -= 1; end; ext[i, j, l] = l - g; end
    (; K, M, W, ext, kb, nl, sea, zs, per, theta, osc)
end
function extend!(u, R); nx, ny = size(R.zs); @inbounds for l in 1:R.nl, j in 1:ny, i in 1:nx; a = R.ext[i, j, l]; a > 0 && for c in 1:3; u[c, i, j, l] = (1 + a) * u[c, i, j, l-a] - a * u[c, i, j, l-a-1]; end; a < 0 && (u[1, i, j, l] = u[2, i, j, l] = u[3, i, j, l] = 0); end; u; end
function gather!(y, R); nx, ny = size(R.zs); @inbounds for l in 1:R.nl, j in 1:ny, i in 1:nx; a = R.ext[i, j, l]; a > 0 && for c in 1:3; v = y[c, i, j, l]; y[c, i, j, l-a] += (1 + a) * v; y[c, i, j, l-a-1] -= a * v; y[c, i, j, l] = 0; end; end; y; end
function stencil!(y, S, u, R); nx, ny = size(R.zs)
    Threads.@threads for j in 1:ny; @inbounds for l in 1:R.nl, i in 1:nx; v1 = v2 = v3 = 0.0; for q in 1:27; k = l + (q - 1) ÷ 9 - 1; 1 <= k <= R.nl || continue; a, b = i + mod(q - 1, 3) - 1, j + mod((q - 1) ÷ 3, 3) - 1; R.per[1] ? (a = mod1(a, nx)) : 1 <= a <= nx || continue; R.per[2] ? (b = mod1(b, ny)) : 1 <= b <= ny || continue
        for d in 1:3; x = u[d, a, b, k]; v1 += S[1, d, q, i, j, l] * x; v2 += S[2, d, q, i, j, l] * x; v3 += S[3, d, q, i, j, l] * x; end; end; y[1, i, j, l] = v1; y[2, i, j, l] = v2; y[3, i, j, l] = v3; end; end; y; end
"E' S E u"
apply(S, u, R) = (v = extend!(copy(u), R); gather!(stencil!(similar(v), S, v, R), R))
"lumped mass: a 3 x 3 block per node (row sums of E' M E, the water load along the normal couples the components), identity on nodes that are not unknowns"
lumped(R) = (d = zeros(3, 3, size(R.zs)..., R.nl); for c in 1:3; e = zeros(3, size(R.zs)..., R.nl); e[c, :, :, :] .= 1; d[:, c, :, :, :] .= apply(R.M, e, R); end; for l in 1:R.nl, J in CartesianIndices(R.zs); R.ext[J, l] != 0 && (d[:, :, J, l] .= Matrix(1.0I, 3, 3)); end; d)
"""
column(H; hs, sed, c, rho): vertical first mode of water (thickness H) + soft sediment (hs; sed = (rho, lam, mu)) standing on the rock, free at the top: (total mass, mass of the mode, w1^2 in 1/s^2).
Without sediment: 8/pi^2 of the mass, w1 = pi c / 2H, as `water(:osc)`. The sediment lengthens the resonance (0.5 km at 1.9 km/s under 7.4 km of water: 19.7 -> 20.2 s), which matters within some seconds of it."""
function column(H; hs=0.0, sed=(1.9, 1.9 * (1.9^2 - 2 * 0.5^2), 1.9 * 0.5^2), c=1.5, rho=1.03, n=400)
    H + hs < 1e-3 && return (0.0, 0.0, 1.0); L = [(hs, sed[1], sed[2] + 2sed[3]), (H, rho, rho * c^2)]; m = zeros(n + 1); k = zeros(n); tot = hs * sed[1] + H * rho; T = hs / sqrt(L[1][3] / L[1][2]) + H / c; i = 1
    for (t, r, M) in L; t <= 0 && continue; q = max(1, round(Int, n * (t / sqrt(M / r)) / T)); q = min(q, n - i + 1); (t, r, M) === L[2] && (q = n - i + 1); d = t / q; for _ in 1:q; m[i] += r * d / 2; m[i+1] += r * d / 2; k[i] = M / d; i += 1; end; end; nn = i - 1
    d = [(j < nn ? k[j] + k[j+1] : k[j]) / m[j+1] for j in 1:nn]; e = [-k[j+1] / sqrt(m[j+1] * m[j+2]) for j in 1:nn-1]; w2, v = (x = eigen(SymTridiagonal(d, e), 1:1); (x.values[1], x.vectors[:, 1])); p = sum(sqrt(m[j+1]) * v[j] for j in 1:nn); (tot, p^2, w2)      # v normalised: sum m phi^2 = 1
end

"""massBlocks(R; low = 0, target = 1.6): `lumped`, made safe: the march needs D^-1 A < 2 (A = E'(M + K/12)E); the largest eigenvalue is found by power iteration and the blocks where its vector sits are increased until it is below `target`.
Larger blocks change the local mass by (1 - A/D)^2, only on the few nodes concerned. Returns (blocks, eigenvalue before, after, number of nodes changed). low = mass of the gap below plane kb."""
function massBlocks(R; low=0.0, target=1.6, it=60)
    d = lumped(R); low isa Number && (low = fill(low, size(R.zs))); for J in CartesianIndices(R.zs), c in 1:3; d[c, c, J, 1] += low[J]; end; A = R.M .+ R.K ./ 12; ch = falses(size(R.ext)); first_ = 0.0; lam = 0.0; Random.seed!(7)
    sumv(v) = dropdims(sum(abs2, v; dims=1); dims=1)
    for t in 1:120
        Li = zeros(size(d)); for J in CartesianIndices(R.ext); b = Symmetric(d[:, :, J]); if eigmin(b) < 0.02; d[:, :, J] .+= (0.05 - eigmin(b)) * Matrix(1.0I, 3, 3); ch[J] = true; b = Symmetric(d[:, :, J]); end; Li[:, :, J] .= inv(b); end
        mul(L, v) = (o = zero(v); for J in CartesianIndices(R.ext); o[:, J] .= L[:, :, J] * v[:, J]; end; o); v = randn(3, size(R.ext)...); for J in CartesianIndices(R.ext); R.ext[J] == 0 || (v[:, J] .= 0); end
        a = b1 = zeros(0, 0, 0); for q in 1:it; w = apply(A, v, R); for J in CartesianIndices(R.zs); w[:, J, 1] .+= low[J] .* v[:, J, 1]; end; w = mul(Li, w); lam = norm(w) / norm(v); q == 12 && (b1 = sumv(v); a = sumv(w)); v = w ./ norm(w); end; t == 1 && (first_ = lam); lam <= target && return (d, first_, lam, count(ch))
        n = size(a); hot = CartesianIndex{3}[]                # all bad places at once: local growth of the 12th iteration in a window of 5 x 5 columns, or the global vector
        for J in CartesianIndices(R.zs); wi = max(1, J[1] - 2):min(n[1], J[1] + 2), max(1, J[2] - 2):min(n[2], J[2] + 2); x = sum(view(a, wi..., :)); x > target^2 * sum(view(b1, wi..., :)) || continue; m = maximum(view(a, wi..., :)); for l in 1:n[3]; a[J, l] > 0.1m && push!(hot, CartesianIndex(J, l)); end; end
        g = sumv(v); append!(hot, findall(g .> 0.1maximum(g))); for J in unique(hot); d[:, :, J] .*= 1.15; ch[J] = true; end
    end
    error("relief: mass blocks not safe, D^-1 A up to $lam")
end
"""taper(zs, L, w; level): floor for matched layers: `level` (a whole plane) in the L[d] layer nodes and the 3 columns beside them, the true floor from w columns further in, smooth cosine between. Only the margin outside the region studied changes."""
function taper(zs, L, w; level=round(sum(zs) / length(zs))); n = size(zs); c(i, n, L) = L == 0 ? 1.0 : (x = clamp((min(i, n + 1 - i) - L - 3) / w, 0.0, 1.0); (1 - cospi(x)) / 2)
    [level + (zs[i, j] - level) * c(i, n[1], L[1]) * c(j, n[2], L[2]) for i in 1:n[1], j in 1:n[2]]; end
"""seaLoads(H, hs; ...) -> (load, osc, skin) of `relief`: H, hs = nx x ny thickness of water and of soft sediment (km). The first vertical mode of the pair is an oscillator, the rest of the vertical mass a load along the normal; the sediment moves
sideways with the rock (skin). osc = (stiffness kw, (w1 dt)^2), switched off where the mode is too fast for the step (w1 dt > 0.5)."""
function seaLoads(H, hs; dt, h, rho0, sed=(1.9, 1.9 * (1.9^2 - 2 * 0.5^2), 1.9 * 0.5^2)); q = map((a, b) -> (c = column(a; hs=b, sed); on = c[3] * dt^2 < 0.25 && c[1] > 0; (c[1], on ? c[2] : 0.0, on ? c[3] * dt^2 : 0.0)), H, hs); r = rho0 * h; sk = hs .* sed[1] ./ r
    (load=(first.(q) .- getindex.(q, 2)) ./ r .- sk, osc=(getindex.(q, 2) .* last.(q) ./ r, last.(q)), skin=sk); end
# ---- kernels of the march (u, y: padded vectors of layerMarch; halo 1). Slab rows (matched layers) keep the force of pml.jl
using KernelAbstractions
@inline rnode(i, j, l, kb::Int32, nx::Int32, nxy::Int32) = Int32(3) * (Int32(i) + Int32(j) * nx + (kb + Int32(l) - Int32(1)) * nxy)
@kernel function k_tie!(u, @Const(ext), kb::Int32, nx::Int32, nxy::Int32)                            # u on the tied nodes, from the bottom up
    i, j, l = @index(Global, NTuple); a = Int32(ext[i, j, l]); q = rnode(i, j, l, kb, nx, nxy); T = eltype(u)
    if a > 0; g = q - a * Int32(3) * nxy; @inbounds for c in Int32(1):Int32(3); u[q+c] = T(1 + a) * u[g+c] - T(a) * u[g-Int32(3)*nxy+c]; end; end
    if a < 0; @inbounds for c in Int32(1):Int32(3); u[q+c] = zero(T); end; end
end
@kernel function k_stencil!(t, @Const(S), @Const(u), nl::Int32, kb::Int32, nx::Int32, nxy::Int32)
    i, j, l = @index(Global, NTuple); T = eltype(t); q0 = rnode(i, j, l, kb, nx, nxy); v1 = v2 = v3 = zero(T); q = Int32(0)
    for dl in Int32(-1):Int32(1), dj in Int32(-1):Int32(1), di in Int32(-1):Int32(1); q += Int32(1); k = Int32(l) + dl; (k >= Int32(1) && k <= nl) || continue; p = q0 + Int32(3) * (di + dj * nx + dl * nxy)
        @inbounds for d in Int32(1):Int32(3); x = u[p+d]; v1 += S[1, d, q, i, j, l] * x; v2 += S[2, d, q, i, j, l] * x; v3 += S[3, d, q, i, j, l] * x; end; end
    @inbounds begin; t[1, i, j, l] = v1; t[2, i, j, l] = v2; t[3, i, j, l] = v3; end
end
@kernel function k_reliefWater!(t, e, eo, @Const(u), @Const(sea), @Const(osc), kb::Int32, nx::Int32, nxy::Int32, k::Int32, n::NTuple{3,Int32}, P, d, L, Z)       # the water pulls along the normal of the seafloor
    i, j = @index(Global, NTuple); T = eltype(t)
    @inbounds begin; l = unsafe_trunc(Int32, sea[1, i, j]); f, gx, gy = sea[2, i, j], sea[3, i, j], sea[4, i, j]; q = rnode(i, j, l, kb, nx, nxy); r = q + Int32(3) * nxy; w = (one(T) - f) * (gx * u[q+Int32(1)] + gy * u[q+Int32(2)] + u[q+Int32(3)]) + f * (gx * u[r+Int32(1)] + gy * u[r+Int32(2)] + u[r+Int32(3)])
        et = e[i, j]; F = osc[1, i, j] * (w - et); F0 = (one(T) - f) * F; F1 = f * F; t[1, i, j, l] += gx * F0; t[2, i, j, l] += gy * F0; t[3, i, j, l] += F0; t[1, i, j, l+Int32(1)] += gx * F1; t[2, i, j, l+Int32(1)] += gy * F1; t[3, i, j, l+Int32(1)] += F1
        G = edgeFactors(i, j, k, n, P, d, L, Z)[1]; eo[i, j] = et + G * (et - eo[i, j]) + G * osc[2, i, j] * (w - et); end
end
@kernel function k_gather!(t, @Const(ext), nl::Int32)                # E' t, one column at a time
    i, j = @index(Global, NTuple); T = eltype(t)
    @inbounds for l in Int32(3):nl; a = Int32(ext[i, j, l]); if a > 0; g = l - a; for c in Int32(1):Int32(3); v = t[c, i, j, l]; t[c, i, j, g] += T(1 + a) * v; t[c, i, j, g-Int32(1)] -= T(a) * v; t[c, i, j, l] = zero(T); end; end; end
end
@kernel function k_reliefForce!(y, @Const(t), @Const(Di), kb::Int32, nx::Int32, nxy::Int32, n::NTuple{3,Int32}, L::NTuple{2,Int32}, tw)              # l = 1: y holds the (not divided) force of the gap below. tw: water force only, for the rows of the layers
    i, j, l = @index(Global, NTuple); q = rnode(i, j, l, kb, nx, nxy); T = eltype(y); lay = (L[1] > 0 && (i <= L[1] + 1 || i > n[1] - L[1] - 1)) || (L[2] > 0 && (j <= L[2] + 1 || j > n[2] - L[2] - 1))
    @inbounds begin; f1, f2, f3 = -tw[1, i, j, l], -tw[2, i, j, l], -tw[3, i, j, l]; if !lay; f1 -= t[1, i, j, l]; f2 -= t[2, i, j, l]; f3 -= t[3, i, j, l]; if l == 1; f1 += y[q+Int32(1)]; f2 += y[q+Int32(2)]; f3 += y[q+Int32(3)]; end; end
        for c in Int32(1):Int32(3); v = Di[c, 1, i, j, l] * f1 + Di[c, 2, i, j, l] * f2 + Di[c, 3, i, j, l] * f3; y[q+c] = lay ? y[q+c] + v : v; end; end
end
@kernel function k_reliefSecond!(um, @Const(u), @Const(y), @Const(t), @Const(ylow), @Const(Di), kb::Int32, nx::Int32, nxy::Int32, n::NTuple{3,Int32}, P, d, L, Z)
    i, j, l = @index(Global, NTuple); q = rnode(i, j, l, kb, nx, nxy); T = eltype(um); G1, G2, G3 = edgeFactors(i, j, kb + Int32(l) - Int32(1), n, P, d, L, Z)
    @inbounds begin; a1, a2, a3 = t[1, i, j, l], t[2, i, j, l], t[3, i, j, l]; if l == 1; a1 -= ylow[1, i, j]; a2 -= ylow[2, i, j]; a3 -= ylow[3, i, j]; end
        for c in Int32(1):Int32(3); a = Di[c, 1, i, j, l] * a1 + Di[c, 2, i, j, l] * a2 + Di[c, 3, i, j, l] * a3; um[q+c] = u[q+c] + G1 * (u[q+c] - um[q+c]) - G3 * u[q+c] + G2 * (T(2) * y[q+c] - a); end; end
end
@kernel function k_lowPlane!(ylow, @Const(y), ml, mu_, fl::F1, fu::F2, h::Int32, nx::Int32, nxy::Int32, k0::Int32, has, @Const(dl), @Const(du)) where {F1,F2}      # -(M + K/12) y of the gap below plane kb
    i, j = @index(Global, NTuple); p = pindex(i, j, h, nx, k0); a = planeRow(y, fl, fu, ml, mu_, eltype(ylow)(1 / 12), p, nx, nxy, dl, du, k0, has); @inbounds begin; ylow[1, i, j] = -a[1]; ylow[2, i, j] = -a[2]; ylow[3, i, j] = -a[3]; end
end
