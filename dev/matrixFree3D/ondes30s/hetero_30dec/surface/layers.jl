# dev/matrixFree3D/hetero/surface/layers.jl  (Claude, 22 Dec 2026)
# OPT3 rows of a layered column with free surface(s), interfaces anywhere between two node planes, and a mass load (sea).
# Every grid interval ("gap") next to an interface or a surface has ONE material; a plane next to it is the sum of two half rows
#   lower half (gap below): coupling to the plane below + 1/2 own plane + B(lam, mu);   upper half: mirror, with -B
# taken from the hetero tables (outputs/tables_OPT3.jld2). The other planes keep the full hetero row. z up, plane 1 = bottom.
# Gap containing an interface at fraction f of its height (f from below): rho arithmetic, mu and M = lam + 2 mu harmonic.
include("column.jl"); using JLD2
const TW = (1 / 12, 10 / 12, 1 / 12)                               # time weights of the stiffness (levels n-1, n, n+1)
W3() = load(joinpath(@__DIR__, "..", "outputs", "tables_OPT3.jld2"), "W")
mix(a, b, f) = (h(x, y) = 1 / (f / x + (1 - f) / y); m = a[3] == 0 || b[3] == 0 ? 0.0 : h(a[3], b[3]); M = h(a[2] + 2a[3], b[2] + 2b[3]); (f * a[1] + (1 - f) * b[1], M - 2m, m))
"""Average of a cut or shortened gap: thin layers `q` (rho, lam, mu) of equal thickness from the bottom, true thickness s h (s = 1: a full gap; s /= 1: the
top gap ending at the seafloor, slope neglected). Isotropic part g = (s rho, (C - 2L)/s, L/s) and the rest
d = (a, b, n, l of the lower plane, f, x, a, b, n, l of the upper plane, m): a = sA - C/s, b = s(A - 2N) - lam_g, n = sN - L/s, l = sL - L/s (d_x u_z),
f = F - lam_g, x = L - L/s (cross terms). In-plane moduli and mass are shared with the static shape int 1/mu / int_cell 1/mu (linear if mu is uniform);
m = mass moved from the upper to the lower plane / h, o): o = int rho x (1-x) / 2 - rho/12, the coupling of the two planes in the OPT mass corrected
(without it the mass matrix is not positive with soft sediment under the surface)."""
function backus(q, s=1.0)
    nq = length(q); c = cumsum([1 / m[3] for m in q]); x = [(c[i] - 0.5 / q[i][3]) / c[end] for i in 1:nq]; av(f, w=ones(nq)) = sum(f(q[i]) * w[i] for i in 1:nq) / nq; M(m) = m[2] + 2m[3]
    L = 1 / av(m -> 1 / m[3]); C = 1 / av(m -> 1 / M(m)); r = av(m -> m[2] / M(m)); lam = (C - 2L) / s; e(m) = 4m[3] * (m[2] + m[3]) / M(m)
    pl(w) = (N = av(m -> m[3], w); A = av(e, w) + r^2 * C; (s * A - C / s, s * (A - 2N) - lam, s * N - L / s, s * L - L / s)); lo, up = pl(2 .* (1 .- x)), pl(2 .* x)
    ((s * av(m -> m[1]), lam, L / s), (lo..., r * C - lam, L - L / s, up..., s * av(m -> m[1], 0.5 .- x), s * (av(m -> m[1], x .* (1 .- x)) / 2 - av(m -> m[1]) / 12)))
end
scaleRest(d, sc) = (ntuple(i -> d[i] * sc[2], 10)..., d[11] * sc[1], d[12] * sc[1])
"""
rows of A, L1, L2 (order of column.jl). `node[k]` = (rho, lam, mu) of plane k; `gap[k]` = material between planes k and k+1
(missing: mean of the two nodes); `special`: planes built from two half rows; `load`: mass per area / h added to rho u_z of the top plane.
"""
function layerRows(W, node, gap, special; load=0.0, aniso=Dict{Int,NTuple{12,Float64}}())
    n = length(node); out = [Tuple{Int,Int,Int,Int,Float64}[] for _ in 1:3]; lev = (2, 3, 1)      # time index t of W -> A = 3, L1 = 1, L2 = 2
    q3(q) = (mod(q - 1, 3) - 1, mod((q - 1) ÷ 3, 3) - 1, (q - 1) ÷ 9 - 1)
    WZ = [sum(W[q1, v, e, f, q, t] for q1 in 1:27 if q3(q1)[3] == dz) for dz in -1:1, v in 1:3, e in 1:3, f in 1:3, q in 1:27, t in 1:3]
    zero3 = (0.0, 0.0, 0.0)
    for k in 1:n
        parts = k in special ? ((get(gap, k - 1, k > 1 ? (node[k] .+ node[k-1]) ./ 2 : zero3), -1), (get(gap, k, k < n ? (node[k] .+ node[k+1]) ./ 2 : zero3), 1)) : ((nothing, 0),)
        for (g, side) in parts, t in 1:3, q in 1:27, e in 1:3, f in 1:3
            d = q3(q); (side != 0 && d[3] == -side) && continue; 1 <= k + d[3] <= n || continue
            m(dz) = g === nothing ? node[clamp(k + dz, 1, n)] : g
            v = sum(WZ[dz+2, w, e, f, q, t] * m(dz)[w] for dz in -1:1, w in 1:3) * (side != 0 && d[3] == 0 ? 0.5 : 1.0)
            v == 0 || push!(out[(2, 3, 1)[t]], (3(k - 1) + e, d[1], d[2], 3(k - 1 + d[3]) + f, v))
        end
        k in special && for (g, side) in parts, t in 1:3
            c = -side * (g[3] - g[2]) / 2 * TW[t]                   # lower half (side -1): +(mu - lam)/2 on sigma_xz
            for s in (-1, 1), ax in 1:2, r in -1:1
                w = (r == 0 ? 2 / 3 : 1 / 6) * s / 2; dx, dy = ax == 1 ? (s, r) : (r, s)
                push!(out[(2, 3, 1)[t]], (3(k - 1) + ax, dx, dy, 3k, c * w), (3k, dx, dy, 3(k - 1) + ax, -c * w))
            end
        end
    end
    # anisotropic part of a thin-layered gap (Backus): d = (A - M, A - 2N - lam, N - mu, F - lam), lumped on its two planes
    for (k, dd) in aniso, t in 1:3, p in (k, k + 1)
        a, b, nn, lz = p == k ? dd[1:4] : dd[7:10]; f, gx = dd[5], dd[6]; for e in 1:3; push!(out[(2, 3, 1)[t]], (3(p - 1) + e, 0, 0, 3(p - 1) + e, (1.0, -2.0, 1.0)[t] * ((p == k ? dd[11] : -dd[11]) - dd[12]))); push!(out[(2, 3, 1)[t]], (3(p - 1) + e, 0, 0, 3(2k + 1 - p - 1) + e, (1.0, -2.0, 1.0)[t] * dd[12])); end
        o = out[(2, 3, 1)[t]]; w = TW[t] / 2; add(e, dx, dy, q, g, v) = push!(o, (3(p - 1) + e, dx, dy, 3(q - 1) + g, w * v))
        for (e, g) in ((1, 2), (2, 1)); X(i, j) = e == 1 ? (i, j) : (j, i)
            for i in -1:1, j in -1:1
                m = (1 / 6, 2 / 3, 1 / 6); d2 = (-1.0, 2.0, -1.0); add(e, X(i, j)..., p, e, a * d2[i+2] * m[j+2] + nn * m[i+2] * d2[j+2])
                add(3, X(i, j)..., p, 3, lz * d2[i+2] * m[j+2])
                i * j == 0 || add(e, X(i, j)..., p, g, -(b + nn) * i * j / 4)
            end
            for s in (-1, 1), j in -1:1, (q, sz) in ((k, -1), (k + 1, 1)); c = (1 / 6, 2 / 3, 1 / 6)[j+2] * s / 2 * f; cx = (1 / 6, 2 / 3, 1 / 6)[j+2] * s / 2 * gx
                add(3, X(s, j)..., q, e, -cx * sz); push!(o, (3(q - 1) + e, X(s, j)..., 3(p - 1) + 3, w * cx * sz))   # same with u_x and u_z exchanged
                add(e, X(s, j)..., q, 3, -c * sz)                    # -1/2 d_x [f (u_z(k+1) - u_z(k))]
                push!(o, (3(q - 1) + 3, X(s, j)..., 3(p - 1) + e, w * c * sz))   # +- f 1/2 d_x u_x of both planes
            end
        end
    end
    load == 0 || for (l, w) in ((1, 1.0), (2, 1.0), (3, -2.0)); push!(out[l], (3n, 0, 0, 3n, w * load)); end
    out
end
"Reference: linear finite elements in z on a fine mesh, exact in x (exp(ikx)); fields (ux, uz) or uy. layers: (thickness, (rho, lam, mu)) from the bottom.
`top(w)`: extra mass per area on u_z at the top (function of omega), free-free or fixed bottom. Returns the frequencies below wmax."
function refModes(layers, k, wmax; ne=60, sh=false, top=w -> 0.0, fixed=false, near=nothing)
    N = sum(ceil(Int, l[1] * ne) for l in layers) + 1; d = sh ? 1 : 2; K = zeros(d * N, d * N); M = zeros(d * N, d * N); i = 1
    for (H, m) in layers; nl = ceil(Int, H * ne); h = H / nl; r, l, mu = m
        S = [1 -1; -1 1] / h; Q = [2 1; 1 2] * h / 6; C = [-1 1; -1 1] / 2        # C[a, b] = int N_a N_b'
        for _ in 1:nl
            if sh; J = [i, i + 1]; K[J, J] .+= mu * S .+ mu * k^2 * Q; M[J, J] .+= r * Q
            else   # uz = i w: real symmetric form
                X = [2i - 1, 2i + 1]; Z = [2i, 2i + 2]; K[X, X] .+= mu * S .+ (l + 2mu) * k^2 * Q; K[Z, Z] .+= (l + 2mu) * S .+ mu * k^2 * Q
                G = k * (l * C' .- mu * C); K[Z, X] .+= -G; K[X, Z] .+= -G'      # sign convention of uz irrelevant for the spectrum
                M[X, X] .+= r * Q; M[Z, Z] .+= r * Q
            end
            i += 1
        end
    end
    keep = fixed ? (d+1:d*N) : (1:d*N); solve(w) = (Mw = copy(M); d == 2 && (Mw[end, end] += top(w)); sqrt.(max.(0, eigvals(Symmetric(K[keep, keep]), Symmetric(Mw[keep, keep])))))
    near === nothing && return filter(<(wmax), solve(0.0))
    w = near; for _ in 1:30; v = solve(w); wn = v[argmin(abs.(v .- w))]; abs(wn - w) < 1e-12 && break; w = wn; end; w
end
"Frequencies (per step) of the implicit scheme, and of the k = 2 march if march = true."
function schemeModes(rows, n, kx, ky=0.0; march=true, fixed=false)
    A, L1, L2 = (bloch(rows[m], n, kx, ky) for m in 1:3); N = 3n
    v = march ? growth(A, L1, L2, predictor(rows[1], n, kx, ky), 2)[2] : eigvals([-(A \ L2) -(A \ L1); Matrix(I, N, N) zeros(N, N)])
    sort(abs.(angle.(v)))[1:2:end]
end
