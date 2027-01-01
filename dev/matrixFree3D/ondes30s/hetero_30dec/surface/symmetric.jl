# Free surface of OPT3 on a node plane, by halving the interior row (cell-wise assembly, natural condition):
#   surface row = [coupling to the plane below, unchanged] + 1/2 [own plane] + B,   B: sigma_xz: (mu-lam)/2 d_x u_z, sigma_zz: (lam-mu)/2 (d_x u_x + d_y u_y)
# (z up, solid below; d_x centred; B times the time weights 1/12, 10/12, 1/12). A, L1, L2 stay symmetric -> no growth expected.
# Compared with the ghosts and the aggregation: growth, and phase speed of the Rayleigh wave against the exact value.
include("column.jl")
# scaled moduli of run3D (tiny flat3D): rho = 1, (lam, mu) dt^2/dx^2
const CFL = 0.3; const mu = (CFL * 3464 / 6000)^2; const lam = CFL^2 - 2mu
function symmetricRows(rows, n, sg=1.0; tw=(1 / 12, 1 / 12, 10 / 12))
    mid = n ÷ 2; out = [Tuple{Int,Int,Int,Int,Float64}[] for _ in 1:3]
    for q in 1:3
        for (r, dx, dy, c, v) in rows[q]
            i = (r - 1) ÷ 3 + 1; e = (r - 1) % 3 + 1; i < n && push!(out[q], (r, dx, dy, c, v))
            i == mid || continue; dz = (c - 1) ÷ 3 + 1 - mid; f = (c - 1) % 3 + 1
            dz == 1 && continue
            push!(out[q], (3(n - 1) + e, dx, dy, 3(n - 1 + dz) + f, dz == 0 ? v / 2 : v))
        end
        b = tw[q]
        # row = -(traction) (the rows are rho u_tt - div sigma): test weight 1 per dx^2, transverse mass average of the OPT row
        for s in (-1, 1), (h, ax) in ((1, 1), (2, 2)), t in (-1, 0, 1)
            w = (t == 0 ? 2 / 3 : 1 / 6) * s / 2 * b; dx, dy = h == 1 ? (s, t) : (t, s)
            push!(out[q], (3(n - 1) + ax, dx, dy, 3n, sg * (mu - lam) / 2 * w), (3n, dx, dy, 3(n - 1) + ax, sg * (lam - mu) / 2 * w))
        end
    end
    out
end
"residual of the surface row for u = linear field: total over offsets and time levels"
function lin(rows, n, e, f, d)
    s = 0.0
    for q in 1:3, (r, dx, dy, c, v) in rows[q]
        r == 3(n - 1) + e && (c - 1) % 3 + 1 == f || continue
        s += v * (d == 1 ? dx : d == 2 ? dy : (c - 1) ÷ 3 + 1 - n)
    end
    s
end
function rayleigh(vp, vs)
    g(c) = (2 - (c / vs)^2)^2 - 4sqrt(1 - (c / vp)^2) * sqrt(1 - (c / vs)^2)
    a = 0.8vs; b = 0.99vs
    for _ in 1:80; m = (a + b) / 2; g(a) * g(m) <= 0 ? (b = m) : (a = m); end
    a
end
"Phase-speed error of the Rayleigh mode at horizontal wavenumber (kx, ky) (implicit scheme and k = 2 march)."
function rayleighError(rows, n, kx, ky; near27=false)
    A, L1, L2 = (bloch(rows[m], n, kx, ky) for m in 1:3); N = 3n; cR = rayleigh(sqrt(lam + 2mu), sqrt(mu)); w = cR * hypot(kx, ky)
    v1 = eigvals([-(A \ L2) -(A \ L1); Matrix(I, N, N) zeros(N, N)]); v2 = growth(A, L1, L2, predictor(rows[1], n, kx, ky; near27), 2)[2]
    pick(v) = (a = abs.(angle.(v)); a[argmin(abs.(a .- w))] / w - 1); (pick(v1), pick(v2))
end
if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(2)
    d3 = deserialize(joinpath(@__DIR__, "outputs", "op_ghost_OPT3.jls")); r3, n = columnRows(d3)
    @printf("lam %.4e mu %.4e\n", lam, mu)
    for (nm, r) in (("ghost", r3), ("half without B", symmetricRows(r3, n, 0.0)), ("symmetric +", symmetricRows(r3, n, 1.0)), ("symmetric -", symmetricRows(r3, n, -1.0)))
        @printf("%-16s surface row for linear fields / mu: [x; ux=z] %.4f [x; uz=x] %.4f | [z; uz=z]/(lam+2mu) %.4f [z; ux=x]/lam %.4f\n", nm, lin(r, n, 1, 1, 3) / mu, lin(r, n, 1, 3, 1) / mu, lin(r, n, 3, 3, 3) / (lam + 2mu), lin(r, n, 3, 1, 1) / lam)
        A0 = [bloch(r[m], n, 1.1, 0.7) for m in 1:3]; @printf("    asymmetry |A - A'|/|A| %.1e, L2 %.1e\n", norm(A0[1] - A0[1]') / norm(A0[1]), norm(A0[3] - A0[3]') / norm(A0[3]))
        b = scan(r, n; ks=range(0, π, 13)); @printf("    growth per step: 2 corr. %.1e, 4 corr. %.1e, implicit %.1e\n", b[2][1], b[4][1], b[:implicit][1])
        for (kx, ky) in ((0.4, 0.0), (0.6, 0.0), (0.8, 0.0), (0.8 / sqrt(2), 0.8 / sqrt(2)), (1.2, 0.0)); e = rayleighError(r, n, kx, ky); @printf("    Rayleigh %.1f nodes per wavelength: speed error implicit %+.2f %%, k = 2 %+.2f %%\n", 2π / hypot(kx, ky), 100e[1], 100e[2]); end
    end
end
