# The complex symmetric multi-axial form (momentum times s_x s_z) as a first-order system, dense eigenvalues: every growing mode of a plate between two layers. m = 0 is the plain PML.   pmlStates.jl
include("pmlModes.jl")
function states(g, m); nx, nz = size(g.x[1], 1), size(g.z[1], 1); N = 2nx * nz; E = 2(nx + 1) * nz; (_, Qx, Cx), (Sz, Qz, Cz) = g.x, g.z; M, l, mu = g.M, g.l, g.mu; I2(a, b) = [a zeros(size(a, 1), size(b, 2)); zeros(size(b, 1), size(a, 2)) b]
    z, zz, e, ez = g.zn, m .* g.zn, g.ze, m .* g.ze; n(v) = Diagonal(repeat(repeat(v; inner=nz), 2)); G = kron(g.G, Matrix(1.0I, nz, nz)); GG = I2(G, G); QX = I2(M .* kron(Matrix(1.0I, nx + 1, nx + 1), Qz), mu .* kron(Matrix(1.0I, nx + 1, nx + 1), Qz)); KZ = I2(mu .* kron(Qx, Sz), M .* kron(Qx, Sz))
    Kc = [zeros(N ÷ 2, N ÷ 2) l*kron(Cx', Cz)+mu*kron(Cx, Cz'); mu*kron(Cx', Cz)+l*kron(Cx, Cz') zeros(N ÷ 2, N ÷ 2)]; Ms = lu(kron(Matrix(1.0I, 2, 2), kron(Qx, Qz)))
    # u' = v, v' = -(z + zz) v - z zz u - Ms \ (K u + GG' QX (ez - e) f + KZ (z - zz) h), f' = GG u - e f, h' = u - zz h
    A = zeros(2N + E + N, 2N + E + N); u, v, f, h = 1:N, N+1:2N, 2N+1:2N+E, 2N+E+1:3N+E; A[u, v] = Matrix(1.0I, N, N); A[v, v] = -n(z .+ zz); A[v, u] = -n(z .* zz) - Ms \ (GG' * QX * GG + KZ + Kc); A[v, f] = -(Ms \ (GG' * QX * n(ez .- e))); A[v, h] = -(Ms \ Matrix(KZ * n(z .- zz))); A[f, u] = GG; A[f, f] = -n(e); A[h, u] = Matrix(1.0I, N, N); A[h, h] = -n(zz); A
end
if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(6); for (nz, L, Z, lam) in ((6, 8, 0.3, 1.0), (12, 8, 0.3, 1.0), (6, 16, 0.13, 1.5)), m in (0.0, 0.05, 0.1, 0.2, 0.3); w = eigvals!(states(setup(2L + 10, nz, L, Z, lam), m)); w = sort(filter(p -> imag(p) >= 0, w); by=x -> -real(x))
        @printf("%2d planes, %2d nodes, zeta dt %.2f, lam/mu %.1f, m %.2f: largest %s\n", nz, L, Z, lam, m, join((@sprintf("%+.1e at w %.4f", real(p), imag(p)) for p in w[1:3]), ", ")); flush(stdout); end
end
