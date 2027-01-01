# One time step of the march as a matrix (x-z plate, layers on both x ends), spectral radius: growth per step = log|largest eigenvalue|. s_x = 1 + zeta/(p + al), momentum times s_x, plus the damping mix zeta p (pml.jl). stepCheck.jl compares it with the march.
# The earlier versions (multi-axial, other time corrections) are in before_shift_20261223/, their result in outputs/pmlStep.log.   pmlStep.jl
include("pmlModes.jl")
function stepMatrix(g, al, mixc)                                    # al = shift times dt
    nx, nz = size(g.x[1], 1), size(g.z[1], 1); N = 2nx * nz; Ne = 2(nx + 1) * nz; (_, Qx, Cx), (Sz, Qz, Cz) = g.x, g.z; M, l, mu = g.M, g.l, g.mu; I2(a, b) = [a zeros(size(a, 1), size(b, 2)); zeros(size(b, 1), size(a, 2)) b]; Id(n) = Matrix(1.0I, n, n)
    nd(v) = Diagonal(repeat(repeat(v; inner=nz), 2)); z = g.zn; e = g.ze; G0 = kron(g.G, Id(nz)); GG = I2(G0, G0); QX = I2(M .* kron(Id(nx + 1), Qz), mu .* kron(Id(nx + 1), Qz)); KZ = I2(mu .* kron(Qx, Sz), M .* kron(Qx, Sz)); O = zeros(N ÷ 2, N ÷ 2)
    Kc = [O l*kron(Cx', Cz)+mu*kron(Cx, Cz'); mu*kron(Cx', Cz)+l*kron(Cx, Cz') O]; Ri = inv(Diagonal(repeat([k in (1, nz) ? 0.5 : 1.0 for k in 1:nz], 2nx))); MM = kron(Id(2), kron(Qx, Qz)); K = GG' * QX * GG + KZ + Kc
    iu, im, jf, iw = 1:N, N+1:2N, 2N+1:2N+Ne, 2N+Ne+1:3N+Ne; nt = 3N + Ne; A = zeros(nt, nt); h(v) = (1 .- v ./ 2) ./ (1 .+ v ./ 2); w(v) = 0.5 ./ (1 .+ v ./ 2)       # state u, um, f (edges), U
    Fn = zeros(Ne, nt); Fn[:, jf] = nd(h(e .+ al)); Fn[:, iu] = nd(-e .* w(e .+ al)) * GG; Fn[:, im] = Fn[:, iu]; Wn = zeros(N, nt); Wn[:, iw] = h(al) * Id(N); Wn[:, iu] = w(al) * Id(N); Wn[:, im] = w(al) * Id(N); U = zeros(N, nt); U[:, iu] = Id(N)
    y = -Ri * (K * U + GG' * QX * Fn + KZ * nd(z) * Wn); rest = nd(al .* z) * (U - al * Wn); s = z .* (1 + mixc) ./ 2; g2 = 1 ./ (1 .+ s); D1 = nd(g2 .* (1 .- s)); vel = zeros(N, nt); vel[:, iu] = D1; vel[:, im] = -D1
    A[iu, :] = U + vel + nd(g2) * (2y - Ri * (MM + K / 12) * y + rest); A[im, iu] = Id(N); A[jf, :] = Fn; A[iw, :] = Wn; A
end
if abspath(PROGRAM_FILE) == @__FILE__                                # thin plates: their backward wave lies INSIDE the band, so they need far more damping than PREM
    BLAS.set_num_threads(2); cs = [(nz, L, Z, lam, al, m) for (nz, L, Z, lam, als) in ((6, 8, 0.3, 1.0, (0.2, 0.4)), (12, 8, 0.3, 1.0, (0.1, 0.2)), (24, 8, 0.3, 1.0, (0.05, 0.1)), (6, 16, 0.13, 1.5, (0.2, 0.4))) for al in als for m in (0.003, 0.03, 0.06, 0.1)]; out = Vector{String}(undef, length(cs))
    Threads.@threads :dynamic for q in eachindex(cs); nz, L, Z, lam, al, m = cs[q]; v = eigvals!(stepMatrix(setup(2L + 10, nz, L, Z, lam), al, m)); v = sort(filter(x -> imag(x) >= 0, v); by=x -> -abs(x))
        out[q] = @sprintf("%2d planes, %2d nodes, zeta dt %.2f, lam/mu %.1f, al dt %.2f, mix %.3f: %s", nz, L, Z, lam, al, m, join((@sprintf("%+.1e at w %.4f", log(abs(x)), angle(x)) for x in v[1:3]), ", ")); end; foreach(println, out)
end
