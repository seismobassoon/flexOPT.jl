# Growing modes of a plate with a layer at both ends (zeta varying in x), P-SV, by contour integrals (Beyn) of the frequency-domain operator T(p): sorts the forms of the layer without marching.   pmlModes.jl
using LinearAlgebra, Printf, Random; BLAS.set_num_threads(1)
function setup(nx, nz, L, Z, lam; c=0.09 / (lam + 2)); N1(n, free) = (S = zeros(n, n); C = zeros(n, n); for i in 1:n-1; J = [i, i + 1]; S[J, J] .+= [1 -1; -1 1]; C[J, J] .+= [-0.5 0.5; -0.5 0.5]; end; Q = Matrix(SymTridiagonal(fill(10 / 12, n), fill(1 / 12, n - 1))); if free; Q[1, 1] = Q[n, n] = 5 / 12; else; S[1, 1] = S[n, n] = 2; C[1, 1] = C[n, n] = 0; end; (S, Q, C))
    f(x) = (e = max(L + 1 - x, x - (nx - L), 0.0); Z * (e / L)^2); G = zeros(nx + 1, nx); for i in 1:nx; G[i, i] = 1; G[i+1, i] = -1; end; (; x=N1(nx, false), z=N1(nz, true), G, zn=f.(1:nx), ze=f.((0:nx) .+ 0.5), M=(lam + 2) * c, l=lam * c, mu=c) end
D(v) = Diagonal(v)
function T(g, p, m, form; al=0.0)
    sx, se = 1 .+ g.zn ./ (p + al), 1 .+ g.ze ./ (p + al); sz, sze = 1 .+ m .* g.zn ./ (p + al), 1 .+ m .* g.ze ./ (p + al); (_, Qx, Cx), (Sz, Qz, Cz) = g.x, g.z; P = p^2; M, l, mu = g.M, g.l, g.mu
    if form == :sx                                                   # times s_x, each filter on its side
        F = D(1 ./ sz); X = g.G' * D(1 ./ se) * g.G; Z = D(sx ./ sz .^ 2) * Qx; ms = D(sx) * Qx; a = Cx' * F; b = F * Cx; a2, b2 = a, b
    elseif form == :sym                                              # times s_x s_z, complex symmetric
        X = g.G' * D(sze ./ se) * g.G; q = D(sqrt.(sx ./ sz)); Z = q * Qx * q; q = D(sqrt.(sx .* sz)); ms = q * Qx * q; a = Cx'; b = Cx
    elseif form == :symsp                                            # same, s_x and s_z exchanged roles on zz at the nodes, lumped
        X = g.G' * D(sze ./ se) * g.G; Z = D(sx ./ sz) * Qx; ms = D(sx .* sz) * Qx; a = Cx'; b = Cx
    end
    [P*kron(ms, Qz)+M*kron(X, Qz)+mu*kron(Z, Sz) l*kron(a, Cz)+mu*kron(b, Cz'); mu*kron(a, Cz)+l*kron(b, Cz') P*kron(ms, Qz)+mu*kron(X, Qz)+M*kron(Z, Sz)]
end
"modes in the rectangle re x im (p per step)"
function modes(f, n, (r1, r2), (i1, i2); np=40, k=30)
    c = [complex(r1, i1), complex(r2, i1), complex(r2, i2), complex(r1, i2)]; x, w = (e = eigen(SymTridiagonal(zeros(np), [i / sqrt(4i^2 - 1) for i in 1:np-1])); (e.values, 2 .* e.vectors[1, :] .^ 2)); pts = Tuple{ComplexF64,ComplexF64}[]; for s in 1:4; d = c[mod1(s + 1, 4)] - c[s]; ns = s in (2, 4) ? 8 : 1; for t in 0:ns-1, q in 1:np; push!(pts, (c[s] + d * (t + (x[q] + 1) / 2) / ns, w[q] / 2 * d / ns)); end; end
    V = randn(MersenneTwister(1), n, k); A0, A1 = zeros(ComplexF64, n, k), zeros(ComplexF64, n, k); lk = ReentrantLock(); Threads.@threads for (p, w) in pts; Y = f(p) \ V .* (w / (2pi * im)); lock(lk) do; A0 .+= Y; A1 .+= p .* Y; end; end
    s = svd(A0); r = count(>(1e-7 * maximum(s.S)), s.S); r == 0 && return ComplexF64[]; r = min(r, k); e = eigen(s.U[:, 1:r]' * A1 * s.V[:, 1:r] * D(1 ./ s.S[1:r])); out = ComplexF64[]
    for (j, p) in enumerate(e.values); v = s.U[:, 1:r] * e.vectors[:, j]; r1 < real(p) < r2 && i1 < imag(p) < i2 && norm(f(p) * v) < 1e-5 * opnorm(f(p), 1) * norm(v) && push!(out, p); end; sort(out; by=x -> -real(x))
end
if abspath(PROGRAM_FILE) == @__FILE__
    for nz in (6,), (form, m) in ((:sx, 0.0), (:sx, 0.1), (:sx, 0.2), (:sym, 0.1), (:sym, 0.2)); g = setup(26, nz, 8, 0.3, 1.0); n = 52nz; f(p) = T(g, p, m, form)
        o = [modes(f, n, (5e-4, 0.03), (i1, i2)) for (i1, i2) in ((-0.001, 0.04), (0.04, 0.12), (0.12, 0.22))]; o = vcat(o...); @printf("nz %2d %-6s m %.2f: %d growing; %s\n", nz, form, m, length(o), join((@sprintf("%.1e at w %.4f", real(p), imag(p)) for p in sort(o; by=x -> -real(x))[1:min(4, end)]), ", ")); flush(stdout); end
end
