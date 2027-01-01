# Elastic line across a PML along x (vertical wavenumber kz, transverse ky, no surface): largest growth per step.   eigPMLel.jl
using LinearAlgebra, Printf; BLAS.set_num_threads(1)
"var :now; :cfs = shift al (1/step) of the memory; prof power pw; nc = centre nodes without layer"
function growE(n, L, Z, lam, mu, kz, ky; al=0.0, pw=2, var=:now)
    Id = Matrix(1.0I, n, n); G = zeros(n + 1, n); for i in 1:n; G[i, i] = 1; G[i+1, i] = -1; end; w = 1 / 12; T = Matrix(SymTridiagonal(fill(1 - 2w, n), fill(w, n - 1))); D0 = Matrix(Tridiagonal(fill(-0.5, n - 1), zeros(n), fill(0.5, n - 1)))
    mm(k) = 1 - 2w * (1 - cos(k)); dd(k) = 2(1 - cos(k)); M = lam + 2mu; E(i, j) = (e = zeros(3, 3); e[i, j] = 1; e); m1, m2, m3 = Diagonal([M, mu, mu]), Diagonal([mu, M, mu]), Diagonal([mu, mu, M]); l = lam + mu
    dx = kron(m1, G' * G) * mm(ky) * mm(kz); Kyy = kron(m2, T) * dd(ky) * mm(kz); Kzz = kron(m3, T) * dd(kz) * mm(ky); Kxz = kron(E(1, 3) + E(3, 1), -l * im * sin(kz) * mm(ky) * D0); Kxy = kron(E(1, 2) + E(2, 1), -l * im * sin(ky) * mm(kz) * D0); Kyz = kron(E(2, 3) + E(3, 2), l * sin(ky) * sin(kz) * T)
    K = dx + Kyy + Kzz + Kxz + Kxy + Kyz; A = kron(Matrix(1.0I, 3, 3), T) * mm(ky) * mm(kz) + K / 12
    f(x) = (e = max(L + 1 - x, x - (n - L), 0.0); Z * (e / L)^pw); I3 = Matrix(1.0I, 3, 3); z = kron(I3, Diagonal([f(i) for i in 1:n])); e = kron(I3, Diagonal([f(i - 0.5) for i in 1:n+1])); G3 = kron(I3, G); N = 3n; m = 3(n + 1); O(a, b) = zeros(a, b); I_ = Matrix(1.0I, N, N)
    u, um = [I_ O(N, 2N + m)], [O(N, N) I_ O(N, N + m)]; U = [O(N, 2N) I_ O(N, m)] + (u + um) / 2; p = (I + e / 2) \ ((I - e / 2) * [O(m, 3N) Matrix(1.0I, m, m)] - e / 2 * G3 * (u + um))
    C = mm(ky) * mm(kz) * kron(m1, G') * p + z * (Kyy + Kzz + Kyz) * U; P(r) = (y = -r; 2y - A * y); D = var == :after ? P(K * u) - C : P(K * u + C); un = (I + z / 2) \ (2u - (I - z / 2) * um + D)
    ev = eigen([un; u; U; p]); i = argmax(abs.(ev.values)); abs(ev.values[i]) - 1, angle(ev.values[i]), ev.vectors[1:N, i]
end
if abspath(PROGRAM_FILE) == @__FILE__
    for (lam, mu) in ((0.0, 0.045), (0.03, 0.03)), (L, Z) in ((8, 0.3), (21, 0.18), (21, 0.36)); n = 2L + 6; ks = (0.05, 0.3, 0.8, 1.5, 2.3, 3.14); cs = vec([(a, b) for a in ks, b in (0.0, 0.05, 0.3, 0.8, 1.5, 2.3, 3.14)]); r = Vector{Any}(undef, length(cs)); Threads.@threads for q in eachindex(cs); r[q] = growE(n, L, Z, lam, mu, cs[q]...); end
        o = sortperm([x[1] for x in r]; rev=true)[1:4]; @printf("lam %.3f L %d zmax %.2f:", lam, L, Z); for q in o; @printf("  %.1e (kz %.2f ky %.2f, angle %.3f)", r[q][1], cs[q]..., r[q][2]); end; println(); flush(stdout); end
end
