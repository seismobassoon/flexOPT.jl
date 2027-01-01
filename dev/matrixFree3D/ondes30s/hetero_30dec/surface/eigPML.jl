# Scalar (SH) line across a PML, one vertical wavenumber: largest growth per step of the discrete PML, dense eigenvalues, for several placements of the added terms.   eigPML.jl
using LinearAlgebra, Printf
function grow(var, n, L, Z, c2, kz; lay2=true, al=0.0)
    Id = Matrix(1.0I, n, n); G = zeros(n + 1, n); for i in 1:n; G[i, i] = 1; G[i+1, i] = -1; end                 # G u = u(i) - u(i-1) on the edges
    w = var == :lump ? 0.0 : 1 / 12; T = SymTridiagonal(fill(1 - 2w, n), fill(w, n - 1)); mz = 1 - 2w * (1 - cos(kz)); dz = 2(1 - cos(kz)); Kx = c2 * mz * G' * G; Kz = c2 * dz * T; K = Kx + Kz; A = mz * T + K / 12; var == :lump && (A = Id + K / 12)
    f(x) = (e = max(L + 1 - x, lay2 ? x - (n - L) : 0.0, 0.0); Z * (e / L)^2); z = Diagonal([f(i) for i in 1:n]); e = Diagonal([f(i - 0.5) for i in 1:n+1])
    # state (u, um, U-, p-): U = U- + (u + um)/2, p = [(1 - e/2) p- - e/2 G(u + um)]/(1 + e/2)
    O(a, b) = zeros(a, b); m = n + 1; u, um = [Id O(n, 2n + m)], [O(n, n) Id O(n, n + m)]; U = [O(n, 2n) Id O(n, m)] + (u + um) / 2; p = (I + e / 2) \ ((I - e / 2) * [O(m, 3n) Matrix(1.0I, m, m)] - e / 2 * G * (u + um))
    C = c2 * mz * G' * p + (var == :sym ? c2 * dz * (z * T + T * z) / 2 : z * Kz) * U
    P(r) = (y = -r; 2y - A * y); D = var == :after ? P(K * u) - C : var == :split ? P(K * u + c2 * mz * G' * p) + z * P(Kz * U) : P(K * u + C)
    un = (I + z / 2) \ (2u - (I - z / 2) * um + D); maximum(abs, eigvals([un; u; U; p])) - 1
end
for (L, Z) in ((8, 0.3), (21, 0.18), (21, 0.36), (21, 0.7)), var in (:now, :after, :sym, :split, :lump); n = 2L + 10
    r = [(grow(var, n, L, Z, c2, kz), kz, c2) for kz in (0.02, 0.1, 0.3, 0.6, 1.0, 1.5, 2.2, 3.14), c2 in (0.005, 0.03, 0.09)]; b = maximum(r); @printf("L %2d zmax %.2f %-6s largest growth %.1e at kz %.2f c2 %.3f; for kz <= 0.3: %.1e\n", L, Z, var, b..., maximum(x[1] for x in r[1:3, :])); end
