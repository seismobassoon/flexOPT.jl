# Vertical SH standing waves of a free-free column (k = 0): frequency error of the scheme for a uniform and for a graded (v ~ exp(-z/L)) column, against the exact/fine solution.
include("layers.jl"); BLAS.set_num_threads(1); W = W3()
fe(m, H, nm; N=3000) = (h = H / N; d = zeros(N + 1); o = zeros(N); a = zeros(N + 1); b = zeros(N); for i in 1:N; r, _, mu = m((i - 0.5) * h - H); d[i] += mu / h; d[i+1] += mu / h; o[i] -= mu / h; a[i] += r * h / 2; a[i+1] += r * h / 2; end; s = 1 ./ sqrt.(a); sqrt.(eigvals(SymTridiagonal(d .* s .^ 2, o .* s[1:N] .* s[2:N+1]), 2:nm+1)))
for (nm, L) in (("uniform", Inf), ("graded as PREM flattened", 6371 / 14)), nz in (70, 140); q = 140 ÷ nz; mm(z) = (v = exp(-z / L); (1.0, 0.0, 0.045 / q^0 * v^2 / exp(2 * 140 / L)))     # z in units of the fine step
    node = [mm((k - nz) * q * 1.0) for k in 1:nz]; rows = layerRows(W, node, Dict{Int,NTuple{3,Float64}}(), Set((1, nz))); H = (nz - 1) * 1.0; w = fe(z -> mm(z * q), H, 12)
    A, L1, L2 = (bloch(rows[m], nz, 0.0, 0.0)[2:3:end, 2:3:end] for m in 1:3); Q = 1.0I(nz) ./ real.(sum(A + L1 .* 0; dims=2) .* 0 .+ [sum(v for (r, dx, dy, c, v) in rows[1] if r == 3k - 1 && c % 3 == 2) for k in 1:nz])
    im_ = eigvals([-(A \ L2) -(A \ L1); Matrix(I, nz, nz) zeros(nz, nz)]); P = growth(A, L1, L2, Matrix(Diagonal(1 ./ [sum(v for (r, dx, dy, c, v) in rows[1] if r == 3k - 1 && c % 3 == 2) for k in 1:nz])), 2)[2]
    er(v) = (a = abs.(angle.(v)); [100 * (a[argmin(abs.(a .- x))] / x - 1) for x in w[[3, 6, 9, 12]]])
    @printf("%-25s nz %3d: modes 3, 6, 9, 12: implicit %s %% | march %s %%\n", nm, nz, join((@sprintf("%+.4f", x) for x in er(im_)), " "), join((@sprintf("%+.4f", x) for x in er(P)), " "))
end
