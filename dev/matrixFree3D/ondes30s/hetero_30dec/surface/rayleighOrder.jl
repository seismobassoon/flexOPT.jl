# Order of the free-surface error for P-SV: Rayleigh speed of a uniform half space (deep column, bottom fixed), implicit scheme, symmetric surface rows.
include("layers.jl"); BLAS.set_num_threads(2); W = W3()
function rayleigh(vp, vs); g(c) = (2 - (c / vs)^2)^2 - 4sqrt(1 - (c / vp)^2) * sqrt(1 - (c / vs)^2); a, b = 0.8vs, 0.99vs; for _ in 1:80; m = (a + b) / 2; g(a) * g(m) <= 0 ? (b = m) : (a = m); end; a; end
let e0 = 0.0, n0 = 0.0
    for nw in (6, 8, 10, 12, 16, 24, 32)
        n = max(20, round(Int, 4nw)); m = (1.0, 0.03, 0.03); r = layerRows(W, fill(m, n), Dict{Int,NTuple{3,Float64}}(), Set((n,))); k = 2π / nw; A, L1, L2 = (bloch(r[q], n, k, 0.0) for q in 1:3)
        w = rayleigh(sqrt(0.09), sqrt(0.03)) * k; v = abs.(angle.(eigvals([-(A \ L2) -(A \ L1); Matrix(I, 3n, 3n) zeros(3n, 3n)]))); e = v[argmin(abs.(v .- w))] / w - 1
        @printf("%2d nodes per wavelength: speed error %+.3f %%%s\n", nw, 100e, e0 == 0 ? "" : @sprintf(", observed order %.2f", log(abs(e0 / e)) / log(nw / n0))); e0, n0 = e, nw
    end
end
