# in-plane (x, z) stencils of the march rows, uniform material (lam = 0, mu = 1 for u_y; lam = 1.3, mu = 0.7 for the others), summed over y
include("layers.jl"); include("layerMarch.jl"); F = marchFunctions("OPT3", Float64; degree=2); n = 7; idx(i, j, k) = i + (j - 1) * n + (k - 1) * n^2; m = repeat([1.0, 1.3, 0.7], n^3)
for (e, c) in ((2, 2), (1, 1), (3, 1), (1, 3)); println("row $e from u_$c (rows dz = -1..1, columns dx = -1..1)"); for dz in -1:1; println(join([(U = zeros(3, n, n, n); U[c, 4+dx, :, 4+dz] .= 1; @sprintf("%9.5f", F.fK(vec(U), m, Int32(idx(4, 4, 4)), Int32(n), Int32(n^2))[e])) for dx in -1:1], " ")); end; end
println("transverse weights over y (dy = -1, 0, 1):")
w(e, c, f) = [(U = zeros(3, n, n, n); for i in 1:n, k in 1:n; U[c, i, 4+dy, k] = f(i - 4, k - 4); end; F.fK(vec(U), m, Int32(idx(4, 4, 4)), Int32(n), Int32(n^2))[e]) for dy in -1:1]
for (nm, e, c, f) in (("row 1, x^2", 1, 1, (x, z) -> x^2 / 2), ("row 3, z^2", 3, 3, (x, z) -> z^2 / 2), ("row 1 from u_3, xz", 1, 3, (x, z) -> x * z), ("row 3 from u_1, xz", 3, 1, (x, z) -> x * z)); q = w(e, c, f); println("  ", nm, "  ", round.(q; digits=5), "  normalised ", round.(q ./ sum(q); digits=5)); end
