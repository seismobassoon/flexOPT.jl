# dev/matrixFree3D/hetero/surface/crossFix.jl  (Claude, 23 Dec 2026)
# Fourth-order cross terms for the OPT3 rows (derivation and tests: ../psv/README.md, section 4 and 5). a = lam + 2 mu, b = lam + mu, c = mu, per gap (cell in z):
#   xx: - g (kx^2 ky^2 + kx^2 kz^2), g = b^2 / (6 (a + c)), same for yy, zz;   xy: - t kx ky kz^2 + s kx ky w^2, t = b (b + c) / (6 (a + c)), s = rho b / (6 (a + c)), same for xz, yz.  27 points, symmetric; w^2 on the second time difference (mass matrix), the others on the present level.
"adds the terms of every gap to the rows of layerRows (order A, L1, L2); gm[k] = (rho, lam, mu) of the gap between planes k and k + 1"
function crossFix!(out, gm; scale=1.0)
    I1, D2, D1 = (0.0, 1.0, 0.0), (-1.0, 2.0, -1.0), (-0.5, 0.0, 0.5); half = ((0.5, 0.0), (0.0, 0.5)); dd = ((1.0, -1.0), (-1.0, 1.0)); sn = (-1.0, 1.0); cz = ntuple(r -> ntuple(c -> (sn[r] - sn[c]) / 4, 2), 2)
    for (k, (ρ, λ, μ)) in enumerate(gm); f = scale * (λ + μ) / (6 * (λ + 3μ)); g, t, s = f * (λ + μ), f * (λ + 2μ), f * ρ
        put(e, h, X, Y, Z, v, lev) = for (r, p) in enumerate((k, k + 1)), (c, q) in enumerate((k, k + 1)), i in -1:1, j in -1:1; w = v * X[i+2] * Y[j+2] * Z[r][c]; w == 0 || push!(out[lev], (3(p - 1) + e, i, j, 3(q - 1) + h, w)); end
        both(e, h, X, Y, Z, w2) = (put(e, h, X, Y, Z, -w2, 1); put(e, h, X, Y, Z, -w2, 2); put(e, h, X, Y, Z, 2w2, 3))      # w^2 -> 2 - l - 1/l
        for e in 1:2; put(e, e, D2, D2, half, -g, 3); put(e, e, (e == 1 ? (D2, I1) : (I1, D2))..., dd, -g, 3); end; put(3, 3, D2, I1, dd, -g, 3); put(3, 3, I1, D2, dd, -g, 3)
        for (e, h) in ((1, 2), (2, 1)); put(e, h, D1, D1, dd, t, 3); both(e, h, D1, D1, half, -s); end                    # kx ky = - d_x d_y
        for (e, h) in ((1, 3), (3, 1)); put(e, h, D1, D2, cz, -t, 3); both(e, h, D1, I1, cz, s); end; for (e, h) in ((2, 3), (3, 2)); put(e, h, D2, D1, cz, -t, 3); both(e, h, I1, D1, cz, s); end; end
    out
end
