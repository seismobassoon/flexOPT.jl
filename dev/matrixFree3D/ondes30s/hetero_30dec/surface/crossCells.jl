# dev/matrixFree3D/hetero/surface/crossCells.jl  (Claude, 23 Dec 2026)
# The two extra terms of OPT3 (../crossTerm/README.md, ../psv/README.md section 4) per CELL of 8 nodes, material uniform in the cell: symmetric for any material, natural at a free surface (cells below the plane only).
#   a = lam + 2 mu, b = lam + mu, c = mu, q = b / (6 (a + c)); g = q b, t = q (b + c), s = q rho
#   energy   -g/2 sum_a sum_o (d_a d_o u_a)^2 - t sum_(a<b) (d_a d_c u_a)(d_b d_c u_b),   kinetic  -s sum_(a<b) (d_a u_a)(d_b u_b);  differences over the cell, means in the other directions
# First product of a step (K u^n): k_crossK!, k_crossKF!;  second (M y): k_crossM!, k_crossMF!.  Cell (i, j, k) holds nodes i:i+1, j:j+1, k:k+1 in padded numbering; C = (g, t, s) per cell.
@inline cid(i, j, k, nx, nxy) = i + (j - Int32(1)) * nx + (k - Int32(1)) * nxy
@kernel function k_crossK!(S, @Const(u), @Const(C), nx::Int32, nxy::Int32)
    i, j, k = @index(Global, NTuple); p = cid(Int32(i), Int32(j), Int32(k), nx, nxy); T = eltype(S); c = Int32(6) * (p - Int32(1)); o = Int32(3) * (p - Int32(1)); X, Y, Z = Int32(3), Int32(3) * nx, Int32(3) * nxy
    @inbounds begin
        g, t = C[o+Int32(1)], C[o+Int32(2)]
        if g == 0; for q in Int32(1):Int32(6); S[c+q] = zero(T); end
        else
            f(e, A, B, D) = (r = o + e; T(0.5) * ((u[r+A+B] - u[r+A] - u[r+B] + u[r]) + (u[r+A+B+D] - u[r+A+D] - u[r+B+D] + u[r+D])))      # d_A d_B u_e, mean along D
            xy, xz = f(Int32(1), X, Y, Z), f(Int32(1), X, Z, Y); yx, yz = f(Int32(2), X, Y, Z), f(Int32(2), Y, Z, X); zx, zy = f(Int32(3), X, Z, Y), f(Int32(3), Y, Z, X)
            S[c+Int32(1)] = -(g * xy + t * zy); S[c+Int32(2)] = -(g * xz + t * yz); S[c+Int32(3)] = -(g * yx + t * zx); S[c+Int32(4)] = -(g * yz + t * xz); S[c+Int32(5)] = -(g * zx + t * yx); S[c+Int32(6)] = -(g * zy + t * xy)
        end
    end
end
@kernel function k_crossKF!(y, @Const(S), @Const(ri), @Const(riz), nx::Int32, nxy::Int32)
    i, j, k = @index(Global, NTuple); T = eltype(y); p = cid(Int32(i) + Int32(1), Int32(j) + Int32(1), Int32(k) + Int32(1), nx, nxy); fx = zero(T); fy = zero(T); fz = zero(T)
    @inbounds begin
        for d in Int32(0):Int32(1), e in Int32(0):Int32(1), a in Int32(0):Int32(1); c = Int32(6) * (p - a - e * nx - d * nxy - Int32(1)); sx, sy, sz = T(2a - 1), T(2e - 1), T(2d - 1)      # node is corner (a, e, d) of the cell
            fx += sx * (sy * S[c+Int32(1)] + sz * S[c+Int32(2)]); fy += sy * (sx * S[c+Int32(3)] + sz * S[c+Int32(4)]); fz += sz * (sx * S[c+Int32(5)] + sy * S[c+Int32(6)]); end
        q = Int32(3) * (p - Int32(1)); w = T(0.5) * ri[p]; y[q+Int32(1)] -= w * fx; y[q+Int32(2)] -= w * fy; y[q+Int32(3)] -= T(0.5) * riz[p] * fz
    end
end
@kernel function k_crossM!(S, @Const(u), @Const(C), nx::Int32, nxy::Int32)
    i, j, k = @index(Global, NTuple); p = cid(Int32(i), Int32(j), Int32(k), nx, nxy); T = eltype(S); c = Int32(6) * (p - Int32(1)); o = Int32(3) * (p - Int32(1)); X, Y, Z = Int32(3), Int32(3) * nx, Int32(3) * nxy
    @inbounds begin; s = C[o+Int32(3)]
        if s == 0; for q in Int32(1):Int32(3); S[c+q] = zero(T); end
        else
            f(e, A, B, D) = (r = o + e; T(0.25) * ((u[r+A] - u[r]) + (u[r+A+B] - u[r+B]) + (u[r+A+D] - u[r+D]) + (u[r+A+B+D] - u[r+B+D]))); ex, ey, ez = f(Int32(1), X, Y, Z), f(Int32(2), Y, X, Z), f(Int32(3), Z, X, Y)
            S[c+Int32(1)] = -s * (ey + ez); S[c+Int32(2)] = -s * (ex + ez); S[c+Int32(3)] = -s * (ex + ey)
        end; end
end
@kernel function k_crossMF!(um, @Const(S), @Const(ri), @Const(riz), nx::Int32, nxy::Int32)
    i, j, k = @index(Global, NTuple); T = eltype(um); p = cid(Int32(i) + Int32(1), Int32(j) + Int32(1), Int32(k) + Int32(1), nx, nxy); fx = zero(T); fy = zero(T); fz = zero(T)
    @inbounds begin
        for d in Int32(0):Int32(1), e in Int32(0):Int32(1), a in Int32(0):Int32(1); c = Int32(6) * (p - a - e * nx - d * nxy - Int32(1)); fx += T(2a - 1) * S[c+Int32(1)]; fy += T(2e - 1) * S[c+Int32(2)]; fz += T(2d - 1) * S[c+Int32(3)]; end
        q = Int32(3) * (p - Int32(1)); w = T(0.25) * ri[p]; um[q+Int32(1)] -= w * fx; um[q+Int32(2)] -= w * fy; um[q+Int32(3)] -= T(0.25) * riz[p] * fz
    end
end
"coefficients (g, t, s) of every cell of the padded grid; gap(k) = (rho, lam, mu) between planes k and k + 1, val(v, i, j) reads them; w(i, j) = taper (0 under the matched layers); ends of the grid without special plane: no cell"
function crossCoef(T, n, N, gap, val, w, periodicXY); C = zeros(T, 3, prod(N)); LI = LinearIndices(N); for k in 1:n[3]-1; m = gap(k); Threads.@threads for j in 0:n[2]; for i in 0:n[1]; f = w(i, j); f == 0 && continue; (periodicXY || (0 < i < n[1] && 0 < j < n[2])) || continue
        ρ, λ, μ = ntuple(v -> (val(m[v], i, j) + val(m[v], i + 1, j) + val(m[v], i, j + 1) + val(m[v], i + 1, j + 1)) / 4, 3); λ + 3μ > 0 || continue; μ < 1e-6 * λ && continue; q = f * (λ + μ) / (6 * (λ + 3μ)); C[:, LI[i+1, j+1, k+1]] .= (q * (λ + μ), q * (λ + 2μ), q * ρ); end; end; end; C; end
