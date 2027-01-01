# dev/matrixFree3D/hetero/surface/sphereTerms.jl  (Claude, 23 Dec 2026)
# Exact spherical geometry in depth for P-SV (derivation and 1-D test: ../psv/README.md). March on xi = u / W, W = r / R, with the flattened medium (rho W^5, lam W^3, mu W^3) and the extra energy  a xi_z div xi + (3 h / 2R) a xi_z^2,  a = 3 kappa h / R (kappa flattened, scaled like the moduli, h = 1 on the grid).
# a: one value per gap and column (nx, ny, nz-1). z derivative integrated exactly (jump of a on the plane), other directions with the weights (1,10,1)/12, central difference for d_x: symmetric. Force added to the first product, so it goes through 2 - D^-1 A like the rest.
"a u -> y -= (K_extra u) / mass"
@kernel function k_sphere!(y, @Const(u), @Const(a), c::T, @Const(ri), @Const(riz), n1::Int32, n2::Int32, n3::Int32, nx::Int32, nxy::Int32, per::Bool) where {T}
    i, j, k = @index(Global, NTuple); i, j, k = Int32(i), Int32(j), Int32(k); o1 = Int32(1); P(ii, jj, kk) = Int32(3) * (ii + jj * nx + kk * nxy)      # P + component = index in the padded grid
    w1(d) = d == Int32(0) ? T(10 / 12) : T(1 / 12); f1 = zero(T); f2 = zero(T); f3 = zero(T)
    wi(ii, m) = per ? mod(ii - o1, m) + o1 : ii; ok(ii, m) = per || (o1 <= ii <= m)
    @inbounds begin
        for g in (k - o1, k); (o1 <= g < n3) || continue                 # gaps below and above the plane
            a0 = a[i, j, g]; f3p = zero(T)
            for dk in Int32(0):o1; kk = g + dk; wz = kk == k ? T(5 / 12) : T(1 / 12)
                for t in -o1:o1; w = wz * w1(t) * T(0.5)
                    f3p += w * (u[P(i + o1, j + t, kk)+Int32(1)] - u[P(i - o1, j + t, kk)+Int32(1)] + u[P(i + t, j + o1, kk)+Int32(2)] - u[P(i + t, j - o1, kk)+Int32(2)])      # a xi_z (d_x xi_x + d_y xi_y), z row
                    for s in (-o1, o1); ii, jj = i + s, j + t; if ok(ii, n1) && ok(jj, n2); f1 -= T(s) * w * a[wi(ii, n1), wi(jj, n2), g] * u[P(ii, jj, kk)+Int32(3)]; end
                        ii, jj = i + t, j + s; if ok(ii, n1) && ok(jj, n2); f2 -= T(s) * w * a[wi(ii, n1), wi(jj, n2), g] * u[P(ii, jj, kk)+Int32(3)]; end; end
                    for r in -o1:o1; ii, jj = i + t, j + r; ok(ii, n1) && ok(jj, n2) || continue; f3 += T(0.5) * (a0 + a[wi(ii, n1), wi(jj, n2), g]) * w1(t) * w1(r) * (c * wz + (kk == k ? (dk == o1 ? T(1) : -T(1)) : T(0))) * u[P(ii, jj, kk)+Int32(3)]; end      # (3h/R) a xi_z^2 / 2 and a d_z(xi_z^2) / 2
                end
            end
            f3 += a0 * f3p
        end
        q = P(i, j, k); p = q ÷ Int32(3) + o1; y[q+Int32(1)] -= f1 * ri[p]; y[q+Int32(2)] -= f2 * ri[p]; y[q+Int32(3)] -= f3 * riz[p]
    end
end
# Fluid core below plane 1: potential phi / (rho0 h), u = grad phi / rho; mass mf = W^3 rho0 h^2 / (lam dt^2), stiffness kf = W rho0 / rho per plane or gap, same OPT3 step (27 points, weights (1,10,1)/12, 2 - D^-1 A). fluid plane 1 = CMB (half cell), downwards.
# CMB: fluid row + W^3 M2 xi_z; solid row - W^3 M2 (phi+ - 2 phi + phi-): explicit, symmetric. Sponge on the sides (Ls nodes) and at the bottom (Lb).
@inline function fluidRow(f, i::Int32, j::Int32, k::Int32, n1, n2, n3, kf, mf, per, mass::Bool)            # K f (mass = false) or K f / 12 replaced by A f (mass = true)
    T = eltype(f); o1 = Int32(1); w(d) = d == Int32(0) ? T(10 / 12) : T(1 / 12); s2(d) = d == Int32(0) ? T(2) : T(-1); at_(ii, jj, kk) = @inbounds f[(per ? mod(ii - o1, n1) + o1 : clamp(ii, o1, n1)), (per ? mod(jj - o1, n2) + o1 : clamp(jj, o1, n2)), kk]
    r = zero(T); @inbounds for g in (k - o1, k); (o1 <= g < n3) || continue; for dk in Int32(0):o1; kk = g + dk; wz = kk == k ? T(5 / 12) : T(1 / 12); sz = kk == k ? T(1) : T(-1)
        for b in -o1:o1, a in -o1:o1; v = at_(i + a, j + b, kk); r += mass ? mf[g] * wz * w(a) * w(b) * v : kf[g] * (sz * w(a) * w(b) + wz * (s2(a) * w(b) + w(a) * s2(b))) * v; end; end; end; r
end
@kernel function k_fluid1!(r, @Const(f), @Const(u), @Const(kf), @Const(mf), @Const(Di), wc, @Const(wt), n1::Int32, n2::Int32, n3::Int32, nx::Int32, nxy::Int32, per::Bool)
    i, j, k = @index(Global, NTuple); i, j, k = Int32(i), Int32(j), Int32(k); T = eltype(f); s = -fluidRow(f, i, j, k, n1, n2, n3, kf, mf, per, false)
    @inbounds begin
        if k == Int32(1); for b in Int32(-1):Int32(1), a in Int32(-1):Int32(1); ii, jj = i + a, j + b; per && (ii = mod(ii - Int32(1), n1) + Int32(1); jj = mod(jj - Int32(1), n2) + Int32(1)); (Int32(1) <= ii <= n1 && Int32(1) <= jj <= n2) || continue; s += wt[ii, jj] * wc * (a == 0 ? T(10 / 12) : T(1 / 12)) * (b == 0 ? T(10 / 12) : T(1 / 12)) * u[Int32(3)*(i+a+(j+b)*nx+nxy)+Int32(3)]; end; end
        r[i, j, k] = s * Di[k]; end
end
@kernel function k_fluid2!(fm, dc, @Const(f), @Const(r), @Const(kf), @Const(mf), @Const(Di), n1::Int32, n2::Int32, n3::Int32, per::Bool, Ls::Int32, Lb::Int32, d::T) where {T}      # new level in fm; dc = second difference on the CMB
    i, j, k = @index(Global, NTuple); i, j, k = Int32(i), Int32(j), Int32(k); e(a, m) = Ls == 0 ? zero(T) : T(max(Ls + Int32(1) - a, a - (m - Ls), Int32(0)))^2 / T(Ls)^2; g = exp(-d * ((per ? zero(T) : e(i, n1) + e(j, n2)) + T(max(k - (n3 - Lb), Int32(0)))^2 / T(max(Lb, Int32(1)))^2))
    @inbounds begin; a = T(2) * r[i, j, k] - Di[k] * fluidRow(r, i, j, k, n1, n2, n3, kf, mf, per, true); v = f[i, j, k] + g * (f[i, j, k] - fm[i, j, k] + a); k == Int32(1) && (dc[i, j] = v - T(2) * f[i, j, k] + fm[i, j, k]); fm[i, j, k] = v; end
end
@kernel function k_cmb!(y, @Const(dc), @Const(riz), wc::T, @Const(wt), n1::Int32, n2::Int32, nx::Int32, nxy::Int32, per::Bool) where {T}
    i, j = @index(Global, NTuple); i, j = Int32(i), Int32(j); o1 = Int32(1); s = zero(T); @inbounds begin; for b in -o1:o1, a in -o1:o1; ii, jj = i + a, j + b; per && (ii = mod(ii - o1, n1) + o1; jj = mod(jj - o1, n2) + o1); (o1 <= ii <= n1 && o1 <= jj <= n2) || continue; s += (a == 0 ? T(10 / 12) : T(1 / 12)) * (b == 0 ? T(10 / 12) : T(1 / 12)) * dc[ii, jj]; end
        p = i + o1 + j * nx + nxy; y[Int32(3)*p] -= wt[i, j] * wc * s * riz[p]; end
end
"""core(; kf, mf, wc, Ls, Lb, damping): kf, mf per gap from the CMB down (length nf - 1), wc = W^3 at the CMB. wt (nx, ny) or 1.0: taper of the coupling, 0 under the matched layers of the solid
(they stretch the solid only: coupled to an ordinary fluid they are unstable, ../psv/README.md)."""
core(; kf, mf, wc, wt=1.0, Ls=0, Lb=0, damping=0.0) = (; kf, mf, wc, wt, nf=length(kf) + 1, Ls, Lb, damping)
