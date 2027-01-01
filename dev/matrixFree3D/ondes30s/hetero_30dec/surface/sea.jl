# Sea over a flat seafloor (H = 4.5 km, c = 1.5 km/s, rho = 1.03): exact pressure tau_zz = -rho w^2 u_z tan(qH)/q against a mass load rho H,
# and against one or two resonators per seafloor point (modes of the water column) with the rest of the mass.
using LinearAlgebra, Printf
const rw, cw, H = 1.03, 1.5, 4.5
T(w, k) = (q = sqrt(complex(w^2 / cw^2 - k^2)); real(tan(q * H) / q))
# tan(x)/x = sum 2/(a_n^2 - x^2), a_n = (n - 1/2) pi; static part of the modes left out = mass
res(w, k, N) = (x2 = (w^2 / cw^2 - k^2) * H^2; a(n) = ((n - 0.5) * π)^2; H * (sum(2 / (a(n) - x2) for n in 1:N; init=0.0) + 1 - sum(2 / a(n) for n in 1:N; init=0.0)))
models = (none=(w, k) -> 0.0, mass=(w, k) -> H, one=(w, k) -> res(w, k, 1), two=(w, k) -> res(w, k, 2), exact=T)
println("effective water height / H (exact), near vertical (p = 0.05 s/km) and Rayleigh (c = 3.9 km/s); one, two resonators at p = 0.05")
for P in (50, 30, 25, 20, 15, 12, 10, 8); w = 2π / P; @printf("  %2d s: %7.3f %7.3f | %7.3f %7.3f\n", P, T(w, 0.05w) / H, T(w, w / 3.9) / H, res(w, 0.05w, 1) / H, res(w, 0.05w, 2) / H); end
# P-SV reflection at a halfspace (crust) with tau_zz + rw w^2 h u_z = 0, tau_xz = 0 at z = 0 (z up, solid below); incident P or SV with slowness p
function surfaceU(w, p, h; vp=6.2, vs=3.5, rho=2.75, inc=:P)
    mu = rho * vs^2; la = rho * vp^2 - 2mu; e, f = sqrt(1 / vp^2 - p^2), sqrt(complex(1 / vs^2 - p^2))
    # wave (ux, uz, slowness z): exp(i w (p x + s z - t))
    W = [(vp * p, vp * e, e), (vs * f, -vs * p, f), (vp * p, -vp * e, -e), (vs * f, vs * p, -f)]   # up P, up S, down P, down S
    t((ux, uz, s)) = [im * w * mu * (s * ux + p * uz), im * w * (la * p * ux + (la + 2mu) * s * uz) - rw * w^2 * h * uz]
    i = inc == :P ? 1 : 2; R = -hcat(t(W[3]), t(W[4])) \ t(W[i]); (R[inc == :P ? 1 : 2], W[i][1] + R[1] * W[3][1] + R[2] * W[4][1], W[i][2] + R[1] * W[3][2] + R[2] * W[4][2])
end
println("\nbody waves at a crustal seafloor: change caused by the water in the reflected wave (time shift, s) and in the seafloor motion; and the error left by a mass load")
for (inc, p, comp) in ((:P, 0.06, "PP: P 0.06 s/km"), (:SV, 0.10, "SV 0.10 s/km"), (:SV, 0.13, "SV 0.13 s/km")), P in (30, 20, 15, 10)
    w = 2π / P; r0, x0, z0 = surfaceU(w, p, 0.0; inc); re, xe, ze = surfaceU(w, p, T(w, p * w); inc); rm, xm, zm = surfaceU(w, p, H; inc); r1, _, _ = surfaceU(w, p, res(w, p * w, 1); inc)
    @printf("  %-16s %2d s: water %6.2f s, amplitude %+5.1f %% | mass load error %6.2f s, %+5.1f %% | one resonator error %6.3f s\n", comp, P, angle(re / r0) / w, 100(abs(re / r0) - 1), angle(rm / re) / w, 100(abs(rm / re) - 1), angle(r1 / re) / w)
end
# fundamental Rayleigh mode at a given frequency: finite elements in z (quadratic eigenproblem in k)
function rayleighK(w, load; it=12)
    L = [(200.0, (3.38, 8.0, 4.4)), (60.0, (3.37, 8.1, 4.45)), (6.5, (2.9, 6.6, 3.7))]; hs = [fill(5.0, 40); fill(2.0, 30); fill(0.65, 10)]; ms = [fill(L[1][2], 40); fill(L[2][2], 30); fill(L[3][2], 10)]
    N = length(hs) + 1; K0, K1, K2, M = (zeros(2N, 2N) for _ in 1:4)
    for (i, (h, (r, a, b))) in enumerate(zip(hs, ms)); mu = r * b^2; la = r * a^2 - 2mu; Se = [1 -1; -1 1] / h; Q = [2 1; 1 2] * h / 6; C = [-1 1; -1 1] / 2; X, Z = [2i - 1, 2i + 1], [2i, 2i + 2]
        K0[X, X] += mu * Se; K0[Z, Z] += (la + 2mu) * Se; K2[X, X] += (la + 2mu) * Q; K2[Z, Z] += mu * Q; G = la * C' - mu * C; K1[Z, X] -= G; K1[X, Z] -= G'; M[X, X] += r * Q; M[Z, Z] += r * Q; end
    k = w / 3.9; I2 = Matrix(1.0I, 2N, 2N); O = zeros(2N, 2N)
    for _ in 1:it
        Mw = copy(M); Mw[end, end] += rw * load(w, k); v = eigvals([O I2; -(K0 - w^2 * Mw) -K1], [I2 O; O K2]); r = [real(x) for x in v if abs(imag(x)) < 1e-7 && real(x) > w / 6]
        kn = maximum(filter(<(w / 1.6), r)); abs(kn - k) < 1e-10 && break; k = kn
    end
    k
end
println("\nfundamental Rayleigh wave, oceanic lithosphere: phase and group velocity (km/s), and the travel-time error over 3000 km (group)")
for P in (50, 30, 20, 15)
    w = 2π / P; d = 1e-3w; r = map(m -> (k = rayleighK(w, m); U = 2d / (rayleighK(w + d, m) - rayleighK(w - d, m)); (w / k, U)), models)
    @printf("  %2d s: exact %.3f %.3f | no water %.3f %.3f | mass %.3f %.3f | one resonator %.3f %.3f | arrival errors: none %+.0f s, mass %+.1f s, one resonator %+.2f s\n", P, r.exact..., r.none..., r.mass..., r.one..., 3000 / r.none[2] - 3000 / r.exact[2], 3000 / r.mass[2] - 3000 / r.exact[2], 3000 / r.one[2] - 3000 / r.exact[2])
end
