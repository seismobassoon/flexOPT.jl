# dev/matrixFree3D/hetero/surface/atten.jl  (Claude, 23 Dec 2026)
# Attenuation (Q_mu, constant Q with its dispersion) for layerMarch. Target modulus, as in the spherical solution (classic DSM): mu(w) = mu_ref (1 + ln(i w / 2 pi) / (pi Q))^2, mu_ref at 1 s.
# March: force = K[mu_U] u - sum_l zeta_l, zeta_l <- a_l zeta_l + b_l K[mu_q] u, so mu(w) = mu_U - mu_q S(w) with S the DISCRETE transfer function (../march.jl, stage 3). kappa stays elastic: lam changes by -2/3 of mu.
# mu_U and mu_q are chosen so that mu(w_c) is exact; the 3 weights y are fitted on -Im S = 1 AND on the dispersion -Re S = c0 + (2/pi) ln(w/w_c) (stage 3 fitted the first only).
using LinearAlgebra
"relaxation of layerMarch for steps `dt` (s); periods `band` (s), exact at `Tc`"
function relaxFit(dt; band=(25.0, 250.0), Tc=40.0)
    w = exp.(range(log(2π / band[2]), log(2π / band[1]), 80)); wc = 2π / Tc; best = nothing; lo, hi = w[1], w[end]
    for f1 in 0.3:0.1:1.6, f3 in 0.6:0.1:3.0
        wl = exp.(range(log(lo * f1), log(hi * f3), 3)); a = exp.(-wl .* dt); g(x) = [(1 - a[l]) / (1 - a[l] * cis(-x * dt)) for l in 1:3]; G = permutedims(reduce(hcat, g.(w)))
        M = [-imag(G) zeros(80); -real(G) -ones(80)]; r = [ones(80); (2 / π) .* log.(w ./ wc)]; y = M \ r; e = maximum(abs, M * y .- r); (best === nothing || e < best.misfit) && (best = (; a=Tuple(a), b=Tuple((1 .- a) .* y[1:3]), y=y[1:3], misfit=e, periods=2π ./ wl, dt, Tc, band))
    end
    S(x) = sum(best.y[l] * (1 - best.a[l]) / (1 - best.a[l] * cis(-x * dt)) for l in 1:3); merge(best, (; S))
end
dsmFactor(w, iq) = (1 + log(im * w / 2π) / π * iq)^2
"(rho, lam, mu) at the reference period 1 s and 1/Q -> (rho, lam_U, mu_U), mu_q"
function visco(m, iq, rx); iq == 0 && return m, 0.0; wc = 2π / rx.Tc; c = dsmFactor(wc, iq); s = rx.S(wc); mq = m[3] * imag(c) / -imag(s); mu = m[3] * real(c) + mq * real(s); (m[1], m[2] == 0 ? 0.0 : m[2] - 2 / 3 * (mu - m[3]), mu), mq; end
"Backus average of a cut gap and its derivative along (lam, mu) = (-2/3, 1) mu_q: thin layers q (unrelaxed moduli) and mq"
function backusQ(q, mq, s=1.0; e=1e-3)
    p(x) = backus([(m[1], m[2] - 2 / 3 * x * a, m[3] + x * a) for (m, a) in zip(q, mq)], s); u, l = p(e), p(-e); g = (u[1] .- l[1]) ./ 2e; d = (u[2] .- l[2]) ./ 2e
    ((0.0, g[2], g[3]), (d[1:10]..., 0.0, 0.0))                      # the shift of the mass with the static shape stays elastic
end
