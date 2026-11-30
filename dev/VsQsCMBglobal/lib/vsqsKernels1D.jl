# dev/VsQsCMBglobal/lib/vsqsKernels1D.jl
#
# Vs and Qs (q = 1/Qμ) kernels for cross-correlation traveltimes and amplitudes,
# on top of dev/spherical1DelasticKernel/lib (SGT disks, kernelDensities,
# traveltimeWeights).  Frequency-domain partials of Fuji et al. (2010, sec. 2.1.2):
#
#   μ(ω) = μ0 c(ω, q),        Δμ(ω) = ∂μ/∂μ0 Δμ0 + ∂μ/∂q Δq,     Δu = ∂u/∂μ Δμ(ω)
#
# Two forms of c (x = ln(ω/ω0)/π, ω0 = 2π, i.e. 1 Hz):
#   :fuji  Fuji et al. (2010) eq. 2 (Azimi):  c = (1 + 2qx)(1 + iq),
#          ∂c/∂q = 2x + i(1 + 4qx)                                     (eq. 4 / μ0)
#   :dsm   classic DSM, what dev/spherical1Delastic/lib uses in the forward
#          (sources1D.jl, dsmAttenuationAB):  c = (1 + qx + iq/2)²,
#          ∂c/∂q = 2(1 + qx + iq/2)(x + i/2)
# Both agree to first order in q (c ≈ 1 + (2x + i)q); they differ at O(q²) in c
# and O(q) in ∂c/∂q (≈ 0.3 % for Qμ = 300).  Default :dsm, so that the
# kernels are the exact derivatives of the synthetics the lib computes.
#
# μ perturbation at fixed κ (and ρ), applied to the TI μ-parts as in the
# forward (tipsv split): δA = δC = (4/3)δN, δF = -(2/3)δN, δL, δN, i.e.
#   ∂u/∂ln μ0 = c · Kμ,   ∂u/∂q = ∂c/∂q · Kμ,
#   Kμ = (4N/3)(K_A + K_C) - (2N/3) K_F + L K_L + N K_N   (elastic L, N at 1 Hz)
# and δln Vs = δln μ0 / 2 (fixed κ, ρ).  NB: k4's dlnVs kernel is at fixed Vp.
#
# Measurements (ZC2011 eqs 8-12): δT = ∫ J_T δu dt, δlnA = ∫ J_A δu dt with
#   J_T = -∂t u W / ∫ (∂t u)² W dt,   J_A = u W / ∫ u² W dt,
# both turned into frequency weights c_k exactly as in traveltimeWeights.
# The disks (and the reference trace) must be computed WITH attenuation
# (computeSGTDisk(...; anelastic=...)), otherwise u^S, u^R are elastic.

azimiX(ω; ω0=2π) = ω > 0 ? log(ω / ω0) / π : 0.0

"(c, ∂c/∂q) of the attenuation factor μ(ω)/μ0 at real ω (rad/s), q = 1/Qμ."
function attenuationFactor(ω, q; form::Symbol=:dsm, ω0=2π)
    x = azimiX(ω; ω0=ω0)
    if form === :fuji
        return (c=(1 + 2q * x) * (1 + im * q), dcdq=2x + im * (1 + 4q * x))
    elseif form === :dsm
        z = 1 + q * x + im * q / 2
        return (c=z^2, dcdq=2z * (x + im / 2))
    end
    error("form must be :fuji or :dsm")
end

"μ-part contraction of the Love kernel densities K (kernelDensities) with the elastic moduli m."
muContraction(K, m) = (4m.N / 3) * (K.A + K.C) - (2m.N / 3) * K.F + m.L * K.L + m.N * K.N

"""
    ccWeights(uω, ωs, ωI, tlen; window, taper=0.2, dt=0.5, ramp=20.0) -> (cT, cA, t, u, W)

Traveltime (cT, = traveltimeWeights(...).c) and amplitude (cA, δlnA) weights.
"""
function ccWeights(uω, ωs, ωI, tlen; window, taper=0.2, dt=0.5, ramp=20.0)
    tw = traveltimeWeights(uω, ωs, ωI, tlen; window=window, taper=taper, dt=dt, ramp=ramp)
    nω = length(ωs); Δω = 2π / tlen
    w = _taperWeights(nω, taper); w′ = copy(w); w′[1] /= 2
    e = exp.(ωI .* tw.t)
    JA = tw.u .* tw.W ./ (sum(tw.u .^ 2 .* tw.W) * dt)
    cA = [(Δω / π) * w′[k] * sum(JA .* cis.(ωs[k] .* tw.t) .* e) * dt for k in 1:nω]
    return (cT=tw.c, cA=cA, t=tw.t, u=tw.u, W=tw.W)
end

"Linear amplitude anomaly δlnA = ∫ a W (b - a) dt / ∫ a² W dt (same definition as cA)."
dlnAmp(t, a, b, W) = sum(a .* W .* (b .- a)) / sum(a .^ 2 .* W)

"""
    vsqsKernelAt(dS, dR, S, M, Rcv, n, Q, w; model, form=:dsm, side=:upper)

Kernel densities at Q (per km³) of the traveltime δT (s) and of δlnA for
δln Vs (fixed κ, ρ, q) and for δq (q = 1/Qμ, absolute), with w = ccWeights(...).
Returns (T_lnVs, T_q, A_lnVs, A_q, q).
"""
function vsqsKernelAt(dS, dR, S::PointGeo, M, Rcv::PointGeo, n, Q::PointGeo, w; model, form::Symbol=:dsm, side::Symbol=:upper)
    ES, US = sgtAtAllω(dS, S, M, Q; side=side)
    ER, UR = sgtAtAllω(dR, Rcv, n, Q; side=side)
    iz = _zoneOfRadius(model, Q.r; side=side)
    ξ = Q.r / dS.R
    m = elasticMaterials(model, iz, ξ)
    qμ = _poly(model.C_Qμ[iz, :], ξ); q = qμ > 0 ? 1 / qμ : 0.0
    Tμ = 0.0; Tq = 0.0; Aμ = 0.0; Aq = 0.0
    for k in eachindex(w.cT)
        ω = dS.ω[k]; ωc = ω - im * dS.ωI
        K = kernelDensities(view(ER, k, :, :), view(ES, k, :, :), view(UR, k, :), view(US, k, :), ωc)
        kμ = muContraction(K, m)
        f = attenuationFactor(ω, q; form=form)
        Tμ += real(w.cT[k] * f.c * kμ);    Tq += real(w.cT[k] * f.dcdq * kμ)
        Aμ += real(w.cA[k] * f.c * kμ);    Aq += real(w.cA[k] * f.dcdq * kμ)
    end
    return (T_lnVs=2Tμ, T_q=Tq, A_lnVs=2Aμ, A_q=Aq, q=q)
end
