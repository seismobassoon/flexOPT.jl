# dev/cmbSGT/inv/scatterKernels.jl   (Claude, 31 Dec 2026; first PKP inversion asked by N. Fuji, 31 Dec 2026)
#
# Born scattering of P by δlnVp (Vs, ρ fixed): δλ = 2(λ+2μ) δlnVp, so
#       δu_Z(ω) = -∫ 2(λ+2μ) tr ε^S(Q) tr ε^R(Q) δlnVp(Q) dV        (kernelDensities: K_λ = -tr ε^R tr ε^S)
# Only the dilatation of both sides is needed:  tr = Σ_lm [U' + 2U/r - k V/r] Y_lm.
# Source side on the meridian φ = 0 with the tensor turned to the azimuth of Q (rotateMoment):
#       tr^S = M1 D1 + (M4+M6)/2 D2 + M2 D3 + (M4-M6)/2 D4          (m = 0, 0, 1, 2)
# Receiver side: vertical unit force, m = 0.

const SRC4 = ((1.0, 0, 0, 0, 0, 0), (0, 0, 0, 1.0, 0, 1.0), (0, 1.0, 0, 0, 0, 0), (0, 0, 0, 1.0, 0, -1.0))
const SRC4_M = (0, 0, 1, 2)
moment4(M) = (M[1], (M[4] + M[6]) / 2, M[2], (M[4] - M[6]) / 2)

function loadColumns(l, m, src, R, ξs)
    c = poleSourceCoefficients(l, m, src)
    return ComplexF64[c.P[1]+c.P[3]/(R*ξs), c.P[2]/R, c.B[1]+c.B[3]/(R*ξs), c.B[2]/R]
end

"X[l+1, iθ] for m = 0, 1, 2."
function legendreX(lmax, θdeg)
    X = ntuple(_ -> zeros(lmax + 1, length(θdeg)), 3)
    Threads.@threads for i in eachindex(θdeg)
        t = legendreTable2(lmax, 2, deg2rad(θdeg[i])).X
        for m in 1:3; X[m][:, i] .= view(t, :, m); end
    end
    return X
end

ltaper(l, l1, l2) = l <= l1 ? 1.0 : l >= l2 ? 0.0 : 0.5 * (1 + cospi((l - l1) / (l2 - l1)))

"mul! of complex coefficients [n, l] by a real table [l, θ] (reinterpreted as real)."
function realmul!(D::Matrix{ComplexF64}, F::Matrix{ComplexF64}, X)
    n = size(F, 1); mul!(reshape(reinterpret(Float64, D), 2n, :), reshape(reinterpret(Float64, F), 2n, :), X)
    return D
end

"div coefficient [ir] of one l from the 20 radial functions and the load combination sP."
function divFromRadial!(d, rad, l1, sP, r_km)
    k = sqrt((l1 - 1.0) * l1)
    @inbounds for ir in eachindex(r_km)
        U = dU = V = zero(ComplexF64)
        for j in 1:4; U += sP[j] * rad[ir, j, l1]; dU += sP[j] * rad[ir, 4+j, l1]; V += sP[j] * rad[ir, 8+j, l1]; end
        d[ir] = dU + (2U - k * V) / r_km[ir]
    end
    return d
end

"Dilatation D[ir, iθ, comp] from the radial functions of one ω: family :moment (4 components) or :force (vertical)."
function dilatationTable(rad, r_km, R, rs, family, X; lmax=size(rad, 3) - 1)
    ξs = rs / R; nr = length(r_km); nθ = size(X[1], 2); ncomp = family === :moment ? 4 : 1
    D = zeros(ComplexF64, nr, nθ, ncomp); d = zeros(ComplexF64, nr)
    for c in 1:ncomp
        m = family === :moment ? SRC4_M[c] : 0
        src = family === :moment ? pointSource(M=SRC4[c], order=:upper) : unitSource(:force, 1)
        F = zeros(ComplexF64, nr, lmax + 1)
        for l in m:lmax
            for ms in (m == 0 ? (0,) : (-m, m))
                divFromRadial!(d, rad, l + 1, loadColumns(l, ms, src, R, ξs), r_km)
                @views F[:, l+1] .+= (ms < 0 && isodd(m) ? -1 : 1) .* d
            end
        end
        T = zeros(ComplexF64, nr, nθ); realmul!(T, F, X[m+1][1:lmax+1, :]); D[:, :, c] .= T
    end
    return D
end

"""
One frequency file of the compact basis -> dilatation at the radii `ir` and all θ of X:
R[ir, iθ] (receiver) and S[ir, iθ, comp, iev] (source at depth index izs[iev]).
"""
function dilatationFromBasis(Q, C, rsgt, ir, r_km, R, izs, zs, X, l1, l2)
    nr = length(ir); nev = length(izs); L = min(l2, size(Q, 3) - 1); r = r_km[ir]; nθ = size(X[1], 2)
    F = (zeros(ComplexF64, nr * (2nev + 1), L + 1), zeros(ComplexF64, nr * nev, L + 1), zeros(ComplexF64, nr * nev, L + 1))
    fr = unitSource(:force, 1); src = [pointSource(M=s, order=:upper) for s in SRC4]; d = zeros(ComplexF64, nr); q = zeros(ComplexF64, nr, 2)
    for l in 0:L
        k = sqrt(l * (l + 1.0)); w = ltaper(l, l1, L)
        for a in 1:2, i in 1:nr
            j = ir[i]; o = (a - 1) * 4; q[i, a] = w * (Q[j, o+2, l+1] + (2 * Q[j, o+1, l+1] - k * Q[j, o+3, l+1]) / r[i])
        end
        sR = loadColumns(l, 0, fr, R, 1.0)
        for i in 1:nr
            U = dU = V = zero(ComplexF64)
            for j in 1:4; U += sR[j] * rsgt[ir[i], j, l+1]; dU += sR[j] * rsgt[ir[i], 4+j, l+1]; V += sR[j] * rsgt[ir[i], 8+j, l+1]; end
            F[1][2nev*nr+i, l+1] = w * (dU + (2U - k * V) / r[i])
        end
        for e in 1:nev, c in 1:4
            m = SRC4_M[c]; m > l && continue
            off = c == 2 ? (nev + e - 1) * nr : (e - 1) * nr; G = F[m+1]
            for ms in (m == 0 ? (0,) : (-m, m))
                s = loadColumns(l, ms, src[c], R, (R - zs[e]) / R); sg = ms < 0 && isodd(m) ? -1 : 1
                for a in 1:2
                    amp = sg * sum(C[izs[e], (j-1)*2+a, l+1] * s[j] for j in 1:4)
                    @views G[off+1:off+nr, l+1] .+= amp .* q[:, a]
                end
            end
        end
    end
    out = map(1:3) do m; D = zeros(ComplexF64, size(F[m], 1), nθ); realmul!(D, F[m], X[m][1:L+1, :]); D; end
    S = zeros(ComplexF32, nr, nθ, 4, nev)
    for e in 1:nev
        @views S[:, :, 1, e] .= out[1][(e-1)*nr+1:e*nr, :]; @views S[:, :, 2, e] .= out[1][(nev+e-1)*nr+1:(nev+e)*nr, :]
        @views S[:, :, 3, e] .= out[2][(e-1)*nr+1:e*nr, :]; @views S[:, :, 4, e] .= out[3][(e-1)*nr+1:e*nr, :]
    end
    return ComplexF32.(out[1][2nev*nr+1:end, :]), S
end

"Distance and azimuth (radians, azimuth from north through east) from a to b (latitude, longitude in degrees)."
function distAz(la1, lo1, la2, lo2)
    a, b, d = deg2rad(la1), deg2rad(la2), deg2rad(lo2 - lo1)
    x = cos(b) * sin(d); y = cos(a) * sin(b) - sin(a) * cos(b) * cos(d)
    return atan(hypot(x, y), sin(a) * sin(b) + cos(a) * cos(b) * cos(d)), atan(x, y)
end
"geographic -> geocentric latitude (degrees)"
geocentric(la) = rad2deg(atan((1 - 1 / 298.257)^2 * tan(deg2rad(la))))
"Tensor (GCMT r, t, p) in the frame of the meridian towards azimuth az."
turned(M, az) = rotateMoment(M, π - az)

"Vertical spectrum at distance θ (rad), azimuth az, from the adjoint radial functions at the source radius (rad[20, l+1])."
function verticalFromForce(rad, rs, R, θ, az, M; l1, l2)
    Mp = turned(M, az); w = (Mp[1], Mp[4], Mp[6], -2Mp[2]); L = min(l2, size(rad, 2) - 1); tab = legendreTable2(L, 0, θ)
    fr = unitSource(:force, 1); u = zero(ComplexF64)
    for l in 0:L
        s = loadColumns(l, 0, fr, R, 1.0); v = (0.0im, 0.0im, 0.0im, 0.0im)
        for j in 1:4; v = v .+ s[j] .* (rad[j, l+1], rad[4+j, l+1], rad[8+j, l+1], rad[12+j, l+1]); end
        _, e = modeFields((v..., 0.0im, 0.0im), rs, tab, l, 0)
        u += ltaper(l, l1, L) * sum(w[i] * e[i] for i in 1:4)
    end
    return u
end

# ---- waveforms: the source wavelet is the observed PKIKP of the trace itself (or a mean over the event) ----
"cosine-edged window (1 s ramps) over [a, b]"
win(t, a, b) = t < a || t > b ? 0.0 : min(1.0, 0.5 - 0.5cospi(min(1.0, t - a)), 0.5 - 0.5cospi(min(1.0, b - t)))
"Σ_t x(t) w(t) e^{∓(iω + ω_I)t} dt: sg = -1 spectrum of x (its synthesis is Re Σ X e^{(iω+ω_I)t}), sg = +1 weights B with ∫ y x w dt = Re Σ Y B"
function windowSpectrum(x, t, a, b, tc, ωs, ωI, sg)
    X = zeros(ComplexF64, length(ωs)); dt = t[2] - t[1]
    for n in eachindex(t)
        w = win(t[n] - tc, a, b); w == 0 && continue
        q = x[n] * w * dt * exp(sg * ωI * t[n]); for k in eachindex(ωs); X[k] += q * cis(sg * ωs[k] * t[n]); end
    end
    return X
end
synthTime(U, amp, t, ωs, ωI) = [(z = 0.0im; for k in eachindex(ωs); z += amp[k] * U[k] * cis(ωs[k] * s); end; real(z) * exp(ωI * s)) for s in t]
"Filter F taking the synthetic PKIKP (time series u) to the observed one (x), both windowed -4..+9 s about their peaks; rp: band ramp."
function wavelet(x, t, tcx, u, tcu, ωs, ωI, rp)
    W = windowSpectrum(x, t, -4.0, 9.0, tcx, ωs, ωI, -1) .* rp; U = windowSpectrum(u, t, -4.0, 9.0, tcu, ωs, ωI, -1)
    return W .* conj.(U) ./ (abs2.(U) .+ 0.03 * sum(abs2, U) / length(U))
end
