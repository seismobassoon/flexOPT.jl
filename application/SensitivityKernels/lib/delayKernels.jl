# application/SensitivityKernels/lib/delayKernels.jl   (Claude-authored, asked by N. Fuji)
#
# Block-integrated travel-time kernels from flexOPT's strain Green's tensors (SGT) in a 1-D Earth:
# 20 source-side functions (moment tensor) and 10 receiver-side ones (unit force), as in Zhao & Chevrot (2011).
# Solver: lib/sgt/sgtRadial1D.jl (radial functions per ω and l) on dev/spherical1Delastic/lib. src/ is not touched.
#
# Parameters, for each radius and block:   1 dlnVp   2 dlnVsv   3 dlnVsh   4 dlnρ (speeds fixed)   5 d(1/Qμ)
#   δt = Re Σ_k c_k ∫ [ω_c² δρ u^R·u^S - ε^R:δC:ε^S] dV        c_k from `delayWeights`
# Source terms on the meridian φ = 0 (m = azimuthal order):
#   even  Mrr (0)   Mθθ+Mφφ (0)   Mrθ (1)   Mθθ-Mφφ (2)   -> rr, θθ, φφ, rθ : 16 functions
#   odd   Mrφ (1)   Mθφ (2)                              -> rφ, θφ         :  4 functions
#   forces: fr (0), fθ (1) even: 8 ; fφ (1) odd: 2
# Displacements (density kernel): 10 and 5.

using LinearAlgebra, Printf

const CK_NP = 5
# (source tensor or force, m, odd?)
const CK_MOMENT = (((1.0,0,0,0,0,0),0,false), ((0,0,0,0.5,0,0.5),0,false), ((0,1.0,0,0,0,0),1,false),
                   ((0,0,0,0.5,0,-0.5),2,false), ((0,0,1.0,0,0,0),1,true), ((0,0,0,0,1.0,0),2,true))
const CK_FORCE = (((1.0,0,0),0,false), ((0,1.0,0),1,false), ((0,0,1.0),1,true))
const CK_EVEN = (1, 2, 3, 4); const CK_ODD = (5, 6)
# radial slots j = (∂rU, U/r, V/r, W/r, ∂rV, ∂rW): non-zero slots of each strain component
const CK_SLOTS = ((1,), (2, 3, 4), (2, 3, 4), (2, 3, 4, 5, 6), (2, 3, 4, 5, 6), (3, 4))
const CK_DSLOTS = ((1,), (2, 3), (2, 3))                     # (U, V, W) entering u_r, u_θ, u_φ
imagslot(odd, w) = xor(odd, w)                               # entry of A purely imaginary?

"Real angular tables T[(kind, m, c, j)][l+1, iθ]; kind 1: strain, 2: displacement."
function angularTables(lmax, θdeg)
    nθ = length(θdeg); T = Dict{NTuple{4,Int},Matrix{Float64}}()
    for m in 0:2, c in 1:6, j in CK_SLOTS[c]; T[(1, m, c, j)] = zeros(lmax + 1, nθ); end
    for m in 0:2, c in 1:3, j in CK_DSLOTS[c]; T[(2, m, c, j)] = zeros(lmax + 1, nθ); end
    Threads.@threads for i in 1:nθ
        tab = legendreTable2(lmax, 2, deg2rad(θdeg[i])); A = zeros(ComplexF64, 6, 6, 1); B = zeros(ComplexF64, 3, 3, 1)
        for m in 0:2, l in m:lmax
            angularMatrices!(A, B, (tab,), l, m)
            for c in 1:6, j in CK_SLOTS[c]
                T[(1, m, c, j)][l+1, i] = imagslot(c > 4, j == 4 || j == 6) ? imag(A[c, j, 1]) : real(A[c, j, 1])
            end
            for c in 1:3, j in CK_DSLOTS[c]
                T[(2, m, c, j)][l+1, i] = imagslot(c == 3, j == 3) ? imag(B[c, j, 1]) : real(B[c, j, 1])
            end
        end
    end
    return T
end

"Load combinations (P-SV 4 columns, SH 2 columns) of one unit source at order l, m."
function loads(l, m, src, R, ξs)
    c = poleSourceCoefficients(l, m, src)
    return (c.P[1] + c.P[3] / (R * ξs), c.P[2] / R, c.B[1] + c.B[3] / (R * ξs), c.B[2] / R),
           (c.C[1] + c.C[3] / (R * ξs), c.C[2] / R)
end

"Cosine cut of the sum over l between l1 and l2."
ltap(l, l1, l2) = l <= l1 ? 1.0 : l >= l2 ? 0.0 : 0.5 + 0.5cos(π * (l - l1) / (l2 - l1))

"""
    fieldTables!(E, U, iω, rad, r_km, R, rs, family, T; taper)

Adds one frequency to E[iω, pair, ir, iθ] (20 or 10 strains) and U[iω, pair, ir, iθ] (10 or 5 displacements).
Order of the pairs: for every even source rr, θθ, φφ, rθ, then for every odd source rφ, θφ (r, θ then φ for U).
"""
function fieldTables!(E, U, iω, rad, r_km, R, rs, family, T; taper=0.8, part=:all)
    L = size(rad, 3) - 1; nr = length(r_km); nθ = size(E, 4); ξs = rs / R; l1 = floor(Int, taper * L)
    srcs = family === :moment ? CK_MOMENT : CK_FORCE
    F = zeros(ComplexF64, nr, L + 1); out = zeros(ComplexF64, nr, nθ); acc = similar(out); ie = 0; iu = 0
    for (a, m, odd) in srcs
        src = family === :moment ? pointSource(M=a, order=:upper) : pointSource(f=a)
        # g[ir, slot, l+1] for +m and -m; slots of the strain and of the displacement
        g = zeros(ComplexF64, nr, 9, L + 1, 2)
        for l in m:L, (q, ms) in enumerate(m == 0 ? (0,) : (m, -m))
            sP, sC = loads(l, ms, src, R, ξs); w = ltap(l, l1, L + 1)
            sP = (part === :SH ? 0.0 : w) .* sP; sC = (part === :PSV ? 0.0 : w) .* sC      # part: toroidal or spheroidal waves alone (tests)
            @inbounds for ir in 1:nr
                u = du = v = dv = zero(ComplexF64)
                for j in 1:4
                    u += sP[j] * rad[ir, j, l+1]; du += sP[j] * rad[ir, 4+j, l+1]; v += sP[j] * rad[ir, 8+j, l+1]; dv += sP[j] * rad[ir, 12+j, l+1]
                end
                ww = sC[1] * rad[ir, 17, l+1] + sC[2] * rad[ir, 18, l+1]; dw = sC[1] * rad[ir, 19, l+1] + sC[2] * rad[ir, 20, l+1]; ρ = 1 / r_km[ir]
                g[ir, 1, l+1, q] = du; g[ir, 2, l+1, q] = u * ρ; g[ir, 3, l+1, q] = v * ρ; g[ir, 4, l+1, q] = ww * ρ
                g[ir, 5, l+1, q] = dv; g[ir, 6, l+1, q] = dw; g[ir, 7, l+1, q] = u; g[ir, 8, l+1, q] = v; g[ir, 9, l+1, q] = ww
            end
        end
        function add!(kind, c, slots, shift, oddc)
            fill!(acc, 0)
            for j in slots
                p = imagslot(oddc, kind == 1 ? (j == 4 || j == 6) : j == 3); sg = (isodd(m) ? -1 : 1) * (p ? -1 : 1); ph = p ? im : one(ComplexF64)
                @views F .= ph .* (g[:, j+shift, :, 1] .+ (m == 0 ? 0 : sg) .* g[:, j+shift, :, 2])
                all(iszero, F) && continue
                tab = T[(kind, m, c, j)]
                mul!(reshape(reinterpret(Float64, out), 2nr, nθ), reshape(reinterpret(Float64, F), 2nr, L + 1), view(tab, 1:L+1, :)); acc .+= out
            end
        end
        for c in (odd ? (5, 6) : (1, 2, 3, 4)); ie += 1; add!(1, c, CK_SLOTS[c], 0, odd); @views E[iω, ie, :, :] .= acc; end
        for c in (odd ? (3,) : (1, 2)); iu += 1; add!(2, c, CK_DSLOTS[c], 6, odd); @views U[iω, iu, :, :] .= acc[nr-size(U, 3)+1:nr, :]; end      # surfaceOnly: last radius
    end
end

"All tables of one point source (family :moment at depth, or :force at the surface)."
function sgtTables(sys, family, rs, radii, ωs, ωI, T, θdeg; lmax, taper=0.8, gamma=nothing, surfaceOnly=false, part=:all)
    R = sys.psv.R; np = family === :moment ? (20, 10) : (10, 5)
    E = zeros(ComplexF32, length(ωs), np[1], length(radii), length(θdeg)); U = zeros(ComplexF32, length(ωs), np[2], surfaceOnly ? 1 : length(radii), length(θdeg))
    computeSGTRadial(sys; family=family, rs_km=rs, radii=radii, ωs=ωs, ωI=ωI, lmaxOf=(lmax isa Function ? lmax : _ -> lmax), T=ComplexF64, gamma=gamma, verbose=false,
        sink=(iω, rad) -> fieldTables!(E, U, iω, rad, radii, R, rs, family, T; taper=taper, part=part))
    return (E=E, U=U, family=family, rs=float(rs), dθ=θdeg[2] - θdeg[1])
end

# ---------------------------------------------------------------------------
# geometry: positions are unit vectors; local basis r̂, θ̂ (away from the pole point), φ̂
# ---------------------------------------------------------------------------
north(p) = (v = [-p[3] * p[1], -p[3] * p[2], p[1]^2 + p[2]^2]; v ./ norm(v))
"Tensor (GCMT r, t, p) -> even (Mrr, Mθθ+Mφφ, Mrθ, Mθθ-Mφφ) and odd (Mrφ, Mθφ) weights for the meridian of direction (cos, sin) from south to east."
@inline function turnMoment(M, c, s)
    rr, tt, pp, rt, rp, tp = M; c2 = c^2 - s^2; s2 = 2c * s
    return (rr, tt + pp, c * rt + s * rp, c2 * (tt - pp) + 2s2 * tp, -s * rt + c * rp, -0.5s2 * (tt - pp) + c2 * tp)
end

"""
    delayWeights(C, u, ts; ramp=25)

c_k with δt = Re Σ c_k δu_k: cross-correlation delay (positive: late) of the filtered record over the times `ts` (regular step, cosine ramps at both ends).
`C` from `filteredWeights(ts, band)`, `u` from `recordSpectrum`.
"""
function delayWeights(C, u, ts; ramp=25.0)
    dt = ts[2] - ts[1]; x = real.(C * u); n = length(ts); dx = [(x[min(i + 1, n)] - x[max(i - 1, 1)]) / (ts[min(i + 1, n)] - ts[max(i - 1, 1)]) for i in 1:n]
    W = [(z = clamp(min(t - ts[1], ts[end] - t) / ramp, 0, 1); 0.5 - 0.5cos(π * z)) for t in ts]; h = -W .* dx ./ (sum(W .* dx .^ 2) * dt)
    return [dt * sum(h[i] * C[i, k] for i in 1:n) for k in axes(C, 2)]
end

@inline cubicWeights(x) = (-x * (x - 1) * (x - 2) / 6, (x + 1) * (x - 1) * (x - 2) / 2, -(x + 1) * x * (x - 2) / 2, (x + 1) * x * (x - 1) / 6)
"First column and 4 weights for the angle θ (degrees)."
@inline function θstencil(θ, dθ, nθ)
    j = clamp(floor(Int, θ / dθ) + 1, 2, nθ - 2); return j - 1, Float32.(cubicWeights(θ / dθ - (j - 1)))
end

"Displacement spectrum (step in moment) at receiver r, component (cz, cs, cφ) along up, away from the source, φ̂ (source frame); `ir`: surface."
function recordSpectrum(S, ir, s, r, M, comp, ωc)
    ds = r .- dot(r, s) .* s; ds ./= norm(ds); so = -north(s); ea = cross(north(s), s)
    w = turnMoment(M, dot(ds, so), dot(ds, ea)); Δ = rad2deg(acos(clamp(dot(s, r), -1, 1))); j0, q = θstencil(Δ, S.dθ, size(S.U, 4)); u = zeros(ComplexF64, length(ωc))
    for a in 1:4, k in eachindex(ωc)
        A = view(S.U, k, :, ir, j0 + a - 1)
        if comp == 3; x = w[5] * A[9] + w[6] * A[10]; else; x = sum(w[i] * A[2(i-1)+comp] for i in 1:4); end
        u[k] += q[a] * x
    end
    return u ./ (im .* ωc)
end

"dC_q (A, C, F, L, N, ρ) of the 5 parameters at one radius and frequency, complex moduli of the forward solver."
function parameterModuli(model, r, ω, up=true)
    R = model.averagedPlanetRadiusInKilometer; iz = _zoneOfRadius(model, r); ξ = r / R; m = elasticMaterials(model, iz, ξ); η = m.F / (m.A - 2m.L)
    qμ = _poly(model.C_Qμ[iz, :], ξ); qκ = _poly(model.C_Qκ[iz, :], ξ); x = log(ω / 2π) / π; g(Q) = Q > 0 ? (1 + (x + 0.5im) / Q)^2 : 1.0 + 0im
    cμ, cκ = g(qμ), g(qκ); d = cμ - cκ; dc = 2 * (1 + (x + 0.5im) / qμ) * (x + 0.5im); N = m.N
    A = cκ * (m.A - 4N / 3) + cμ * 4N / 3; C = cκ * (m.C - 4N / 3) + cμ * 4N / 3; F = cκ * (m.F + 2N / 3) - cμ * 2N / 3
    return ((2cκ * m.A, 2cκ * m.C, 2cκ * η * m.A, 0im, 0im, 0im), (0im, 0im, -4cκ * η * m.L, 2cμ * m.L, 0im, 0im),
            (8d * N / 3, 8d * N / 3, -4d * N / 3, 0im, 2cμ * N, 0im), (A, C, F, cμ * m.L, cμ * N, m.ρ + 0im), (4N / 3 * dc, 4N / 3 * dc, -2N / 3 * dc, dc * m.L, dc * N, 0im))
end

"""
    blockKernel(S, G, W, s, r, M, comp, P, area, blk, nblk, irs)

K[parameter, ir, block] (per unit r² dr: radial weights applied afterwards). P 3×n unit vectors, area (sr), blk block numbers.
W[2, k, q, x, ir]: real and imaginary parts of c_k/(iω_c) dC_q,x at each radius (`radialWeights`). comp 1 Z, 2 R (away), 3 T (φ̂ about the source).
"""
function blockKernel(S, G, W, s, r, M, comp, P, area, blk, nblk, irs; far=nothing)
    nf = size(S.E, 1); nr = size(S.E, 3); nθ = size(S.E, 4); nt = Threads.maxthreadid(); K = [zeros(Float32, CK_NP, nr, nblk) for _ in 1:nt]
    ns, es = -north(s), cross(north(s), s); xr = r .* dot(r, s) .- s; xr ./= norm(xr); fT = cross(s, r); fT ./= norm(fT)     # xr: away from the source
    dir = comp == 1 ? r : comp == 2 ? xr : fT
    Threads.@threads :static for th in 1:nt
        eS = zeros(ComplexF32, nf, 9); eR = zeros(ComplexF32, nf, 9); I6 = zeros(Float32, 2, nf, 6); KK = K[th]
        for n in th:nt:size(P, 2)
            p = (P[1, n], P[2, n], P[3, n]); cs = clamp(p[1] * s[1] + p[2] * s[2] + p[3] * s[3], -1, 1); cr = clamp(p[1] * r[1] + p[2] * r[2] + p[3] * r[3], -1, 1)
            # azimuth about s (from south to east) and about r (from the force direction)
            hs = p .- cs .* Tuple(s); hr = p .- cr .* Tuple(r); as = sqrt(sum(abs2, hs)); ar = sqrt(sum(abs2, hr)); (as < 1e-7 || ar < 1e-7) && continue
            w = turnMoment(M, sum(hs .* Tuple(ns)) / as, sum(hs .* Tuple(es)) / as)
            φs = (s[2] * p[3] - s[3] * p[2], s[3] * p[1] - s[1] * p[3], s[1] * p[2] - s[2] * p[1]) ./ as
            φr = (r[2] * p[3] - r[3] * p[2], r[3] * p[1] - r[1] * p[3], r[1] * p[2] - r[2] * p[1]) ./ ar
            f = comp == 1 ? (1.0, 0.0, 0.0) : (0.0, sum(hr .* Tuple(dir)) / ar, sum(φat(r, hr ./ ar) .* Tuple(dir)))
            # receiver frame in the source frame: φ̂r = cψ φ̂s - sψ θ̂s, θ̂r = cψ θ̂s + sψ φ̂s
            θs = (φs[2] * p[3] - φs[3] * p[2], φs[3] * p[1] - φs[1] * p[3], φs[1] * p[2] - φs[2] * p[1]); cψ = sum(φs .* φr); sψ = -sum(θs .* φr)
            js, qs = θstencil(rad2deg(atan(as, cs)), S.dθ, nθ); jr, qr = θstencil(rad2deg(atan(ar, cr)), G.dθ, nθ); b = blk[n]
            for ir in irs
                far === nothing || far(ir, js, jr) || continue
                fields!(eS, S.E, S.U, w, qs, js, ir, Val(4)); fields!(eR, G.E, G.U, f, qr, jr, ir, Val(2)); turn!(eR, Float32(cψ), Float32(sψ)); invariants!(I6, eS, eR)
                @inbounds for q in 1:CK_NP
                    v = 0.0f0
                    @simd for i in 1:12nf; v += I6[i] * W[i, q, ir]; end
                    KK[q, ir, b] += Float32(area[n]) * v
                end
            end
        end
    end
    return reduce(+, K)
end
"φ̂ at the pole point c for the horizontal unit direction h (h from c towards the point)."
φat(c, h) = (c[2] * h[3] - c[3] * h[2], c[3] * h[1] - c[1] * h[3], c[1] * h[2] - c[2] * h[1])

"e[k, 1:6] strain rr θθ φφ rθ rφ θφ, e[k, 7:9] displacement; w: ne even weights then the odd ones."
@inline function fields!(e, E, U, w, q, j0, ir, ::Val{ne}) where {ne}
    fill!(e, 0); nf = size(e, 1); no = length(w) - ne
    @inbounds for a in 1:4
        j = j0 + a - 1
        for i in 1:ne
            x = Float32(w[i]) * q[a]; x == 0 && continue
            for c in 1:4; @simd for k in 1:nf; e[k, c] += x * E[k, 4(i-1)+c, ir, j]; end; end
            for c in 1:2; @simd for k in 1:nf; e[k, 6+c] += x * U[k, 2(i-1)+c, ir, j]; end; end
        end
        for i in 1:no
            x = Float32(w[ne+i]) * q[a]; x == 0 && continue
            for c in 1:2; @simd for k in 1:nf; e[k, 4+c] += x * E[k, 4ne+2(i-1)+c, ir, j]; end; end
            @simd for k in 1:nf; e[k, 9] += x * U[k, 2ne+i, ir, j]; end
        end
    end
end
"Receiver-frame components -> source-frame components (rotation ψ about r̂)."
@inline function turn!(e, c, s)
    cc = c * c; ss = s * s; cs = c * s
    @inbounds @simd for k in axes(e, 1)
        tt, pp, rt, rp, tp, ut, up = e[k, 2], e[k, 3], e[k, 4], e[k, 5], e[k, 6], e[k, 8], e[k, 9]
        e[k, 2] = cc * tt + ss * pp - 2cs * tp; e[k, 3] = ss * tt + cc * pp + 2cs * tp; e[k, 6] = cs * (tt - pp) + (cc - ss) * tp
        e[k, 4] = c * rt - s * rp; e[k, 5] = s * rt + c * rp; e[k, 8] = c * ut - s * up; e[k, 9] = s * ut + c * up
    end
end
"Contractions multiplying δA, δC, δF, δL, δN, δρ (the last one without ω_c²)."
@inline function invariants!(I, a, b)
    @inbounds @simd for k in axes(a, 1)
        ha = a[k, 2] + a[k, 3]; hb = b[k, 2] + b[k, 3]
        A = -ha * hb; C = -a[k, 1] * b[k, 1]; F = -(a[k, 1] * hb + ha * b[k, 1]); L = -4 * (a[k, 4] * b[k, 4] + a[k, 5] * b[k, 5])
        N = -4 * a[k, 6] * b[k, 6] + 2 * (a[k, 2] * b[k, 3] + a[k, 3] * b[k, 2]); D = a[k, 7] * b[k, 7] + a[k, 8] * b[k, 8] + a[k, 9] * b[k, 9]
        I[1, k, 1] = real(A); I[2, k, 1] = imag(A); I[1, k, 2] = real(C); I[2, k, 2] = imag(C); I[1, k, 3] = real(F); I[2, k, 3] = imag(F)
        I[1, k, 4] = real(L); I[2, k, 4] = imag(L); I[1, k, 5] = real(N); I[2, k, 5] = imag(N); I[1, k, 6] = real(D); I[2, k, 6] = imag(D)
    end
end
"Moduli of the parameters at every radius and frequency: D[k, x, q, ir] (x: A C F L N ρ·ω_c²)."
function moduliTable(model, radii, ωs, ωc)
    D = zeros(ComplexF64, length(ωs), 6, CK_NP, length(radii))
    for ir in eachindex(radii), k in eachindex(ωs)
        p = parameterModuli(model, radii[ir], ωs[k])
        for q in 1:CK_NP, x in 1:6; D[k, x, q, ir] = p[q][x] * (x == 6 ? ωc[k]^2 : 1); end
    end
    return D
end
"Real weights of the contractions (flattened as in `invariants!`) for one measurement."
function radialWeights(D, c, ωc)
    nf, _, np, nr = size(D); W = zeros(Float32, 12nf, np, nr)
    for ir in 1:nr, q in 1:np, x in 1:6, k in 1:nf
        z = D[k, x, q, ir] * c[k] / (im * ωc[k]); i = 2nf * (x - 1) + 2(k - 1); W[i+1, q, ir] = real(z); W[i+2, q, ir] = -imag(z)
    end
    return W
end

# ---------------------------------------------------------------------------
# blocks: cells of `fine` degrees inside `region`, of `coarse` degrees outside
# ---------------------------------------------------------------------------
unitv(la, lo) = [cosd(la) * cosd(lo), cosd(la) * sind(lo), sind(la)]
"Cells (lon1, lon2, lat1, lat2): `region` may be nothing (coarse cells everywhere)."
struct Cells; fine::Float64; coarse::Float64; region::Union{Nothing,NTuple{4,Float64}}; end
function cellkey(c::Cells, la, lo)
    g = c.region; inside = g !== nothing && g[1] < mod(lo, 360) < g[2] && g[3] < la < g[4]; st = inside ? c.fine : c.coarse
    i = floor(Int, (la + 90) / st); m = max(1, round(Int, 360cosd(i * st + st / 2 - 90) / st)); return (inside ? 0 : 10^8) + i * 10^4 + floor(Int, mod(lo, 360) / 360 * m)
end
function eqgrid(step)
    n = round(Int, 180 / step); e = range(-90, 90; length=n + 1); la = Float64[]; lo = Float64[]; ar = Float64[]
    for i in 1:n
        m = max(4, round(Int, 360cosd((e[i] + e[i+1]) / 2) / step)); A = (sind(e[i+1]) - sind(e[i])) * 2π / m
        for j in 1:m; push!(la, (e[i] + e[i+1]) / 2); push!(lo, (j - 0.5) * 360 / m); push!(ar, A); end
    end
    return la, lo, ar
end
"Integration grid of `step` degrees with the block of every point; `lat`, `lon`: mean position of the points of each block."
struct Blocks; P::Matrix{Float64}; area::Vector{Float64}; b::Vector{Int}; index::Dict{Int,Int}; n::Int; cells::Cells; lat::Vector{Float64}; lon::Vector{Float64}; end
function Blocks(step; cells=Cells(5, 5, nothing), numbering=step)
    la, lo, ar = eqgrid(numbering); keys_ = sort(unique(cellkey.(Ref(cells), la, lo))); ix = Dict(k => i for (i, k) in enumerate(keys_))
    c = [zeros(3) for _ in keys_]; for i in eachindex(la); c[ix[cellkey(cells, la[i], lo[i])]] .+= ar[i] .* unitv(la[i], lo[i]); end
    step == numbering || ((la, lo, ar) = eqgrid(step)); P = reduce(hcat, unitv.(la, lo))
    B = Blocks(P, ar .* (4π / sum(ar)), zeros(Int, length(la)), ix, length(keys_), cells, [asind(x[3] / norm(x)) for x in c], [atand(x[2], x[1]) for x in c])
    for i in eachindex(la); B.b[i] = blockof(B, la[i], lo[i]); end
    return B
end
"Block of a point; if its cell holds no point of the numbering grid, the neighbour along the parallel is taken."
function blockof(B, la, lo)
    for d in 0:0.25:12, sg in (1, -1); k = get(B.index, cellkey(B.cells, la, lo + sg * d), 0); k > 0 && return k; end
    error("no block near $la $lo")
end
"Polar grid of 8° around a point: rings every 0.25°, or every 0.1° within 2° when `fine`."
function polarGrid(c; fine=false)
    u = normalize(cross(c, abs(c[3]) < 0.9 ? [0, 0, 1.0] : [1.0, 0, 0])); v = cross(c, u); P = Vector{Float64}[]; A = Float64[]
    q = fine ? [collect(0.05:0.1:1.95); collect(2.125:0.25:8.1)] : collect(0.25:0.25:8.0); w = fine ? [fill(0.1, 20); fill(0.25, length(q) - 20)] : fill(0.25, length(q))
    for k in eachindex(q)
        n = max(12, round(Int, 2π * q[k] / 1.4w[k])); in_ = (k == 1 ? 0.0 : q[k] - w[k] / 2)
        for i in 0:n-1
            a = 2π * (i + 0.5 * iseven(k)) / n; push!(P, cosd(q[k]) .* c .+ sind(q[k]) .* (cos(a) .* u .+ sin(a) .* v)); push!(A, 2π * (cosd(in_) - cosd(q[k] + w[k] / 2)) / n)
        end
    end
    return reduce(hcat, P), A
end
handover(d) = d < 3 ? 1.0 : d > 7.5 ? 0.0 : 0.5 + 0.5cos(π * (d - 3) / 4.5)
"Integration points for one source and one receiver: global grid + polar grids."
function pairPoints(B::Blocks, s, r; keep=(p -> true), fine=false)
    dg(p, c) = acosd(clamp(dot(p, c), -1, 1)); P = Vector{Float64}[]; A = Float64[]; b = Int[]
    function add(X, ar, bl, f)
        for i in axes(X, 2)
            p = X[:, i]; a = ar[i] * f(p); (a > 0 && keep(p)) || continue
            push!(P, p); push!(A, a); push!(b, bl === nothing ? blockof(B, asind(clamp(p[3], -1, 1)), rad2deg(atan(p[2], p[1]))) : bl[i])
        end
    end
    add(B.P, B.area, B.b, p -> (1 - handover(dg(p, s))) * (1 - handover(dg(p, r))))
    X, a = polarGrid(s; fine); add(X, a, nothing, p -> handover(dg(p, s))); X, a = polarGrid(r; fine); add(X, a, nothing, p -> handover(dg(p, r)) * (1 - handover(dg(p, s))))
    return reduce(hcat, P), A, b
end
