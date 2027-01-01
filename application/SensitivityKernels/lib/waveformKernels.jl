# application/SensitivityKernels/lib/waveformKernels.jl   (Claude-authored)
#
# Derivatives of the filtered displacement at chosen times, per block and layer, from the same 20 + 10 strain Green's tensors:
#   δu(t_j) = Re Σ_k c_jk / (iω_k) ∫ [-ε^R : δC : ε^S] dV
# The points of one block are summed first for every frequency; the times come last, so their number costs almost nothing.
# Parameters: 1 dlnVp   2 dlnVsv   3 dlnVsh   4 dln(1/Qμ).  Density is not computed (no displacement table is stored below the surface).

const WP = 4; const WQ = (1, 2, 3, 5)                       # columns of parameterModuli

"A, C, F, L, N moduli × r² dr / (iω) of the four parameters: M[k, x, q, ir]."
function waveformModuli(model, radii, w, ωs, ωc)
    M = zeros(ComplexF64, length(ωs), 5, WP, length(radii))
    for ir in eachindex(radii), k in eachindex(ωs)
        p = parameterModuli(model, radii[ir], ωs[k]); r = radii[ir] / model.averagedPlanetRadiusInKilometer; iq = 1 / _poly(model.C_Qμ[_zoneOfRadius(model, radii[ir]), :], r)
        for q in 1:WP, x in 1:5; M[k, x, q, ir] = p[WQ[q]][x] * w[ir] / (im * ωc[k]) * (q == WP ? iq : 1); end
    end
    return M
end

"Strain at one point for all radii: e[2k-1:2k, 1:6, ir] (real and imaginary parts; rr θθ φφ rθ rφ θφ). E: tables seen as real numbers."
@inline function strains!(e, E, w, q, j0, ::Val{ne}) where {ne}
    n, _, nr, _ = size(E)
    @inbounds for ir in 1:nr
        for i in eachindex(w)
            ev = i <= ne; o = ev ? 4(i - 1) : 4ne + 2(i - ne - 1); y = Float32(w[i]); x1, x2, x3, x4 = y * q[1], y * q[2], y * q[3], y * q[4]
            for c in 1:(ev ? 4 : 2); cc = ev ? c : 4 + c
                if i == 1 || i == ne + 1; @simd ivdep for k in 1:n; e[k, cc, ir] = x1 * E[k, o+c, ir, j0] + x2 * E[k, o+c, ir, j0+1] + x3 * E[k, o+c, ir, j0+2] + x4 * E[k, o+c, ir, j0+3]; end
                else; @simd ivdep for k in 1:n; e[k, cc, ir] += x1 * E[k, o+c, ir, j0] + x2 * E[k, o+c, ir, j0+1] + x3 * E[k, o+c, ir, j0+2] + x4 * E[k, o+c, ir, j0+3]; end; end
            end
        end
    end
end
"Receiver strain turned by ψ about r̂, real parts first: t[k, component], then the imaginary parts at t[nf+k, component]; same for the source strain without rotation."
@inline function split!(t, e, ir, nf)
    @inbounds for c in 1:6; @simd ivdep for k in 1:nf; t[k, c] = e[2k-1, c, ir]; t[nf+k, c] = e[2k, c, ir]; end; end
end
"-ε^R:ε^S contractions of A, C, F, L, N times the area of the point, added to I[k, x, ir] (real parts 1:nf, imaginary parts nf+1:2nf)."
@inline function addPoint!(I, a, e, ta, te, c, s, area)
    cc = c * c; ss = s * s; cs = c * s; nf = size(a, 1) ÷ 2
    @inbounds for ir in axes(a, 3); split!(ta, a, ir, nf); split!(te, e, ir, nf)
        @simd ivdep for k in 1:2nf
            t0, p0, r0, q0, h0 = te[k, 2], te[k, 3], te[k, 4], te[k, 5], te[k, 6]
            te[k, 2] = cc * t0 + ss * p0 - 2cs * h0; te[k, 3] = ss * t0 + cc * p0 + 2cs * h0; te[k, 6] = cs * (t0 - p0) + (cc - ss) * h0; te[k, 4] = c * r0 - s * q0; te[k, 5] = s * r0 + c * q0
        end
        @simd ivdep for k in 1:nf; i = nf + k
            z, zi, t, ti, p, pi_, r, ri, q, qi, h, hi = ta[k, 1], ta[i, 1], ta[k, 2], ta[i, 2], ta[k, 3], ta[i, 3], ta[k, 4], ta[i, 4], ta[k, 5], ta[i, 5], ta[k, 6], ta[i, 6]
            Z, Zi, T, Ti, P, Pi, R, Ri, Q, Qi, H, Hi = te[k, 1], te[i, 1], te[k, 2], te[i, 2], te[k, 3], te[i, 3], te[k, 4], te[i, 4], te[k, 5], te[i, 5], te[k, 6], te[i, 6]
            d = t + p; di = ti + pi_; D = T + P; Di = Ti + Pi
            I[k, 1, ir] -= area * (d * D - di * Di); I[i, 1, ir] -= area * (d * Di + di * D)
            I[k, 2, ir] -= area * (z * Z - zi * Zi); I[i, 2, ir] -= area * (z * Zi + zi * Z)
            I[k, 3, ir] -= area * (z * D - zi * Di + d * Z - di * Zi); I[i, 3, ir] -= area * (z * Di + zi * D + d * Zi + di * Z)
            I[k, 4, ir] -= 4area * (r * R - ri * Ri + q * Q - qi * Qi); I[i, 4, ir] -= 4area * (r * Ri + ri * R + q * Qi + qi * Q)
            I[k, 5, ir] += area * (2 * (t * P - ti * Pi + p * T - pi_ * Ti) - 4 * (h * H - hi * Hi)); I[i, 5, ir] += area * (2 * (t * Pi + ti * P + p * Ti + pi_ * T) - 4 * (h * Hi + hi * H))
        end
    end
end

"""
    waveformKernel(ES, dθS, EG, dθG, M, layer, C, s, r, moment, comp, P, area, blk, nblk)

G[parameter, layer, block, time]: change of u(t_j) per unit perturbation. `C` from `filteredWeights`, `M` from `waveformModuli`, `layer`: layer of every radius.
`comp` 1 Z (up), 2 R (away from the source), 3 T (φ̂ about the source, left of the path); several components: pass a tuple, and a tuple of C.
"""
function waveformKernel(ES, dθS, EG, dθG, M, layer, C::Tuple, s, r, moment, comps::Tuple, P, area, blk, nblk)
    nf, _, nr, nθ = size(ES); RS = realTables(ES); RG = realTables(EG); nθG = size(EG, 4); NL = maximum(layer); G = Tuple(zeros(Float32, WP, NL, nblk, size(c, 1)) for c in C)
    ns, es = -north(s), cross(north(s), s); xr = r .* dot(r, s) .- s; xr ./= norm(xr); fT = cross(s, r); fT ./= norm(fT); dirs = (r, xr, fT)
    pts = [Int[] for _ in 1:nblk]; for n in eachindex(blk); push!(pts[blk[n]], n); end; order = sortperm(length.(pts); rev=true); next = Threads.Atomic{Int}(1)
    @sync for _ in 1:Threads.nthreads(); Threads.@spawn begin
        old = get_zero_subnormals(); set_zero_subnormals(true)
        a = zeros(Float32, 2nf, 6, nr); e = similar(a); ta = zeros(Float32, 2nf, 6); te = similar(ta); I = [zeros(Float32, 2nf, 5, nr) for _ in comps]; K = zeros(ComplexF64, nf, WP, NL)
        while true
            i = Threads.atomic_add!(next, 1); i > nblk && break; b = order[i]; isempty(pts[b]) && continue; foreach(x -> fill!(x, 0), I)
            for n in pts[b]
                p = (P[1, n], P[2, n], P[3, n]); cs = sum(p .* Tuple(s)); cr = sum(p .* Tuple(r)); hs = p .- cs .* Tuple(s); hr = p .- cr .* Tuple(r); as = sqrt(sum(abs2, hs)); ar = sqrt(sum(abs2, hr)); (as < 1e-7 || ar < 1e-7) && continue
                w = turnMoment(moment, sum(hs .* Tuple(ns)) / as, sum(hs .* Tuple(es)) / as); φs = φat(s, hs ./ as); φr = φat(r, hr ./ ar); θs = φat(φs, p); cψ = sum(φs .* φr); sψ = -sum(θs .* φr)
                js, qs = θstencil(rad2deg(atan(as, cs)), dθS, nθ); jr, qr = θstencil(rad2deg(atan(ar, cr)), dθG, nθG); strains!(a, RS, w, qs, js, Val(4))
                for (z, comp) in enumerate(comps); d = Tuple(dirs[comp]); f = comp == 1 ? (1.0, 0.0, 0.0) : (0.0, sum(hr .* d) / ar, sum(φr .* d))
                    strains!(e, RG, f, qr, jr, Val(2)); addPoint!(I[z], a, e, ta, te, Float32(cψ), Float32(sψ), Float32(area[n])); end
            end
            for z in eachindex(comps); fill!(K, 0)
                @inbounds for ir in 1:nr, q in 1:WP, x in 1:5; @simd for k in 1:nf; K[k, q, layer[ir]] += M[k, x, q, ir] * complex(I[z][k, x, ir], I[z][nf+k, x, ir]); end; end
                G[z][:, :, b, :] .= reshape(permutedims(real.(C[z] * reshape(K, nf, :))), WP, NL, :)
            end
        end
        set_zero_subnormals(old)
    end; end
    GC.@preserve ES EG nothing      # the tables stay in memory while they are seen as real numbers
    return G
end
waveformKernel(ES, dθS, EG, dθG, M, layer, C::AbstractMatrix, s, r, moment, comp::Int, P, area, blk, nblk) = only(waveformKernel(ES, dθS, EG, dθG, M, layer, (C,), s, r, moment, (comp,), P, area, blk, nblk))
realTables(E) = unsafe_wrap(Array, Ptr{Float32}(pointer(E)), (2size(E, 1), size(E, 2), size(E, 3), size(E, 4)))      # E stays referenced by the caller
"The filtered displacement at the same times: `C` as above, `u` from `recordSpectrum`."
waveform(C, u) = real.(C * u)
