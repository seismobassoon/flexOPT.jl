# application/SensitivityKernels/check.jl   (Claude-authored): three independent checks at `period` (50 s by default)
#   1. reciprocity: M : strain (at the source, of a force at the station) = displacement at the station
#   2. one scatterer off the source-station plane, redone with Cartesian tensors and strains differentiated from the displacement: it sees the sign of the
#      SH / P-SV cross terms, which cancel in any 1-D perturbed Earth
#   3. delays: kernels summed over the globe against central differences of two perturbed 1-D Earths
relerr(a, b) = norm(a .- b) / norm(b)
tensor3(M) = [M[1] M[4] M[5]; M[4] M[2] M[6]; M[5] M[6] M[3]]
const PAIRS6 = ((1, 1, 1), (2, 2, 2), (3, 3, 3), (1, 2, 4), (1, 3, 5), (2, 3, 6))
const CHECK_M = (0.3, 0.5, -0.8, 0.4, -0.6, 0.7); const CHECK_S = (10.0, 140.0, 150.0)
function checkReciprocity(sys, B, TB)
    la, lo, depth = CHECK_S; s = unitv(la, lo); S = sourceTables(sys, B, [RE], TB; depth); G = stationTables(sys, B, [RE - depth], TB); Q = (s, -north(s), cross(north(s), s)); m = tensor3(CHECK_M); Mc = sum(m[i, j] .* (Q[i] * Q[j]') for i in 1:3, j in 1:3); nf = length(B.ωs); worst = 0.0
    for (Δ, az) in ((40.0, 15.0), (75.0, 37.0), (110.0, 60.0), (95.0, 200.0))
        r = away(la, lo, Δ, az); dirs = (r, normalize(r .* dot(r, s) .- s), normalize(cross(s, r))); h = normalize(s .- dot(s, r) .* r); φ = cross(r, h); K = (s, cross(φ, s), φ); j, q = θstencil(Δ, G.dθ, length(B.θ))
        for c in 1:3; w = c == 1 ? (1.0, 0.0, 0.0) : (0.0, dot(h, dirs[c]), dot(φ, dirs[c])); e = zeros(Float32, 2nf, 6, 1); strains!(e, realTables(G.E), w, q, j, Val(2)); y = zeros(ComplexF64, nf)
            for (a, b, x) in PAIRS6; y .+= (a == b ? 1 : 2) * (K[a]' * Mc * K[b]) .* complex.(e[1:2:end, x, 1], e[2:2:end, x, 1]); end; worst = max(worst, relerr(y ./ (im .* B.ωc), recordSpectrum(S, 1, s, r, CHECK_M, c, B.ωc))); end
    end
    return worst
end
"Displacement (x, y, z) at p of the field X seen from its pole c: rebuilt in Cartesian axes, [frequency, axis]."
function cartesianDisplacement(X, c, weights, p, ir, ne, nθ)
    cc = dot(p, c); h = normalize(p .- cc .* c); φ = cross(c, h); Q = (p, cross(φ, p), φ); j, q = θstencil(atand(norm(p .- cc .* c), cc), X.dθ, nθ); nf = size(X.U, 1)
    e = zeros(ComplexF32, nf, 9); fields!(e, X.E, X.U, weights(h), q, j, ir, ne == 4 ? Val(4) : Val(2)); return [sum(e[k, 6+m] * Q[m][z] for m in 1:3) for k in 1:nf, z in 1:3]
end
"Cartesian strain at p from centred differences of the displacement f(point, radius index), radii r0 + δ, r0, r0 - δ."
function differencedStrain(f, p, r0, δ)
    a = normalize(cross(p, [0.3, -0.5, 0.8])); b = cross(p, a); α = δ / r0; turned(d, z) = cos(z * α) .* p .+ sin(z * α) .* d
    diffs = (f(p, 1) .- f(p, 3), f(turned(a, 1), 2) .- f(turned(a, -1), 2), f(turned(b, 1), 2) .- f(turned(b, -1), 2)); L = zeros(ComplexF64, size(diffs[1], 1), 3, 3)
    for (d, v) in zip(diffs, (p, a, b)), x in 1:3, y in 1:3, k in axes(L, 1); L[k, x, y] += (d[k, x] * v[y] + d[k, y] * v[x]) / 4δ; end
    return L
end
"-δc ε:ε' / iω of one scatterer with moduli m = (A, C, F, L, N), radial axis p."
function bornScatterer(m, x, z, p, ωc)
    H = I(3) .- p * p'; A, C, F, L, N = m; trh(v) = tr(H * v * H); rr(v) = dot(p, v * p)
    return -(A * trh(x) * trh(z) + C * rr(x) * rr(z) + F * (rr(x) * trh(z) + trh(x) * rr(z)) + 4L * sum((H * x * p) .* (H * z * p)) - 2N * (trh(x) * trh(z) - sum((H * x * H) .* (H * z * H)))) / (im * ωc)
end
function checkScatterers(sys, B0, TB; r0=RE - 1100.0, δ=3.0)
    ii = 20:12:length(B0.ωs); B = merge(B0, (ωs=B0.ωs[ii], ωc=B0.ωc[ii])); nf = length(ii); la, lo, depth = CHECK_S; s = unitv(la, lo); rad = [r0 + δ, r0, r0 - δ]; S = sourceTables(sys, B, rad, TB; depth); G = stationTables(sys, B, rad, TB); nS, eS = -north(s), cross(north(s), s)
    good = Float64[]; wrong = Float64[]; Mo = waveformModuli(sys.model, [r0], [1.0], B.ωs, B.ωc); C = vcat(Matrix{ComplexF64}(I, nf, nf), -im .* Matrix{ComplexF64}(I, nf, nf)); D = [parameterModuli(sys.model, r0, w) for w in B.ωs]
    for (Δ, az) in ((75.0, 37.0), (110.0, 60.0)), (d, off) in ((25.0, 30.0), (25.0, -30.0), (50.0, 20.0), (50.0, -20.0))
        r = away(la, lo, Δ, az); p = away(la, lo, d, az + off); dirs = (r, normalize(r .* dot(r, s) .- s), normalize(cross(s, r))); a = differencedStrain((q, ir) -> cartesianDisplacement(S, s, h -> turnMoment(CHECK_M, dot(h, nS), dot(h, eS)), q, ir, 4, length(B.θ)), p, r0, δ); nn = normalize(cross(s, p)); mirror = I(3) .- 2 .* nn * nn'
        for c in 1:3
            e = differencedStrain((q, ir) -> cartesianDisplacement(G, r, h -> c == 1 ? (1.0, 0.0, 0.0) : (0.0, dot(h, dirs[c]), dot(cross(r, h), dirs[c])), q, ir, 2, length(B.θ)), p, r0, δ); K = waveformKernel(S.E[:, :, 2:2, :], S.dθ, G.E[:, :, 2:2, :], G.dθ, Mo, [1], C, s, r, CHECK_M, c, reshape(p, 3, 1), [1.0], [1], 1)[:, 1, 1, :]
            for q in 2:3; y = complex.(K[q, 1:nf], K[q, nf+1:2nf])
                born(R) = [bornScatterer(D[k][q], a[k, :, :], R * e[k, :, :] * R, p, B.ωc[k]) for k in 1:nf]
                push!(good, relerr(y, born(I(3)))); push!(wrong, relerr(y, born(mirror))); end
        end
    end
    med(v) = sort(v)[(end+1)÷2]; return med(good), maximum(good), med(wrong)
end
function checkDelay(a, sys, TB)
    la, lo, depth = CHECK_S; k = delayKernel(; lat=la, lon=lo, depth, M=CHECK_M, distance=60.0, azimuth=37.0, comp="T", t1=1040.0, t2=1170.0, period=float(a.period), sys, TB); B = k.band
    rec(pt) = recordSpectrum(sourceTables(systemsOf(referenceModel(a.model; perturb=pt); h=float(a.h)), B, [RE], TB; depth), 1, k.s, k.r, CHECK_M, 3, B.ωc)
    println("   T, S wave at 60°: delay per unit perturbation, two perturbed Earths / kernel")
    for (n, q, l) in ((:vsv, 2, 6), (:vsh, 3, 6), (:vsv, 2, 9), (:vsh, 3, 9), (:ρ, 4, 2), (:q, 5, 2)); ε = n == :q ? 2e-4 : 5e-3; z1, z2 = LAYERS[l], LAYERS[l+1]; x = real(sum(k.weights .* (rec([(z1, z2, (; n => ε))]) .- rec([(z1, z2, (; n => -ε))])))) / 2ε; y = sum(k.K[q, l, :]); @printf("   %-4s %5.0f-%5.0f km  %10.3f / %10.3f   %.1f %%\n", n, z1, z2, x, y, 100abs(y / x - 1)); flush(stdout); end
end
function taskCheck(a)
    B = frequencyBand(float(a.period)); TB = angularTables(B.lmax, B.θ); t0 = time(); sys = systemsOf(referenceModel(a.model); h=float(a.h)); println("operators ready in $(round(time() - t0; digits=1)) s"); flush(stdout)
    @printf("1. reciprocity (4 paths, Z R T), worst difference: %.2e\n", checkReciprocity(sys, B, TB)); flush(stdout)
    @printf("2. scatterers off the plane (Vsv, Vsh, 8 positions, Z R T): median %.2e, worst %.2e; with the wrong sign of the SH / P-SV terms the median would be %.2f\n", checkScatterers(sys, B, TB)...); flush(stdout)
    println("3. kernels summed over the globe"); checkDelay(a, sys, TB); println("check finished in $(round(time() - t0; digits=0)) s")
end
