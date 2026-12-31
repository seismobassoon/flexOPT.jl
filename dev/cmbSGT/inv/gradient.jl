# dev/cmbSGT/inv/gradient.jl   (Claude, 31 Dec 2026; method of N. Fuji: for precursors δd is the precursor itself, the 1-D synthetic has none)
# g(x) = Σ_i w_i ∫ [J_i(x, t) * f_i(t)] δd_i(t) dt,  J: waveform partial of δlnVp (0.5-1 Hz), f_i: source wavelet from the PKIKP of trace i,
# δd_i: waveform 20 to 7 s before the PKIKP peak (wb=-7; the maps of 31 Dec before 12:40 used -3.5, where the zero-phase filter of the data leaks 1-5 % of PKIKP), over the square root of the PKIKP energy, w_i = 1/(rms² + median rms²).
# Left out: beyond 139° (PKPbc in the PKIKP window) and stations near a node of the PKIKP radiation (synthetic below 0.3 of an explosion of the same
# moment tensor norm): dividing by a tiny PKIKP would give a few traces all the weight (10 of 3091 boxes had 98 %, 31 Dec 2026).
# Grid: 0.1° (6 km) at four radii, up to 42° from the source and from the station. Second array: Σ_i (contribution of trace i)², the mean
# of g² when the traces do not agree with each other (random signs), so g / sqrt(it) is about N(0, 1) without coherent signal. diag(H) = Σ w_i ∫ (J_i * f_i)² dt on a 1° grid.
# phase=PKIKP: the same with δd = observed - synthetic in the phase window (-3 to +8 s); synthetic = 1-D response * mean wavelet of similar stations of the
# event (aligned by correlation, their median delay kept), so the residual is relative to the neighbours. |delay| > 0.5 s left out (cycle skips).
# It holds everything along PKIKP (crust, mantle, inner core), not only the CMB region. swap=1: control, residuals exchanged between stations with their weight.
# coh=1 (idea of N. Fuji, 31 Dec 2026): each data trace times its phase coherence with the stations within 1.5° (phase stack without the trace itself, 2 s mean);
# weights from the raw traces; stations with fewer than 4 neighbours unchanged. Neighbours that agree are favoured by construction: only to be read against the control treated alike.
# ell=1 (asked by N. Fuji, 31 Dec 2026): ellipticity. PKIKP itself is absorbed by the alignment on its peak; the kernel is delayed at every point by the rest,
# leg from the source + leg to the station - PKIKP (ellipticity.jl, up to 0.3 s = 80 degrees of phase). ellin=1 with inject: the scatterer's precursor with that delay.
#   julia --project=. -t N dev/cmbSGT/inv/gradient.jl out=... chunk=0 nchunk=4        needs tables with set=fine
include(joinpath(@__DIR__, "..", "env.jl")); include(joinpath(@__DIR__, "..", "lib", "seismograms.jl")); include(joinpath(@__DIR__, "scatterKernels.jl")); include(joinpath(@__DIR__, "ellipticity.jl"))
using DelimitedFiles, Random
opt = Dict(split(a, "="; limit=2) for a in ARGS); S_(k, d) = get(opt, k, d); O = S_("out", "/gpfs/scratch/nobuaki/cmb_inv/2010pkp"); GR = joinpath(O, S_("gr", "gradient")); mkpath(GR)
const tlen = 2048.0; const ωI = log(1e4) / tlen; const R = 6371.0
ks = haskey(opt, "ks") ? parse.(Int, split(opt["ks"], ",")) : collect(1024:2:2048); ωs = 2π .* ks ./ tlen
ramp(f) = f < 0.5 ? 0.0 : f < 0.6 ? 0.5 - 0.5cospi((f - 0.5) / 0.1) : f <= 0.9 ? 1.0 : f < 1.0 ? 0.5 + 0.5cospi((f - 0.9) / 0.1) : 0.0
rp = ramp.(ks ./ tlen); amp = 2 .* rp .* (2 / tlen); radF = [3492.0, 3520, 3570, 3640]; nθ = 9001; nk = length(ks); nr = length(radF)
rd(T, f, dims...) = (A = Array{T}(undef, dims...); open(io -> read!(io, A), f); A); save(f, A) = (open(io -> write(io, A), f * ".part", "w"); mv(f * ".part", f; force=true))
ev, _ = readdlm(joinpath(O, "moment_tensors.csv"), ','; header=true); evid = string.(ev[:, 1]); nev = length(evid)
tr, hd = readdlm(joinpath(O, "data", "waves.csv"), ','; header=true); col(n) = tr[:, findfirst(==(n), vec(hd))]; names = string.(col("event")); names[Float64.(col("dist")).>139.0] .= "too far"; nt = 601; waves = rd(Float32, joinpath(O, "data", "waves.bin"), nt, size(tr, 1))
model = planet1D.getSet1Dmodel!(:PREM); mod2 = Float32[(q = findfirst(i -> model.bottomRadius[i] <= r <= model.topRadius[i], 1:model.nzone); 2 * real(elasticMaterials(model, q, r / R).A)) for r in radF]
grid(d) = (p = NTuple{2,Float64}[]; for la in -90+d/2:d:90; n = max(1, round(Int, 360 / d * cosd(la))); for j in 1:n; push!(p, (la, -180 + 360 * (j - 0.5) / n)); end; end; p)
fine, coarse = grid(0.1), grid(1.0)
split2(A) = (real.(A), imag.(A))

"One trace: g[point, radius, 1] += its gradient c, g[point, radius, 2] += c². V: data times amplitude, wavelet and weight."
function correlate!(g, near, Sr, Si, Dr, Di, sp, iR, V, mod2, iE)
    nk = size(Sr, 1); vr, vi = V
    Threads.@threads for ch in 1:8Threads.nthreads()
        for n in ch:8Threads.nthreads():length(near)
            p = near[n]; iS, m = sp[p]; q = iR[n]; e = iE[n]; m1, m2, m3, m4 = m
            for r in 1:size(g, 2)
                a = 0f0
                @inbounds @simd for k in 1:nk
                    x = m1 * Sr[k, 1, iS, r] + m2 * Sr[k, 2, iS, r] + m3 * Sr[k, 3, iS, r] + m4 * Sr[k, 4, iS, r]
                    y = m1 * Si[k, 1, iS, r] + m2 * Si[k, 2, iS, r] + m3 * Si[k, 3, iS, r] + m4 * Si[k, 4, iS, r]
                    c = Dr[k, q, r]; d = Di[k, q, r]
                    a += (x * c - y * d) * vr[k, e] - (x * d + y * c) * vi[k, e]
                end
                g[p, r, 1] -= mod2[r] * a; g[p, r, 2] += (mod2[r] * a)^2
            end
        end
    end
end
"diag H on the coarse grid: Σ_t (Re Σ_k J_k E[k, t])² dt"
function diagH!(h, near, Sr, Si, Dr, Di, sp, iR, Er, Ei, mod2, wdt)
    nk, nt = size(Er)
    Threads.@threads for n in eachindex(near)
        p = near[n]; iS, m = sp[p]; q = iR[n]; zr = zeros(Float32, nk); zi = zeros(Float32, nk)
        for r in 1:size(h, 2)
            @inbounds @simd for k in 1:nk
                x = m[1] * Sr[k, 1, iS, r] + m[2] * Sr[k, 2, iS, r] + m[3] * Sr[k, 3, iS, r] + m[4] * Sr[k, 4, iS, r]; y = m[1] * Si[k, 1, iS, r] + m[2] * Si[k, 2, iS, r] + m[3] * Si[k, 3, iS, r] + m[4] * Si[k, 4, iS, r]
                c = Dr[k, q, r]; d = Di[k, q, r]; zr[k] = x * c - y * d; zi[k] = x * d + y * c
            end
            s = 0f0; for t in 1:nt; a = 0f0; @inbounds @simd for k in 1:nk; a += zr[k] * Er[k, t] - zi[k] * Ei[k, t]; end; s += a * a; end
            h[p, r] += mod2[r]^2 * s * wdt
        end
    end
end
refs = [(n = joinpath(O, "ref", @sprintf("w%05d.bin", k)); L = filesize(n) ÷ (16 * 16 * nev); permutedims(rd(ComplexF64, n, nev, 16, L), (2, 3, 1))) for k in ks]
function near42(la, lo, sla, slo, G)
    c = collect(Iterators.partition(eachindex(G), cld(length(G), 8Threads.nthreads()))); o = Vector{Vector{Int}}(undef, length(c))
    Threads.@threads for i in eachindex(c); o[i] = [n for n in c[i] if distAz(la, lo, G[n]...)[1] < deg2rad(42) || distAz(sla, slo, G[n]...)[1] < deg2rad(42)]; end
    return reduce(vcat, o)
end
"grid point `x` degrees from the source towards the station nearest to 141 degrees"
function injectPoint(e, x)
    la, lo = geocentric(ev[e, 2]), Float64(ev[e, 3]); js = findall(==(evid[e]), names)[1:min(end, parse(Int, S_("maxtr", "100000")))]
    d = [distAz(la, lo, geocentric(col("stlat")[j]), Float64(col("stlon")[j])) for j in js]; az = d[argmin([abs(rad2deg(q[1]) - 141) for q in d])][2]
    c = asind(clamp(sind(la) * cosd(x) + cosd(la) * sind(x) * cos(az), -1, 1)); b = lo + atand(sin(az) * sind(x) * cosd(la), cosd(x) - sind(la) * sind(c))
    return argmin([distAz(c, b, p...)[1] for p in fine])
end
const inject = haskey(opt, "inject"); const p0 = inject ? injectPoint(findfirst(==(opt["event"]), evid), parse(Float64, opt["inject"])) : 1
angles(sla, slo, G, n) = (o = zeros(Int, length(n)); Threads.@threads for i in eachindex(n); o[i] = idx(distAz(sla, slo, G[n[i]]...)[1]); end; o)
const ELL = S_("ell", "0") == "1"; const ELLIN = S_("ellin", "0") == "1"; const ELLX = parse(Float64, S_("ellx", "1"));            # ellx: exaggeration, tests only
const EPK, EP, EK = ellipticityLeg(model, R, :pkikp), ellipticityLeg(model, 3520.0, :down), ellipticityLeg(model, 3520.0, :core)
# vmod=ak135: test of another 1-D model without a new basis: the kernel of PREM is delayed by the difference of ray times of the same combination of legs (needs ell=1)
const VMOD = S_("vmod", ""); const OTHER = VMOD == "" ? nothing : let m = planet1D.getSet1Dmodel!(Symbol(VMOD)), c = maximum(r for (r, s) in zip(m.topRadius, m.solid_or_fluid) if s == "F" && r > 3000)
    map((EPK, EP, EK), (ellipticityLeg(m, R, :pkikp), ellipticityLeg(m, c + 40, :down), ellipticityLeg(m, c + 40, :core))) do a, b
        k = findall(isfinite.(a.T .+ b.T)); [b.T[q] - a.T[q] for q in (k[argmin(abs.(k .- n))] for n in eachindex(a.T))]; end; end
modelTime(i, Δ) = OTHER === nothing ? 0.0 : OTHER[i][clamp(round(Int, rad2deg(Δ) * 10) + 1, 1, length(OTHER[i]))]
"delay (s) of source -> p -> station relative to PKIKP due to the ellipticity (and to the other model)"
function ellDelay(la, lo, sla, slo, p)
    a, b = distAz(la, lo, p...), distAz(sla, slo, p...); near, far = a[1] < b[1] ? (EP, EK) : (EK, EP)
    return ELLX * (ellipticityTime(near, la, a...) + ellipticityTime(far, sla, b...) - ellipticityTime(EPK, la, distAz(la, lo, sla, slo)...)) +
           modelTime(2, min(a[1], b[1])) + modelTime(3, max(a[1], b[1])) - modelTime(1, distAz(la, lo, sla, slo)[1])
end
const EST = -1.0:0.02:1.0                                                         # delays of the table of rotated data
ellIndex(la, lo, sla, slo, G, n) = (o = ones(Int, length(n)); ELL && Threads.@threads(for i in eachindex(n); o[i] = clamp(round(Int, (ellDelay(la, lo, sla, slo, G[n[i]]) + 1) * 50) + 1, 1, length(EST)); end); o)
const NODE = parse(Float64, S_("node", "0.3"))
# nodes=FILE (event,lat,lon of station boxes, from checkWeights.py): boxes whose predicted scattering over PKIKP is above 3 times the median of their distance
const NB = haskey(opt, "nodes") ? [(string(r[1]), Float64(r[2]), Float64(r[3])) for r in eachrow(readdlm(opt["nodes"], ','))] : NTuple{3,Any}[]
nodal(ev_, la, lo) = any(b -> b[1] == ev_ && distAz(la, lo, b[2], b[3])[1] < deg2rad(0.8), NB)
idx(Δ) = clamp(round(Int, rad2deg(Δ) * 50) + 1, 1, nθ)
# noise=16.5: control, the data difference is the waveform 36.5 to 20 s before PKIKP (before any precursor) moved into the precursor window
const SHIFT = round(Int, 10 * parse(Float64, S_("noise", "0")))
const COH = S_("coh", "0") == "1"
function coherent(Y, sh, st, τ)
    N = length(Y); Z = zeros(ComplexF64, length(τ), N)                              # unit phasors, time from the PKIKP peak of each trace
    Threads.@threads for n in 1:N
        X = windowSpectrum(Y[n], τ, -39.5, 19.5, 0.0, ωs, ωI, -1)
        for (i, a) in enumerate(τ); s = a + sh[n]; z = 0.0im; for k in 1:nk; z += amp[k] * X[k] * cis(ωs[k] * s); end; Z[i, n] = abs(z) > 0 ? z / abs(z) : 0; end
    end
    out = copy(Y); q = zeros(N)
    Threads.@threads for n in 1:N
        j = [m for m in 1:N if m != n && distAz(st[n]..., st[m]...)[1] < deg2rad(1.5)]; length(j) < 4 && (q[n] = NaN; continue)
        c0 = [real(conj(Z[i, n]) * sum(Z[i, m] for m in j)) / length(j) for i in eachindex(τ)]
        c = [(a = max(1, i - 10); b = min(length(c0), i + 10); max(0.0, sum(view(c0, a:b)) / (b - a + 1))) for i in eachindex(c0)]
        out[n] = [y * c[round(Int, clamp((a - sh[n] + 40) / 0.1 + 1, 1, length(τ)))] for (y, a) in zip(Y[n], τ)]
        i = findall(WA .<= τ .<= WB); q[n] = sum(c[i]) / length(i)
    end
    return out, q
end
const PH = S_("phase", "precursor"); const WA, WB = PH == "PKIKP" ? (-3.0, 8.0) : (-20.0, parse(Float64, S_("wb", "-7"))); const MAXDELAY = parse(Float64, S_("maxdelay", "0.5"))
"PKIKP of every trace minus the 1-D synthetic with the mean wavelet of its neighbours: (residual or nothing, wavelet, delay, residual/observed) per trace"
function residuals(US, X, tref, sh, da, τ)
    N = length(X); t(n) = tref[n] .+ τ; m6 = findall(abs.(τ) .<= 6); lags = -3:0.05:3; v = -3:0.1:6
    cut(n, d) = [(q = clamp((sh[n] + d + a + 40) / 0.1 + 1, 1, 600.99); i = floor(Int, q); X[n][i] + (q - i) * (X[n][i+1] - X[n][i])) for a in v]
    tu = zeros(N); W = zeros(ComplexF64, nk, N); C = [zeros(length(v), length(lags)) for _ in 1:N]; out = Vector{Any}(nothing, N)
    Threads.@threads for n in 1:N
        u = synthTime(view(US, :, n), amp, t(n), ωs, ωI); tu[n] = t(n)[m6[argmax(abs.(u[m6]))]]; W[:, n] = wavelet(X[n], t(n), tref[n] + sh[n], u, tu[n], ωs, ωI, rp)
        for (i, d) in enumerate(lags); c = cut(n, d); C[n][:, i] = c ./ norm(c); end
    end
    i0 = findfirst(==(0.0), lags)
    Threads.@threads for n in 1:N
        o = sort(filter(!=(n), 1:N); by=j -> abs(da[j][1] - da[n][1]) + 0.2abs(sin(da[j][2] - da[n][2]))); o = o[1:min(end, 60)]; b = C[n][:, i0]
        al = [(c = C[j]' * b; q = argmax(c); (j, lags[q], c[q])) for j in o]; good = filter(a -> a[3] > 0.7, al); good = good[1:min(end, 25)]; length(good) < 5 && continue
        D = [tref[j] + sh[j] + d - tu[j] for (j, d, _) in good]; Dm = sort(D)[(end+1)÷2]; F = sum(W[:, a[1]] .* cis.(ωs .* (d - Dm)) for (a, d) in zip(good, D)) ./ length(good)
        x = synthTime(windowSpectrum(X[n], t(n), -39.0, 59.0, t(n)[1] + 39.5, ωs, ωI, -1), amp, t(n), ωs, ωI); res = x .- synthTime(US[:, n] .* F, amp, t(n), ωs, ωI)
        a = win.(τ .- sh[n], WA, WB); out[n] = (res, F, tref[n] + sh[n] - tu[n] - Dm, norm(res .* a) / norm(x .* a))
    end
    return out
end
function event!(e, js, S, D)
    t0 = time(); la, lo = geocentric(ev[e, 2]), Float64(ev[e, 3]); M = Tuple(Float64.(ev[e, 7:12]) ./ 1e18); rs = R - ev[e, 4]
    Sr, Si = split2(S); Dr, Di = D; g = zeros(Float32, length(fine), nr, 2); h = zeros(Float32, length(coarse), nr)
    src(G) = map(p -> (a = distAz(la, lo, p...); (idx(a[1]), Float32.(moment4(turned(M, a[2]))))), G); sf, sc = src(fine), src(coarse)
    tref = Float64.(col("tref")[js]); sh = Float64.(col("shift")[js]); τ = -40.0 .+ 0.1 .* (0:nt-1); τp = WA:0.5:WB
    X = [Float64.(waves[:, j]) for j in js]; Y = SHIFT == 0 ? copy(X) : [[n > SHIFT ? x[n-SHIFT] : 0.0 for n in eachindex(x)] for x in X]; WL = Vector{Any}(nothing, length(js)); US = zeros(ComplexF64, nk, length(js)); da = [distAz(la, lo, geocentric(col("stlat")[j]), Float64(col("stlon")[j])) for j in js]
    Threads.@threads for q in CartesianIndices(US); i, n = Tuple(q); US[q] = verticalFromForce(view(refs[i], :, :, e), rs, R, da[n]..., M; l1=round(Int, ωs[i] * 126), l2=10^6); end
    ok = trues(length(js)); from = collect(eachindex(js))
    if PH == "PKIKP"
        Q = residuals(US, X, tref, sh, da, τ); ok = [q !== nothing && abs(q[3]) <= MAXDELAY for q in Q]; k = findall(ok); isempty(k) && (println("event $(evid[e]): no usable residual"); return)
        for n in k; Y[n], WL[n] = Q[n][1], Q[n][2]; end
        writedlm(joinpath(GR, "delay_$(evid[e]).csv"), [(q = Q[n]; q === nothing ? [col("stlat")[js[n]] col("stlon")[js[n]] NaN NaN] : [col("stlat")[js[n]] col("stlon")[js[n]] q[3] q[4]]) for n in eachindex(js)] |> x -> reduce(vcat, x), ',')
        med(x) = sort(x)[(end+1)÷2]; @printf("event %s: %d traces, %d with neighbours, %d within %.1f s; median |delay| %.2f s, median residual/observed %.2f\n", evid[e], length(js), count(q -> q !== nothing, Q), length(k), MAXDELAY, med([abs(Q[n][3]) for n in k]), med([Q[n][4] for n in k]))
        S_("swap", "0") == "1" && (from[k] = k[randperm(MersenneTwister(e), length(k))])       # the residual (time from its own PKIKP peak) and weight of another station
    end
    rms = [sqrt(sum(abs2, x .* win.(τ .- s, WA, WB)) / (10 * (WB - WA - 1))) for (x, s) in zip(Y, sh)]; w = 1 ./ (rms .^ 2 .+ sort(rms[ok])[(end+1)÷2]^2)
    if COH
        Y, qc = coherent(Y, sh, [(geocentric(col("stlat")[j]), Float64(col("stlon")[j])) for j in js], τ); fq = filter(isfinite, qc)
        @printf("event %s: %d of %d traces with 4 neighbours, mean coherence factor %.2f\n", evid[e], length(fq), length(qc), sum(fq) / max(1, length(fq)))
    end
    kept = []                                                                     # test only: station and time factors of each trace
    used = 0; nM = sqrt(M[1]^2 + M[4]^2 + M[6]^2 + 2 * (M[2]^2 + M[3]^2 + M[5]^2)) / sqrt(3); Mx = (nM, 0.0, 0.0, nM, 0.0, nM)
    for (n, j) in enumerate(js)
        sla, slo = geocentric(col("stlat")[j]), Float64(col("stlon")[j]); Δ, az = distAz(la, lo, sla, slo); t = tref[n] .+ τ; U = US[:, n]; ok[n] || continue
        u = synthTime(U, amp, t, ωs, ωI); pk = abs.(u); c = findall(abs.(τ) .<= 6); tu = t[c[argmax(pk[c])]]; tx = tref[n] + sh[n]
        nodal(evid[e], Float64(col("stlat")[j]), slo) && continue
        V0 = zeros(ComplexF64, nk); NODE > 0 && Threads.@threads for i in 1:nk; V0[i] = verticalFromForce(view(refs[i], :, :, e), rs, R, Δ, az, Mx; l1=round(Int, ωs[i] * 126), l2=10^6); end
        NODE > 0 && maximum(pk[c]) < NODE * maximum(abs, synthTime(V0, amp, t[c], ωs, ωI)) && continue
        used += 1
        F = WL[n] === nothing ? wavelet(X[n], t, tx, u, tu, ωs, ωI, rp) : WL[n]; q = from[n]
        B = windowSpectrum(Y[q], tx - sh[q] .+ τ, WA, WB, tx, ωs, ωI, 1)          # q = n except in the exchange control
        if inject                                                                 # test: the precursor of one point scatterer at fine[p0], radius 2
            aR = idx(distAz(sla, slo, fine[p0]...)[1]); iS, m = sf[p0]
            Z = [-mod2[2] * sum(m[c] * complex(Sr[k, c, iS, 2], Si[k, c, iS, 2]) for c in 1:4) * complex(Dr[k, aR, 2], Di[k, aR, 2]) for k in 1:nk]
            ELLIN && (dE = ellDelay(la, lo, sla, slo, fine[p0]); Z .*= cis.(-ωs .* dE); used < 4 && println("  delay of the scatterer: $(round(dE; digits=3)) s")); y = synthTime(Z .* F, amp, t, ωs, ωI); B = windowSpectrum(y, t, WA, WB, tx, ωs, ωI, 1)
        end
        V1 = amp .* F .* B .* w[q]; V = split2(ComplexF32.(ELL ? V1 .* cis.(-ωs .* EST') : reshape(V1, :, 1))); nf = near42(la, lo, sla, slo, fine); iR = angles(sla, slo, fine, nf)
        correlate!(g, nf, Sr, Si, Dr, Di, sf, iR, V, mod2, ellIndex(la, lo, sla, slo, fine, nf))
        nc = near42(la, lo, sla, slo, coarse); E = ComplexF32[amp[k] * F[k] * cis(ωs[k] * (tx + s)) * exp(ωI * (tx + s)) * sqrt(win(s, WA, WB)) for k in 1:nk, s in τp]
        inject && (τq = WA-0.5:0.1:WB+0.5; Ew = ComplexF32[amp[k] * F[k] * cis(ωs[k] * (tx + s)) * exp(ωI * (tx + s)) * sqrt(win(s, WA, WB)) for k in 1:nk, s in τq]; push!(kept, (sla, slo, real.(Ew), imag.(Ew), Float32(0.1 * w[q]))))   # same tapered window and step as g
        diagH!(h, nc, Sr, Si, Dr, Di, sc, [idx(distAz(sla, slo, coarse[p]...)[1]) for p in nc], real.(E), imag.(E), mod2, Float32(0.5 * w[q]))
        used == 1 && (println("  first trace $(time() - t0) s"); flush(stdout))
    end
    if inject
        q = argmax(g[:, 2, 1]); d = rad2deg(distAz(fine[p0]..., fine[q]...)[1]); @printf("TEST scatterer %s: largest g at %s, %.2f deg away; g there %.3e, g at the scatterer %.3e, rms of g %.1e\n", fine[p0], fine[q], d, g[q, 2, 1], g[p0, 2, 1], sqrt(sum(abs2, g[:, 2, 1]) / size(g, 1)))
        # same after division by sqrt(diag H) (nearest coarse point), and the largest |g| within 10 degrees of the scatterer
        nl = [max(1, round(Int, 360cosd(la))) for la in -89.5:1:89.5]; i0 = cumsum(vcat(0, nl))
        hc(p) = (b = clamp(floor(Int, p[1] + 90) + 1, 1, 180); h[i0[b]+clamp(floor(Int, (p[2] + 180) / 360 * nl[b]) + 1, 1, nl[b]), 2])
        hm = maximum(h[:, 2]); gn = [(v = hc(fine[i]); v > 1e-3hm ? g[i, 2, 1] / sqrt(v) : 0f0) for i in eachindex(fine)]; qn = argmax(gn)
        near = findall(p -> distAz(fine[p0]..., p...)[1] < deg2rad(10), fine); qa = near[argmax(g[near, 2, 1])]
        @printf("TEST g/sqrt(diag H): largest at %s, %.2f deg away, %.3e against %.3e at the scatterer; largest g within 10 deg: %.2f deg away\n", fine[qn], rad2deg(distAz(fine[p0]..., fine[qn]...)[1]), gn[qn], gn[p0], rad2deg(distAz(fine[p0]..., fine[qa]...)[1]))
        # diag H at the fine points themselves: g(p0) = diag H(p0) and |g| <= sqrt(diag H(p) diag H(p0)) must hold (Cauchy-Schwarz)
        cand = unique(vcat(p0, q, qn, qa, partialsortperm(gn, 1:4000; rev=true))); pts = fine[cand]; hx = zeros(Float32, length(cand), nr); sx = src(pts)
        for (a, b, Er, Ei, wdt) in kept
            nx = near42(la, lo, a, b, pts); diagH!(hx, nx, Sr, Si, Dr, Di, sx, [idx(distAz(a, b, pts[p]...)[1]) for p in nx], Er, Ei, mod2, wdt)
        end
        c = g[cand, 2, 1] ./ sqrt.(max.(hx[:, 2], 1f-30) .* hx[1, 2]); m = argmax(c)
        @printf("TEST exact diag H: g/diag H at the scatterer %.3f (1 expected); correlation at the scatterer %.3f, largest of %d points %.3f, %.2f deg away\n", g[p0, 2, 1] / hx[1, 2], c[1], length(c), c[m], rad2deg(distAz(fine[p0]..., pts[m]...)[1]))
        save(joinpath(GR, "test_g_$(evid[e]).bin"), g); return
    end
    save(joinpath(GR, "g_$(evid[e]).bin"), g); save(joinpath(GR, "h_$(evid[e]).bin"), h)
    @printf("event %s: %d of %d traces used, %.0f s, finite %s\n", evid[e], used, length(js), time() - t0, all(isfinite, g) && all(isfinite, h)); flush(stdout)
end
chunk, nchunk = parse(Int, S_("chunk", "0")), parse(Int, S_("nchunk", "1")); cnt(e) = count(==(evid[e]), names)
todo = sort([e for e in 1:nev if cnt(e) > 0]; by=cnt, rev=true)[1+chunk:nchunk:end]; D = split2(rd(ComplexF32, joinpath(O, "f_recv.bin"), nk, nθ, nr))
if chunk == 0; writedlm(joinpath(GR, "coarse.csv"), coarse, ','); save(joinpath(GR, "fine.bin"), Float32[p[i] for i in 1:2, p in fine]); end
haskey(opt, "event") && (todo = [findfirst(==(opt["event"]), evid)])
for e in todo
    !inject && isfile(joinpath(GR, "h_$(evid[e]).bin")) && continue
    js = findall(==(evid[e]), names); haskey(opt, "maxtr") && (js = js[1:min(end, parse(Int, opt["maxtr"]))]); event!(e, js, rd(ComplexF32, joinpath(O, "f_src_$(evid[e]).bin"), nk, 4, nθ, nr), D)
end
