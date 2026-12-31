# dev/cmbSGT/inv/gradient.jl   (Claude, 31 Dec 2026; method of N. Fuji: for precursors δd is the precursor itself, the 1-D synthetic has none)
# g(x) = Σ_i w_i ∫ [J_i(x, t) * f_i(t)] δd_i(t) dt,  J: waveform partial of δlnVp (0.5-1 Hz), f_i: source wavelet from the PKIKP of trace i,
# δd_i: waveform 20 to 3.5 s before the PKIKP peak, over the square root of the PKIKP energy, w_i = 1/(rms² + median rms²).
# Left out: beyond 139° (PKPbc in the PKIKP window) and stations near a node of the PKIKP radiation (synthetic below 0.3 of an explosion of the same
# moment tensor norm): dividing by a tiny PKIKP would give a few traces all the weight (10 of 3091 boxes had 98 %, 31 Dec 2026).
# Grid: 0.1° (6 km) at four radii, up to 42° from the source and from the station. Second array: Σ_i (contribution of trace i)², the mean
# of g² when the traces do not agree with each other (random signs), so g / sqrt(it) is about N(0, 1) without coherent signal. diag(H) = Σ w_i ∫ (J_i * f_i)² dt on a 1° grid.
#   julia --project=. -t N dev/cmbSGT/inv/gradient.jl out=... chunk=0 nchunk=4        needs tables with set=fine
include(joinpath(@__DIR__, "..", "env.jl")); include(joinpath(@__DIR__, "..", "lib", "seismograms.jl")); include(joinpath(@__DIR__, "scatterKernels.jl"))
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
function correlate!(g, near, Sr, Si, Dr, Di, sp, iR, V, mod2)
    nk = size(Sr, 1); vr, vi = V
    Threads.@threads for ch in 1:8Threads.nthreads()
        for n in ch:8Threads.nthreads():length(near)
            p = near[n]; iS, m = sp[p]; q = iR[n]; m1, m2, m3, m4 = m
            for r in 1:size(g, 2)
                a = 0f0
                @inbounds @simd for k in 1:nk
                    x = m1 * Sr[k, 1, iS, r] + m2 * Sr[k, 2, iS, r] + m3 * Sr[k, 3, iS, r] + m4 * Sr[k, 4, iS, r]
                    y = m1 * Si[k, 1, iS, r] + m2 * Si[k, 2, iS, r] + m3 * Si[k, 3, iS, r] + m4 * Si[k, 4, iS, r]
                    c = Dr[k, q, r]; d = Di[k, q, r]
                    a += (x * c - y * d) * vr[k] - (x * d + y * c) * vi[k]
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
const NODE = parse(Float64, S_("node", "0.3"))
# nodes=FILE (event,lat,lon of station boxes, from checkWeights.py): boxes whose predicted scattering over PKIKP is above 3 times the median of their distance
const NB = haskey(opt, "nodes") ? [(string(r[1]), Float64(r[2]), Float64(r[3])) for r in eachrow(readdlm(opt["nodes"], ','))] : NTuple{3,Any}[]
nodal(ev_, la, lo) = any(b -> b[1] == ev_ && distAz(la, lo, b[2], b[3])[1] < deg2rad(0.8), NB)
idx(Δ) = clamp(round(Int, rad2deg(Δ) * 50) + 1, 1, nθ)
# noise=16.5: control, the data difference is the waveform 36.5 to 20 s before PKIKP (before any precursor) moved into the precursor window
const SHIFT = round(Int, 10 * parse(Float64, S_("noise", "0")))
function event!(e, js, S, D)
    t0 = time(); la, lo = geocentric(ev[e, 2]), Float64(ev[e, 3]); M = Tuple(Float64.(ev[e, 7:12]) ./ 1e18); rs = R - ev[e, 4]
    Sr, Si = split2(S); Dr, Di = D; g = zeros(Float32, length(fine), nr, 2); h = zeros(Float32, length(coarse), nr)
    src(G) = map(p -> (a = distAz(la, lo, p...); (idx(a[1]), Float32.(moment4(turned(M, a[2]))))), G); sf, sc = src(fine), src(coarse)
    tref = Float64.(col("tref")[js]); sh = Float64.(col("shift")[js]); τ = -40.0 .+ 0.1 .* (0:nt-1); τp = -20.0:0.5:-3.5
    X = [Float64.(waves[:, j]) for j in js]; Y = SHIFT == 0 ? X : [[n > SHIFT ? x[n-SHIFT] : 0.0 for n in eachindex(x)] for x in X]; rms = [sqrt(sum(abs2, x .* win.(τ .- s, -20.0, -3.5)) / 155) for (x, s) in zip(Y, sh)]; w = 1 ./ (rms .^ 2 .+ sort(rms)[(end+1)÷2]^2)
    kept = []                                                                     # test only: station and time factors of each trace
    used = 0; nM = sqrt(M[1]^2 + M[4]^2 + M[6]^2 + 2 * (M[2]^2 + M[3]^2 + M[5]^2)) / sqrt(3); Mx = (nM, 0.0, 0.0, nM, 0.0, nM)
    for (n, j) in enumerate(js)
        sla, slo = geocentric(col("stlat")[j]), Float64(col("stlon")[j]); Δ, az = distAz(la, lo, sla, slo); t = tref[n] .+ τ; U = zeros(ComplexF64, nk)
        Threads.@threads for i in 1:nk; U[i] = verticalFromForce(view(refs[i], :, :, e), rs, R, Δ, az, M; l1=round(Int, ωs[i] * 126), l2=10^6); end
        u = synthTime(U, amp, t, ωs, ωI); pk = abs.(u); c = findall(abs.(τ) .<= 6); tu = t[c[argmax(pk[c])]]; tx = tref[n] + sh[n]
        nodal(evid[e], Float64(col("stlat")[j]), slo) && continue
        V0 = zeros(ComplexF64, nk); NODE > 0 && Threads.@threads for i in 1:nk; V0[i] = verticalFromForce(view(refs[i], :, :, e), rs, R, Δ, az, Mx; l1=round(Int, ωs[i] * 126), l2=10^6); end
        NODE > 0 && maximum(pk[c]) < NODE * maximum(abs, synthTime(V0, amp, t[c], ωs, ωI)) && continue
        used += 1
        F = wavelet(X[n], t, tx, u, tu, ωs, ωI, rp)
        B = windowSpectrum(Y[n], t, -20.0, -3.5, tx, ωs, ωI, 1)
        if inject                                                                 # test: the precursor of one point scatterer at fine[p0], radius 2
            aR = idx(distAz(sla, slo, fine[p0]...)[1]); iS, m = sf[p0]
            Z = [-mod2[2] * sum(m[c] * complex(Sr[k, c, iS, 2], Si[k, c, iS, 2]) for c in 1:4) * complex(Dr[k, aR, 2], Di[k, aR, 2]) for k in 1:nk]
            y = synthTime(Z .* F, amp, t, ωs, ωI); B = windowSpectrum(y, t, -20.0, -3.5, tx, ωs, ωI, 1)
        end
        V = split2(ComplexF32.(amp .* F .* B .* w[n])); nf = near42(la, lo, sla, slo, fine); iR = angles(sla, slo, fine, nf)
        correlate!(g, nf, Sr, Si, Dr, Di, sf, iR, V, mod2)
        nc = near42(la, lo, sla, slo, coarse); E = ComplexF32[amp[k] * F[k] * cis(ωs[k] * (tx + s)) * exp(ωI * (tx + s)) * sqrt(win(s, -20.0, -3.5)) for k in 1:nk, s in τp]
        inject && (τq = -20.5:0.1:-3.0; Ew = ComplexF32[amp[k] * F[k] * cis(ωs[k] * (tx + s)) * exp(ωI * (tx + s)) * sqrt(win(s, -20.0, -3.5)) for k in 1:nk, s in τq]; push!(kept, (sla, slo, real.(Ew), imag.(Ew), Float32(0.1 * w[n]))))   # same tapered window and step as g
        diagH!(h, nc, Sr, Si, Dr, Di, sc, [idx(distAz(sla, slo, coarse[p]...)[1]) for p in nc], real.(E), imag.(E), mod2, Float32(0.5 * w[n]))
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
