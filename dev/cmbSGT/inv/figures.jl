# dev/cmbSGT/inv/figures.jl   (Claude, 31 Dec 2026; figures asked by N. Fuji, 31 Dec 2026)
# Waveform kernel of δlnVp, J(x, t) = -2(λ+2μ) tr ε^S * tr ε^R, 0.5-1 Hz, for one event:
#   section.bin [r, x, time]   vertical section along the great circle, snapshots around PKIKP
#   plan.bin    [x, y, time]   at one radius near the CMB (x along the path, y across, degrees)
#   grad_*.bin                 a known point scatterer seen by the real stations: its precursor δd, J at two points, g = Σ ∫ J δd dt
#   Hpatch.bin                 H = Σ ∫ J Jᵀ dt of a line of points
# julia --project=. -t N dev/cmbSGT/inv/figures.jl out=... event=... dist=142 [ks=...]
include(joinpath(@__DIR__, "..", "env.jl")); include(joinpath(@__DIR__, "..", "lib", "seismograms.jl")); include(joinpath(@__DIR__, "scatterKernels.jl"))
using DelimitedFiles
opt = Dict(split(a, "="; limit=2) for a in ARGS); S_(k, d) = get(opt, k, d)
O = S_("out", "/gpfs/scratch/nobuaki/cmb_inv/2010pkp"); G = joinpath(O, S_("sub", "howto")); mkpath(G); basis = "/gpfs/scratch/nobuaki/cmb_sgt/basis1Hz/freq"
const tlen = 2048.0; const ωI = log(1e4) / tlen; const R = 6371.0; const dθ = 0.04
ks = haskey(opt, "ks") ? parse.(Int, split(opt["ks"], ",")) : collect(1024:2:2048); f = ks ./ tlen
ramp(f) = f < 0.5 ? 0.0 : f < 0.6 ? 0.5 - 0.5cospi((f - 0.5) / 0.1) : f <= 0.9 ? 1.0 : f < 1.0 ? 0.5 + 0.5cospi((f - 0.9) / 0.1) : 0.0
amp = 2 .* ramp.(f) .* (2 / tlen)
save(n, A) = open(io -> write(io, Float32.(A)), joinpath(G, n * ".bin"), "w")
ev, _ = readdlm(joinpath(O, "moment_tensors.csv"), ','; header=true); e = findfirst(==(S_("event", "20100524T161829")), string.(ev[:, 1])); nev = size(ev, 1); depth = Float64(ev[e, 4])
M = Tuple(Float64.(ev[e, 7:12]) ./ 1e18); la, lo = geocentric(ev[e, 2]), Float64(ev[e, 3])
tr, hd = readdlm(joinpath(O, "data", "waves.csv"), ','; header=true); col(n) = tr[:, findfirst(==(n), vec(hd))]; js = findall(==(string(ev[e, 1])), string.(col("event")))
st = [(geocentric(col("stlat")[j]), Float64(col("stlon")[j]), Float64(col("tref")[j])) for j in js]; da = [distAz(la, lo, s[1], s[2]) for s in st]
cand = findall(d -> abs(rad2deg(d[1]) - parse(Float64, S_("dist", "141"))) < 1.5, da); jm = cand[argmax(Float64.(col("snr")[js[cand]]))]; Δ, az = da[jm]; Δd = rad2deg(Δ); println("event $(ev[e, 1]), station at $(Δd) deg, $(length(st)) stations")
z = load(joinpath(basis, @sprintf("w%05d.jld2", ks[1]))); r_km = z["r_km"]; dg = z["depth_km"]; iz = argmin(abs.(dg .- depth)); ir = collect(1:2:length(r_km)); rs = r_km[ir]
model = planet1D.getSet1Dmodel!(:PREM); mod2 = [(q = findfirst(i -> model.bottomRadius[i] <= r <= model.topRadius[i], 1:model.nzone); 2 * real(elasticMaterials(model, q, r / R).A)) for r in rs]
ref(k) = (n = joinpath(O, "ref", @sprintf("w%05d.bin", k)); L = filesize(n) ÷ (16 * 16 * nev); A = Array{ComplexF64}(undef, nev, 16, L); open(io -> read!(io, A), n); A[e, :, :])
refs = [ref(k) for k in ks]
"time of the synthetic PKIKP power peak at distance Δ"
function peak(Δ, az, t0)
    uz = [verticalFromForce(refs[i], R - depth, R, Δ, az, M; l1=round(Int, 2π * f[i] * 126), l2=10^6) for i in eachindex(ks)]
    t = t0 .+ (-12:0.1:12); v = [abs(sum(amp .* uz .* cis.(2π .* f .* s))) * exp(ωI * s) for s in t]; m = argmax(v); return t[m], v[m]
end
tp = peak(Δ, az, st[jm][3])[1]; println("PKIKP at $(tp) s, TauP $(st[jm][3])")
tsnap = [-16.0, -12, -8, -4, 0, 4]; xs = collect(-15.0:0.08:Δd+15); ip = argmin(abs.(rs .- 3520.0)); xp = vcat(collect(-6.0:0.15:42.0), collect(Δd-42:0.15:Δd+6)); yp = collect(-15.0:0.15:15.0)
"point at x degrees along and y across the great circle -> latitude, longitude"
function along(x, y)
    a = localBasis(deg2rad(90 - la), deg2rad(lo)); s = a[:, 1]; d = cos(az) .* (-a[:, 2]) .+ sin(az) .* a[:, 3]; n = cross(s, d)
    v = cosd(y) .* (cosd(x) .* s .+ sind(x) .* d) .+ sind(y) .* n; return asind(v[3]), atand(v[2], v[1])
end
station = (st[jm][1], st[jm][2])
geom(x, y; s=station) = (p = along(x, y); a = distAz(la, lo, p...); c = distAz(s[1], s[2], p...); (rad2deg(a[1]), moment4(turned(M, a[2])), rad2deg(c[1])))
@inline function cub(D, i, q, k...)                                               # cubic interpolation in θ
    x = q / dθ; j = clamp(floor(Int, x), 1, size(D, 2) - 3); s = x - j
    return -s*(s-1)*(s-2)/6 * D[i, j, k...] + (s+1)*(s-1)*(s-2)/2 * D[i, j+1, k...] - (s+1)*s*(s-2)/2 * D[i, j+2, k...] + (s+1)*s*(s-1)/6 * D[i, j+3, k...]
end
prod(S, D, i, g) = (g[2][1] * cub(S, i, g[1], 1, 1) + g[2][2] * cub(S, i, g[1], 2, 1) + g[2][3] * cub(S, i, g[1], 3, 1) + g[2][4] * cub(S, i, g[1], 4, 1)) * cub(D, i, g[3])
gs = [geom(x, 0.0) for x in xs]; gp = [geom(x, y) for x in xp, y in yp]
# a point scatterer below the station, near the precursor caustic, and a patch around it
xq = parse(Float64, S_("xq", string(Δd - 12))); yq = 3.0; pa = collect(-2.5:0.1:2.5); Tg = collect(-20.0:0.1:-3.5); npa = length(pa)
use = findall(j -> 125 < rad2deg(da[j][1]) < 143, eachindex(da)); use = use[1:max(1, length(use) ÷ 150):end]; pks = [peak(da[j]..., st[j][3]) for j in use]; tps = first.(pks)
gq = [geom(xq + x, yq + y; s=(st[j][1], st[j][2])) for x in pa, y in pa, j in use]
L2(k) = ceil(Int, 2π * k / tlen * 4480 / 12.6 * 1.15) + 80; X = legendreX(L2(ks[end]), collect(0.0:dθ:180.0))
nk = length(ks); sec = zeros(length(rs), length(xs), 6); plan = zeros(length(xp), length(yp), 6); Hq = zeros(ComplexF32, npa * npa, length(use), nk); lk = ReentrantLock(); t0 = time()
waves = (n = size(tr, 1); A = Array{Float32}(undef, 601, n); open(io -> read!(io, A), joinpath(O, "data", "waves.bin")); A)
ωs = 2π .* f; rp = ramp.(f); τ = -40.0 .+ 0.1 .* (0:600)
function synthetic(j); d, a = da[j]; U = [verticalFromForce(refs[i], R - depth, R, d, a, M; l1=round(Int, ωs[i] * 126), l2=10^6) for i in 1:nk]; t = st[j][3] .+ τ; u = synthTime(U, amp, t, ωs, ωI); c = findall(abs.(τ) .<= 6); return U, u, t, t[c[argmax(abs.(u[c]))]]; end
shift = Float64.(col("shift")[js]); Uj, uj, tj, tuj = synthetic(jm); xj = Float64.(waves[:, js[jm]]); txj = st[jm][3] + shift[jm]; Fj = wavelet(xj, tj, txj, uj, tuj, ωs, ωI, rp)
# mean wavelet of similar stations (without this one): observed traces aligned by correlation, then their median delay kept
near_ = filter(!=(jm), sort(eachindex(da); by=j -> abs(da[j][1] - Δ) + 0.2abs(sin(da[j][2] - az)))); near_ = near_[1:min(end, 60)]
cut(j, d) = (x = waves[:, js[j]]; c = shift[j] + d; [(q = clamp((c + v + 40) / 0.1 + 1, 1, 600.99); i = floor(Int, q); x[i] + (q - i) * (x[i+1] - x[i])) for v in -3:0.1:6])
aligned = map(near_) do j
    b = cut(jm, 0.0); cc = [(a = cut(j, d); dot(a, b) / (norm(a) * norm(b))) for d in -3:0.05:3]; m = argmax(cc); (j, (-3:0.05:3)[m], cc[m])
end
good = filter(a -> a[3] > parse(Float64, S_("cc", "0.7")), aligned); good = good[1:min(end, 25)]; println("mean wavelet: $(length(good)) of $(length(near_)) neighbours with correlation > $(S_("cc", "0.7"))"); length(good) >= 5 || error("too few similar stations")
Fs = map(good) do (j, d, _); U, u, t, tu = synthetic(j); (wavelet(Float64.(waves[:, js[j]]), t, st[j][3] + shift[j], u, tu, ωs, ωI, rp), st[j][3] + shift[j] + d - tu); end
Dm = sort(last.(Fs))[(end+1)÷2]; Fm = sum(F .* cis.(ωs .* (D - Dm)) for (F, D) in Fs) ./ length(Fs); println("delay of this station against its neighbours: $(round(txj - tuj - Dm; digits=2)) s")
filt(x) = (X = windowSpectrum(x, tj, -39.0, 59.0, tj[1] + 39.5, ωs, ωI, -1); synthTime(X, amp, tj, ωs, ωI)); xb = filt(xj); syn = synthTime(Uj .* Fm, amp, tj, ωs, ωI); res = xb .- syn
Bp = windowSpectrum(xj, tj, -20.0, -3.5, txj, ωs, ωI, 1) .* Fj .* amp; Br = windowSpectrum(res, tj, -3.0, 8.0, txj, ωs, ωI, 1) .* Fm .* amp; gsec = zeros(length(rs), length(xs), 2)
save("trace", hcat(tj .- txj, xb, syn, res)); println("one trace: residual/observed in the phase window ", norm(res .* win.(tj .- txj, -3.0, 8.0)) / norm(xb .* win.(tj .- txj, -3.0, 8.0)))
function one!(sec, plan, Hq, i)
    x = load(joinpath(basis, @sprintf("w%05d.jld2", ks[i]))); l2 = L2(ks[i])
    D, S = dilatationFromBasis(x["Q"], x["C"], x["rsgt"], ir, r_km, R, [iz], [dg[iz]], X, round(Int, 0.93l2), l2)
    ph = [amp[i] * cis(2π * mod(f[i] * (tp + t), 1.0)) * exp(ωI * (tp + t)) for t in tsnap]
    gg = zeros(size(gsec)); a = zeros(size(sec)); b = zeros(size(plan))
    for ix in eachindex(xs), j in eachindex(rs); v = -mod2[j] * prod(S, D, j, gs[ix]); for q in 1:6; a[j, ix, q] = real(v * ph[q]); end; gg[j, ix, 1] = real(v * Bp[i]); gg[j, ix, 2] = real(v * Br[i]); end
    for c in CartesianIndices(gp); v = -mod2[ip] * prod(S, D, ip, gp[c]); for q in 1:6; b[c, q] = real(v * ph[q]); end; end
    for j in eachindex(use), c in 1:npa*npa; Hq[c, j, i] = -mod2[ip] * prod(S, D, ip, gq[(j-1)*npa*npa+c]) * amp[i]; end
    lock(lk) do; gsec .+= gg; sec .+= a; plan .+= b; end
end
Threads.@threads :greedy for i in 1:nk; one!(sec, plan, Hq, i); end
println("fields: $(time() - t0) s"); save("section", sec); save("plan", plan); save("gsec", gsec)
c0 = (npa * npa + 1) ÷ 2; cfar = c0 + 12; nt = length(Tg); order = sortperm([abs(rad2deg(da[j][1]) - 140) for j in use]); nst = length(use)
J = zeros(Float32, npa * npa, nt, nst)
Threads.@threads for j in 1:nst; for (q, t) in enumerate(Tg), k in 1:nk; w = ComplexF32(cis(2π * mod(f[k] * (tps[j] + t), 1.0)) * exp(ωI * (tps[j] + t))); @views J[:, q, j] .+= real.(Hq[:, j, k] .* w); end; end
tw = [sqrt(win(t, -20.0, -3.5)) for t in Tg]; for j in 1:nst; J[:, :, j] .*= Float32.(tw' ./ last(pks[j])); end      # over the PKIKP amplitude of the station, as the data
g(set) = sum(view(J, :, :, j) * view(J, c0, :, j) for j in set)
save("grad_1", reshape(g(order[1:1]), npa, npa)); save("grad_10", reshape(g(order[1:min(10, end)]), npa, npa)); save("grad_all", reshape(g(order), npa, npa))
save("grad_traces", hcat(J[c0, :, order[1]], J[cfar, :, order[1]]))
line = [(((npa + 1) ÷ 2) - 1) * npa + i for i in 1:npa]; save("Hpatch", sum(J[line, :, j] * J[line, :, j]' for j in 1:nst)); save("Hpatch1", J[line, :, order[1]] * J[line, :, order[1]]')
writedlm(joinpath(G, "info.csv"), [Δd tp length(rs) length(xs) length(xp) length(yp) npa nt nst rad2deg(da[use[order[1]]][1]) xq yq rs[ip]], ',')
for (n, v) in (("rs", rs), ("xs", xs), ("xp", xp), ("yp", yp), ("pa", pa), ("Tg", Tg)); save(n, v); end
println("done in $(time() - t0) s, finite $(all(isfinite, sec) && all(isfinite, J))")
