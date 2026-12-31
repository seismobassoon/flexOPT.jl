# dev/cmbSGT/inv/buffer.jl   (Claude, 31 Dec 2026; two scales, idea and "go" of N. Fuji, 31 Dec 2026)
# Coarse 5° voxels in the whole Earth, ray theory, for the delays of the main phases: what the crust, the mantle and the inner core do to them must not be put at the CMB.
#   julia --project=. -t N dev/cmbSGT/inv/buffer.jl out=DIR years=DIR1,DIR2,...            first version: PKIKP only (other phases need their picks)
# Delay = PKIKP peak (0.5-1 Hz) - PREM - ellipticity. Unknowns, each with an a priori size: δlnVp of the voxels crossed (0.5 %; 1.5 % above 100 km; 0.5 % inner core; the liquid core is left out,
# taken as well mixed), one term per earthquake (3 s: origin, source duration), per station (0.4 s), per degree of distance (0.5 s: PKiKP inside the pulse). Errors 0.3 s.
# Least squares in data space, exact: also gives how much each voxel is constrained (1: fully, 0: not seen). Test: 20 % of the stations (whole 2° cells) are left out and predicted.
include(joinpath(@__DIR__, "..", "env.jl")); include(joinpath(@__DIR__, "scatterKernels.jl")); include(joinpath(@__DIR__, "ellipticity.jl")); using DelimitedFiles, Random, Statistics
opt = Dict(split(a, "="; limit=2) for a in ARGS); O = opt["out"]; mkpath(O); const R = 6371.0; BLAS.set_num_threads(Threads.nthreads())
model = planet1D.getSet1Dmodel!(:PREM); const ICB, CMB = 1221.5, 3480.0; const TOP = [collect(range(0, ICB; length=7))[2:end]; CMB; collect(range(CMB, 6271; length=29))[2:end]; R]; const NL = length(TOP)
const LAT = -90.0:5:85; const NLO = [max(1, round(Int, 72 * cosd(a + 2.5))) for a in LAT]; const I0 = cumsum([0; NLO]); const NC = I0[end]
cellOf(la, lo) = (b = clamp(floor(Int, (la + 90) / 5) + 1, 1, 36); I0[b] + clamp(floor(Int, mod(lo + 180, 360) / 360 * NLO[b]) + 1, 1, NLO[b]))
const B = sort(unique([collect(0.0:10:R); TOP; R; model.bottomRadius[1:model.nzone]])); const RM = (B[1:end-1] .+ B[2:end]) ./ 2; const W = diff(B)
const LY = [searchsortedfirst(TOP, x) for x in RM]
eta(x, iz) = (m = elasticMaterials(model, iz, x / R); x / sqrt(m.A / m.ρ)); const ZI = [findfirst(i -> model.bottomRadius[i] <= x <= model.topRadius[i], 1:model.nzone) for x in RM]; const BB = max.(B[1:end-1], 1e-3); const BT = B[2:end]
const EB = eta.(BB, ZI); const ET = eta.(BT, ZI); const PW = log.(ET ./ EB) ./ log.(BT ./ BB)                    # r / v = power of r in each layer: exact rays, no singularity at the turning point
"PKIKP of slowness p from radius rs: (layer index, angle, time) of every step, down then up"
function path(p, rs)
    s = NTuple{3,Float64}[]; ζ = 0.0; n = length(RM); half(j, e) = (acos(min(1.0, p / e)) / PW[j], sqrt(max(0.0, e^2 - p^2)) / PW[j])
    jt = n; while jt > 1 && EB[jt] > p; jt -= 1; end                                                              # layer of the turning point
    for (js, down) in ((n:-1:jt, true), (jt:n, false)), j in js
        e = down && rs < BT[j] ? (rs <= BB[j] ? 0.0 : EB[j] * (rs / BB[j])^PW[j]) : ET[j]; e == 0 && continue
        a, b = half(j, e), EB[j] > p ? half(j, EB[j]) : (0.0, 0.0); push!(s, (j, ζ + (a[1] - b[1]) / 2, a[2] - b[2])); ζ += a[1] - b[1]
    end
    return s, ζ
end
for p in (50.0, 90, 105, 110.5); q = path(p, R); println("ray p ", p, ": ", round(rad2deg(q[2]); digits=2), " deg, ", round(sum(x[3] for x in q[1]); digits=2), " s"); end
rows = []; for y in split(opt["years"], ",")
    ev, _ = readdlm(joinpath(y, "moment_tensors.csv"), ','; header=true); id = string.(ev[:, 1]); tr, hd = readdlm(joinpath(y, "data", "waves.csv"), ','; header=true); c(n) = tr[:, findfirst(==(n), vec(hd))]
    for n in 1:size(tr, 1); k = findfirst(==(string(c("event")[n])), id); k === nothing && continue; 119 <= c("dist")[n] <= 142 || continue
        push!(rows, (ev=id[k], sta=join(split(string(c("id")[n]), ".")[1:2], "."), la=geocentric(ev[k, 2]), lo=Float64(ev[k, 3]), z=Float64(ev[k, 4]), sl=geocentric(c("stlat")[n]), so=Float64(c("stlon")[n]), d=Float64(c("shift")[n]))); end
end
E = ellipticityLeg(model, R, :pkikp); d = [r.d - ellipticityTime(E, r.la, distAz(r.la, r.lo, r.sl, r.so)...) for r in rows]; med(x) = isempty(x) ? 0.0 : median(x)
for e in unique(r.ev for r in rows); i = findall(r -> r.ev == e, rows); d[i] .-= med(d[i]); end
ok = findall(x -> abs(x) < min(4.0, 5 * 1.48 * med(abs.(d))), d); println("$(length(rows)) traces, $(length(ok)) kept; delay after ellipticity and one term per earthquake: rms $(round(std(d[ok]); digits=2)) s"); rows, d = rows[ok], d[ok]; N = length(d)
evs = unique(r.ev for r in rows); sts = unique(r.sta for r in rows); nv = NL * NC; np = nv + length(evs) + length(sts) + 30; G = zeros(Float32, np, N); ie = Dict(e => i for (i, e) in enumerate(evs)); is = Dict(e => i for (i, e) in enumerate(sts))
Threads.@threads for n in 1:N
    r = rows[n]; Δ, az = distAz(r.la, r.lo, r.sl, r.so); a, b = 0.01, ET[findlast(<(ICB), RM)] * 0.99999                 # distance decreases with p in the inner core
    for _ in 1:40; m = (a + b) / 2; path(m, R - r.z)[2] > Δ ? (a = m) : (b = m); end
    s, ζ = path((a + b) / 2, R - r.z); abs(ζ - Δ) > deg2rad(1.5) && (d[n] = NaN; continue)
    for (j, z, dt) in s; l = LY[Int(j)]; l == 7 && continue; x = rad2deg(z); la = asind(clamp(sind(r.la) * cosd(x) + cosd(r.la) * sind(x) * cos(az), -1, 1)); lo = r.lo + atand(sin(az) * sind(x) * cosd(r.la), cosd(x) - sind(r.la) * sind(la)); G[(l-1)*NC+cellOf(la, lo), n] -= dt; end
    G[nv+ie[r.ev], n] = 1; G[nv+length(evs)+is[r.sta], n] = 1; G[nv+length(evs)+length(sts)+clamp(floor(Int, rad2deg(Δ)) - 114, 1, 30), n] = 1
end
g = findall(isfinite, d); println("$(N - length(g)) traces without an inner core ray (close to 120 deg)"); G = G[:, g]; d = d[g]; rows = rows[g]; N = length(d)
σ = [fill(0.005f0, 6 * NC); zeros(Float32, NC); fill(0.005f0, (NL - 8) * NC); fill(0.015f0, NC); fill(3f0, length(evs)); fill(0.4f0, length(sts)); fill(0.5f0, 30)]; A = G .* σ; σd = 0.3
solve(tr, A=A, σd=σd) = (S = Symmetric(Float64.(A[:, tr]' * A[:, tr]) + σd^2 * I); C = cholesky(S); (C, A[:, tr] * (C \ d[tr])))
cell2(r) = (floor(Int, r.sl / 2), floor(Int, r.so / 2)); cs = shuffle(MersenneTwister(1), unique(cell2.(rows))); fold = Dict(c => 1 + i % 5 for (i, c) in enumerate(cs)); fo = [fold[cell2(r)] for r in rows]
v(x) = round(100 * (1 - sum(abs2, x) / sum(abs2, d)); digits=1)
"delays of the stations left out, predicted with the voxel layers ls only"
function predict(ls, σd)
    A1 = copy(A); for l in 1:NL; l in ls || (A1[(l-1)*NC+1:l*NC, :] .= 0); end; P = zeros(N)
    for k in 1:5; te, tr = findall(==(k), fo), findall(!=(k), fo); P[te] = A1[:, te]' * solve(tr, A1, σd)[2]; end; return P
end
h = [count(x -> a <= x < a + 0.4, d) for a in -4.2:0.4:3.8]; println("histogram of the delays, bins of 0.4 s centred on -4.0:0.4:4.0 s: ", join(h, " "))
for sd in (0.3, 0.6, 1.0), (nm, ls) in (("none", 1:0), ("top 100 km", NL:NL), ("top 100 km + inner core", [1:6; NL]), ("top 100 km + mantle", 8:NL), ("all", 1:NL))
    P = predict(ls, sd); println("TEST stations left out, error $sd s, voxels: $nm: explained $(v(d .- P)) %, rms left $(round(sqrt(mean(abs2, d .- P)); digits=2)) s, median abs $(round(med(abs.(d .- P)); digits=2)) s"); flush(stdout); end
C, m = solve(1:N); println("all traces: explained $(v(d .- A' * m)) %"); seen = findall(i -> any(!=(0), view(G, i, :)), 1:nv); red = zeros(nv); Y = C.L \ Float64.(A[seen, :]'); red[seen] = vec(sum(abs2, Y; dims=1))
for (nm, ls) in (("inner core", 1:6), ("lowest 600 km of the mantle", 8:13), ("rest of the mantle", 14:NL-1), ("top 100 km", NL:NL)); i = reduce(vcat, [((l-1)*NC+1):(l*NC) for l in ls]); j = filter(x -> red[x] > 0.3, i)
    println("$nm: $(length(i)) voxels, $(count(>(0), red[i])) crossed, $(length(j)) constrained above 30 %; rms of δlnVp there $(round(100 * sqrt(sum(abs2, (σ .* m)[j]) / max(1, length(j))); digits=2)) %"); end
c = Tuple{Float64,Float64}[]; for (b, a) in enumerate(LAT), k in 1:NLO[b]; push!(c, (a + 2.5, -180 + 360 * (k - 0.5) / NLO[b])); end
writedlm(joinpath(O, "buffer.csv"), [[repeat(TOP; inner=NC) repeat(first.(c), NL) repeat(last.(c), NL)] (σ .* m)[1:nv] red], ','); writedlm(joinpath(O, "stations.csv"), [sts (σ .* m)[nv+length(evs)+1:nv+length(evs)+length(sts)]], ',')
