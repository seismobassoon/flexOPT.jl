# application/SensitivityKernels/tasks.jl   (Claude-authored): the three tasks of run.jl

const COMPONENT = Dict("Z" => 1, "R" => 2, "T" => 3)
referenceModel(name; kw...) = name == "prem" ? premModel(; vti=true, bulkQ=true, kw...) : name == "premiso" ? premModel(; bulkQ=true, kw...) : error("model=$name: use prem (anisotropic from 24.4 to 220 km) or premiso")
"Integration grids: finer above 660 km."
deepGrid(P, cells) = Blocks(1.5P / 50; cells=cells, numbering=1.5); shallowGrid(P, cells) = Blocks(0.8P / 50; cells=cells, numbering=1.5)

# ---------------------------------------------------------------- delay
"""
    delayKernel(; lat, lon, depth, M, distance, azimuth, comp, t1, t2, period, model, h, cells)

Cross-correlation delay (s, positive: late) of one window per unit dlnVp, dlnVsv, dlnVsh, dlnρ (speeds fixed) and d(1/Qμ), K[parameter, layer, block].
"""
function delayKernel(; lat, lon, depth, M, distance, azimuth, comp, t1, t2, period=50.0, model="prem", h=10.0, cells=Cells(5, 5, nothing), sys=systemsOf(referenceModel(model); h=h), TB=nothing)
    B = frequencyBand(period); TB === nothing && (TB = angularTables(B.lmax, B.θ)); rq, wq, lay = depthPoints(B.deep; cuts=[depth]); n = length(rq); rad = [rq; RE]; c = COMPONENT[comp]
    S = sourceTables(sys, B, rad, TB; depth); G = stationTables(sys, B, rad, TB); s = unitv(lat, lon); r = away(lat, lon, distance, azimuth); ts = collect(t1:2.0:t2); C = filteredWeights(ts, B)
    u = recordSpectrum(S, n + 1, s, r, M, c, B.ωc); w = delayWeights(C, u, ts); W = radialWeights(moduliTable(sys.model, rq, B.ωs, B.ωc), w, B.ωc); up = count(<=(6), lay); K = zeros(5, maximum(lay), 0); grid = nothing
    for (g, irs) in ((shallowGrid(period, cells), 1:up), (deepGrid(period, cells), up+1:n))
        P, A, b = pairPoints(g, s, r); k = blockKernel(S, G, W, s, r, M, c, P, A, b, g.n, irs); size(K, 3) == 0 && (K = zeros(5, maximum(lay), g.n); grid = g); for i in irs; K[:, lay[i], :] .+= wq[i] .* k[:, i, :]; end
    end
    return (K=K, grid=grid, weights=w, band=B, times=ts, trace=1000 .* waveform(C, u), sys=sys, TB=TB, s=s, r=r)
end
const DELAY_NAMES = ("dlnVp", "dlnVsv", "dlnVsh", "dlnrho", "d(1/Qmu)")
function taskDelay(a, out)
    P = (; lat=a.lat, lon=a.lon, depth=float(a.depth), M=Tuple(float.(a.M)), distance=float(a.distance), azimuth=float(a.azimuth), comp=string(a.comp), t1=float(a.t1), t2=float(a.t2), period=float(a.period), model=a.model, h=float(a.h), cells=Cells(a.cell, a.cell, nothing))
    t0 = time(); k = delayKernel(; P...); println("kernel computed in $(round(time() - t0; digits=1)) s")
    open(joinpath(out, "kernel.csv"), "w") do io; println(io, "block,lat,lon,layer,z1_km,z2_km,", join(DELAY_NAMES, ","))
        for b in axes(k.K, 3), l in axes(k.K, 2); @printf(io, "%d,%.3f,%.3f,%d,%.0f,%.0f", b, k.grid.lat[b], k.grid.lon[b], l, LAYERS[l], LAYERS[l+1]); for q in 1:5; @printf(io, ",%.6e", k.K[q, l, b]); end; println(io); end; end
    writedlm(joinpath(out, "trace.csv"), [["time_s" "displacement_m_for_M_in_1e18Nm"]; k.times k.trace], ',')
    println("delay (s) for a uniform perturbation of 1 % of each layer (1/Qμ: +0.001)"); @printf("%14s", "km"); foreach(n -> @printf("%11s", n), DELAY_NAMES); println()
    f = (0.01, 0.01, 0.01, 0.01, 0.001); for l in axes(k.K, 2); @printf("%6.0f - %5.0f", LAYERS[l], LAYERS[l+1]); for q in 1:5; @printf("%11.4f", f[q] * sum(k.K[q, l, :])); end; println(); end
    println("-> ", out); return k
end

# ---------------------------------------------------------------- waveforms
readTable(f) = ((a, h) = readdlm(f, ','; header=true); Dict(String(strip(h[k])) => a[:, k] for k in axes(a, 2)))
plain(x) = x isa Real && isinteger(x) ? Int(x) : x
"Gauss points of the blocks (lat/lon limits in the table): 10 × 10, and 40 × 40 when the centre is within 6° of the source or the station; nothing within `cut` degrees of them or of their antipodes."
function blockCloud(BL, s, r; n0=10, n1=40, cut=0.125)
    X = Vector{Float64}[]; A = Float64[]; b = Int[]; g = Dict(n => gaussLegendre(n) for n in (n0, n1)); ang(a, c) = atand(norm(cross(a, c)), dot(a, c))
    for k in eachindex(BL["lat_min"]); q(c) = Float64(BL[c][k]); la1, la2, lo1, lo2 = q("lat_min"), q("lat_max"), q("lon_min"), q("lon_max"); C = unitv((la1 + la2) / 2, (lo1 + lo2) / 2); x, w = g[min(ang(s, C), ang(r, C)) < 6 ? n1 : n0]; s0, s1 = sind(la1), sind(la2)
        for i in eachindex(x), j in eachindex(x); p = unitv(asind((s0 + s1) / 2 + (s1 - s0) / 2 * x[i]), (lo1 + lo2) / 2 + (lo2 - lo1) / 2 * x[j]); d = (ang(p, s), ang(p, r)); (minimum(d) < cut || maximum(d) > 180 - cut) && continue
            push!(X, p); push!(A, w[i] * w[j] * (s1 - s0) / 2 * deg2rad(lo2 - lo1) / 2); push!(b, k); end; end
    return reduce(hcat, X), A, b
end
"Derivatives of the filtered waveforms of all windows of event `e`; files described in the README."
function eventWaveforms(e, D, sys, B, TB, out; every=6.0, part=:all)
    e = plain(e); fg, fs = joinpath(out, "derivatives_$e.f32"), joinpath(out, "synthetics_$e.f32"); isfile(fg) && isfile(fs) && (println("event $e: already done"); return); t0 = time()
    i = findfirst(==(e), D.events["event"]); i === nothing && error("event $e not in events.csv"); q(c) = Float64(D.events[c][i]); depth = q("depth_km"); s = unitv(q("lat"), q("lon")); M = Tuple(q(c) / 1e18 for c in ("Mrr", "Mtt", "Mpp", "Mrt", "Mrp", "Mtp")); src = sinc2.(B.ωc ./ 2π .* q("half_duration_s"))
    rq, wq, lay = depthPoints(B.deep; cuts=[depth]); S = sourceTables(sys, B, rq, TB; depth, surfaceOnly=true, part); S0 = sourceTables(sys, B, [RE], TB; depth, part); G = stationTables(sys, B, rq, TB; surfaceOnly=true, part); Mo = waveformModuli(sys.model, rq, wq, B.ωs, B.ωc); tt = time() - t0
    js = findall(==(e), D.traces["event"]); io = open(fg * ".part", "w"); is = open(fs * ".part", "w"); ix = open(joinpath(out, "samples_$e.csv"), "w"); println(ix, "sample,trace,window,component,time_s"); CW = 1000 .* filteredWeights((0:2047) .* 2.0, B; source=src); ns = 0
    for j in js
        tr = D.traces["trace"][j]; r = unitv(Float64(D.traces["lat"][j]), Float64(D.traces["lon"][j])); ws = findall(==(tr), D.windows["trace"])
        for c in 1:3; write(is, Float32.(waveform(CW, recordSpectrum(S0, 1, s, r, M, c, B.ωc)))); end; isempty(ws) && continue
        comp = [COMPONENT[strip(String(D.windows["component"][f]))] for f in ws]; ts = [collect(Float64(D.windows["t1_s"][f]):every:Float64(D.windows["t2_s"][f])) for f in ws]; cs = sort(unique(comp))
        C = Tuple(1000 .* filteredWeights(reduce(vcat, ts[comp.==c]), B; source=src) for c in cs); P, A, b = blockCloud(D.blocks, s, r); K = waveformKernel(S.E, S.dθ, G.E, G.dθ, Mo, lay, C, s, r, M, Tuple(cs), P, A, b, length(D.blocks["lat_min"])); at = zeros(Int, 3)
        for (f, c) in enumerate(comp); n = length(ts[f]); write(io, K[findfirst(==(c), cs)][[3, 2, 4, 1], :, :, at[c]+1:at[c]+n]); at[c] += n; for t in ts[f]; ns += 1; println(ix, ns, ",", plain(tr), ",", plain(D.windows["window"][ws[f]]), ",", "ZRT"[c], ",", t); end; end
    end
    close(io); close(is); close(ix); mv(fg * ".part", fg; force=true); mv(fs * ".part", fs; force=true); @printf("event %s: depth %.1f km, %d traces, %d samples, tables %.0f s, total %.0f s\n", e, depth, length(js), ns, tt, time() - t0); flush(stdout)
end
function taskWaveforms(a, out)
    D = (; (k => readTable(joinpath(a.data, string(k) * ".csv")) for k in (:events, :traces, :windows, :blocks))...); B = frequencyBand(float(a.period)); TB = angularTables(B.lmax, B.θ); sys = systemsOf(referenceModel(a.model); h=float(a.h)); es = a.events == "all" ? D.events["event"] : a.events isa AbstractVector ? a.events : [a.events]
    for e in es; eventWaveforms(e, D, sys, B, TB, out; every=float(a.every), part=Symbol(a.part)); end; println("-> ", out)
end
