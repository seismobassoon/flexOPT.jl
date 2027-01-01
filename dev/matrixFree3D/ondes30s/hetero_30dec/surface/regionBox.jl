# SH box over a path of the region, sphere or ellipsoid (off by default), elastic or with Q, PREM without ocean or with its 3 km ocean.   regionBox.jl name
# ENV ELL=1 ellipsoid; PATHLL="lat,lon,azimuth" of the source end (geocentric); NZ = intervals between surface and CMB (275: 14 km); DIST = length (deg); THIN=1: 7 planes, periodic in y (plane waves in y); Q=1; OCEAN=1; PML, ZRATE, PAD, HALF, TMAX, TP
include("layers.jl"); include("layerMarch.jl"); using Metal, Serialization; include("ellip.jl"); env(k, d) = parse(Float64, get(ENV, k, string(d))); on(k) = get(ENV, k, "0") == "1"; const KAM = Metal.MetalBackend()
ref = deserialize(joinpath(@__DIR__, "outputs", "sphereCMBQ_ext.jls")); prof = ref.prof; ELL, THIN, OCEAN, QON = on("ELL"), on("THIN"), on("OCEAN"), on("Q"); plat, plon, paz = parse.(Float64, split(get(ENV, "PATHLL", "0,140,90"), ",")); N = Int(env("NZ", 275)); D = env("DIST", 20)
rS = OCEAN ? 6368.0 : 6371.0; rC = ref.bottom[1]; p2at(x, y) = ELL ? P2(onPath(plat, plon, paz, x, y)[1]) : 0.0; padD, halfD = env("PAD", 700) / 111.2, THIN ? 0.0 : env("HALF", 700) / 111.2; mid = sum(extrema(p2at(x, y) for x in range(-padD, D + padD, 101), y in range(-halfD, halfD, 21))) / 2; rs(r0, p) = ELL ? rEll(r0, p) : r0; R = rs(rS, mid); h = -R * log(rs(rC, mid) / R) / N; nz = N + 1; z(k) = (k - nz) * h     # box centred between the extreme radii it contains
zoneAt(r0) = last([a for a in 1:length(ref.top) if ref.bottom[a] <= r0 + 1e-6]); const TPq = [prof[41*(a-1)+1:41a] for a in 1:length(ref.top)]
function mat0(r0, r)                                                 # material of PREM radius r0 at the true radius r, flattened; lambda = 0 (SH)
    q = TPq[zoneAt(r0)]; x = (r0 - q[1].r) / (q[end].r - q[1].r) * 40; c = clamp(round(Int, x), 1, 39); d = x - c; e = r / R; f(s) = getfield(q[c], s) * d * (d - 1) / 2 + getfield(q[c+1], s) * (1 - d^2) + getfield(q[c+2], s) * d * (d + 1) / 2
    (f(:rho) * e^5, LAM * f(:lam) * e^3, f(:mu) * e^3), q[20].iq
end
const LAM = env("LAM", 0); at(z, p) = (r = R * exp(z / R); mat0(clamp(ELL ? r0Of(r, p) : r, rC + 1e-6, rS), r)); v0 = maximum(sqrt((m[2] + 2m[3]) / m[1]) for m in (at(z(k), mid)[1] for k in 1:nz)); dt = 0.3h / v0; rho0 = 3.3; sc = (1 / rho0, dt^2 / h^2 / rho0, dt^2 / h^2 / rho0)
rx = QON ? relaxFit(dt; band=(env("BAND", 25), 10env("BAND", 25)), Tc=env("TC", 40)) : nothing; vis(z, p) = (a = at(z, p); QON ? visco(a[1], a[2], rx) : (a[1], 0.0))
deg = π / 180 * R; pad, half = env("PAD", 700), env("HALF", 700); npml = round(Int, env("PML", 600) / h); zr = env("ZRATE", 0.8); nx = ceil(Int, (D * deg + 2pad) / h); ny = THIN ? 7 : 2ceil(Int, half / h) + 1; ix = ceil(Int, pad / h); iy = (ny + 1) ÷ 2
pm = [p2at((i - ix) * h / deg, THIN ? 0.0 : (j - iy) * h / deg) for i in 1:nx, j in 1:ny]; lo, hi = extrema(pm); np = hi - lo < 1e-9 ? 1 : 81; tab = np == 1 ? [lo] : collect(range(lo, hi, np)); fr = np == 1 ? zeros(nx, ny) : (pm .- lo) ./ (hi - lo) .* (np - 1)
"column table -> nx x ny"
spread(v) = np == 1 ? fill(v[1], nx, ny) : [(i = clamp(floor(Int, f), 0, np - 2); v[i+1] + (f - i) * (v[i+2] - v[i+1])) for f in fr]
zOf(r0, p) = R * log(rs(r0, p) / R); discs = [t for t in ref.top if t < rS - 0.1]; hot = Set([1, nz - 1]); for p in tab, d in discs; push!(hot, clamp(floor(Int, zOf(d, p) / h) + nz, 1, nz - 1)); end
sTop, sBot = [1 + zOf(rS, p) / h for p in tab], [1 - (zOf(rC, p) - z(1)) / h for p in tab]
columns = map(tab) do p
    nd = [vis(z(k), p) for k in 1:nz]; gp = Dict(map(collect(hot)) do k
        b = k == 1 ? zOf(rC, p) : z(k); t = k == nz - 1 ? zOf(rS, p) : z(k + 1); q = [vis(b + (t - b) * (i - 0.5) / 400, p) for i in 1:400]; s = (t - b) / h; g, d = backus(first.(q), s); e = QON ? backusQ(first.(q), last.(q), s) : ((0.0, 0.0, 0.0), ntuple(_ -> 0.0, 12)); k => (g .* sc, scaleRest(d, sc), e[1] .* sc, scaleRest(e[2], sc)) end)
    (; nd, gp)
end
arr(f) = spread([f(c) for c in columns]); mods = [zeros(nx, ny, nz) for _ in 1:3]; for v in 1:3, k in 1:nz; mods[v][:, :, k] .= arr(c -> c.nd[k][1][v] * sc[v]); end
G(i, n) = Dict{Int,Any}(k => ntuple(v -> arr(c -> c.gp[k][i][v]), n) for k in hot); gaps, aniso = G(1, 3), G(2, 12); special = sort(unique(vcat([[k, k + 1] for k in hot]...))); atten = nothing
if QON; mq = zeros(nx, ny, nz); for k in 1:nz; mq[:, :, k] .= arr(c -> c.nd[k][2] * sc[3]); end; atten = (; relax=rx, mq, gaps=G(3, 3), aniso=G(4, 12)); end
model = "PREM " * (OCEAN ? "with its 3 km ocean (solid surface at 6368 km)" : "without ocean (crust to the surface)") * (QON ? ", with Q_mu (reference period 1 s)" : ", elastic") * (ELL ? ", hydrostatic ellipsoid, path from $plat N $plon E, azimuth $paz" : ", sphere")
kz = nz - round(Int, 2N / 55); rsrc0 = 6371.0 * exp(-(-6371.0 * log(rC / 6371)) * 2 / 55 / 6371); zsrc = zOf(rsrc0, p2at(0, 0)); kz = nz + floor(Int, zsrc / h + 1e-6); fz = zsrc / h - (kz - nz)       # same PREM depth of the source in every run (138.57 km), between planes: cubic weights
any(in(special), kz-2:kz+3) && !@isdefined(SETUP) && error("source next to a special plane")
println("model: ", model); @printf("h %.3f km, R %.2f km, %d x %d x %d = %.2f M nodes, dt %.4f s; top gap %.3f to %.3f h, bottom gap %.3f to %.3f h; special gaps %s; PREM depth of the source %.2f km\n", h, R, nx, ny, nz, nx * ny * nz / 1e6, dt, extrema(sTop)..., extrema(sBot)..., string(sort(collect(hot)) .- nz), 6371 - rsrc0)
!ELL || (minimum([sTop; sBot]) >= 0.6 && maximum([sTop; sBot]) <= 1.4) || println("WARNING: a surface leaves 0.6 to 1.4 of its cell")
if !@isdefined(SETUP)
    TP = env("TP", 40); T0 = 2TP; steps = ceil(Int, env("TMAX", 1200) / dt); F, H = marchFunctions("OPT3", Float32; degree=2), halfFunctions(Float32); A = 1e6 * dt^2 / (rho0 * h^3); Lg(x) = (-x * (x - 1) * (x - 2) / 6, (x + 1) * (x - 1) * (x - 2) / 2, -(x + 1) * x * (x - 2) / 2, (x + 1) * x * (x - 1) / 6); torque = vcat([[(CartesianIndex(ix + s * a, iy, kz + b) => (0.0, s * w / 2h * A * lz, 0.0)), (CartesianIndex(ix, iy + s * a, kz + b) => (-s * w / 2h * A * lz, 0.0, 0.0))] for s in (-1, 1), (a, w) in ((1, 8 / 12), (2, -1 / 12)), (b, lz) in zip(-1:2, Lg(fz)) if abs(lz) > 1e-6]...)
    dg = parse.(Float64, split(get(ENV, "RECS", "8,12,16,20"), ",")); id = dg .* deg ./ h; recs = [CartesianIndex(ix + floor(Int, d) + o, iy, nz) for d in id for o in -1:2]
    r = Base.invokelatest(layerMarch, F, H, mods, steps; gaps, aniso, special, atten, backend=KAM, P=(0, 0, 0, 0), pml=(npml, THIN ? 0 : npml), zmax=zr * dt, shift=0.05dt, periodicXY=THIN, source=(nodes=torque, values=[ricker((s - 3 + k) * dt, 1 / TP, T0) for s in 1:steps, k in 1:3]), receivers=recs, report=steps ÷ 5)
    @printf("%d steps, %.0f s, %.1f ms/step, arrays %.2f GB + PML %.2f GB\n", steps, r.seconds, 1e3r.seconds / (steps - 5), r.bytes / 1e9, r.pmlBytes / 1e9); u = zeros(steps, length(dg)); for j in eachindex(dg), o in 1:4; u[:, j] .+= Lg(id[j] - floor(id[j]))[o] .* Float64.(r.traces[2, 4(j-1)+o, :]) ./ 1e6; end
    serialize(joinpath(@__DIR__, "outputs", "region_$(ARGS[1]).jls"), (; ts=(1:steps) .* dt, u, deg=dg, model, h, R, rsrc0, ell=ELL, path=(plat, plon, paz), T0, rS, rC, top=extrema(sTop), bottom=extrema(sBot)))
end
