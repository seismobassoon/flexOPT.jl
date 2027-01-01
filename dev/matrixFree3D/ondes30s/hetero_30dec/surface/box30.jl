# 30 s comparison: 3-D Cartesian march (Metal, Float32, OPT3) in an earth-flattened box against the spherical SH solution (sphere30.jl).
# Earth flattening of the toroidal equation (exact in depth): z = R ln(r/R), mu_f = mu (r/R)^3, rho_f = rho (r/R)^5; lambda_f = lambda (r/R)^3 plays no role for
# a torque source. Horizontal geometry: u_sphere = sqrt(D/sin D) u_box (Legendre against Bessel functions, 1.0024 at 8 deg, 1.010 at 20 deg).   box30.jl h_km
include("layers.jl"); include("layerMarch.jl"); using Metal, Serialization, Statistics; const KAM = Metal.MetalBackend()
# ENV CMB=1: down to the core-mantle boundary, a free surface for SH (plane 1, half row); h = depth/N, N = 275 (14.0 km), 385 (10.0), 550 (7.0); lambda = 0 (no effect on SH)
QON = get(ENV, "Q", "0") == "1"      # ENV Q=1: PREM Q_mu (atten.jl), relaxation band BAND times 1 to 10 (s), exact at TC
cmb = get(ENV, "CMB", "0") == "1"; ref = deserialize(joinpath(@__DIR__, "outputs", cmb ? (QON ? "sphereCMBQ_ext.jls" : "sphereCMB_ext.jls") : "sphere30_h2.0.jls")); R = ref.R; zcmb = -R * log(ref.bottom[1] / R)
h = parse(Float64, get(ARGS, 1, "10")); cmb && (h = zcmb / (55round(Int, zcmb / h / 55)))
useSpecial = get(ENV, "NOSPECIAL", "0") != "1"
prof = ref.prof; r_of(z) = R * exp(z / R)
function matAt(z)                                                   # flattened (rho, lam, mu) at z <= 0 (km)
    r = r_of(z); a = last([a for a in 1:length(ref.top) if ref.bottom[a] <= r + 1e-6]); q = prof[41*(a-1)+1:41a]; x = (r - q[1].r) / (q[end].r - q[1].r) * 40; 
    c = clamp(round(Int, x), 1, 39); d = x - c; e = r / R      # quadratic between the 41 points of a zone (linear: ScS 0.1 s or more late)
    f(s) = getfield(q[c], s) * d * (d - 1) / 2 + getfield(q[c+1], s) * (1 - d^2) + getfield(q[c+2], s) * d * (d + 1) / 2; (f(:rho) * e^5, (get(ENV, "CMB", "0") == "1" ? 0.0 : f(:lam)) * e^3, f(:mu) * e^3)
end
zoneOf(z) = (r = r_of(z); last([a for a in 1:length(ref.top) if ref.bottom[a] <= r + 1e-6])); iqAt(z) = hasproperty(prof[1], :iq) ? prof[41*(zoneOf(z)-1)+20].iq : 0.0      # 1/Q_mu, constant in each layer of PREM
bandOf() = (b = parse(Float64, get(ENV, "BAND", "25")); (b, 10b))
xmax = 20 * π / 180 * R; pad = parse(Float64, get(ENV, "PAD", "420")); half = parse(Float64, get(ENV, "HALF", "700")); Ls = parse(Float64, get(ENV, "SPONGE", "330")); rate = parse(Float64, get(ENV, "RATE", "0.15")); nx = ceil(Int, (xmax + 2pad) / h); ny = 2ceil(Int, half / h) + 1; zb = parse(Float64, get(ENV, "DEPTH", "1250")); nz = cmb ? round(Int, zcmb / h) + 1 : ceil(Int, zb / h) + 1; z(k) = (k - nz) * h
vis(z) = QON ? visco(matAt(z), iqAt(z), rx) : (matAt(z), 0.0)
node = [matAt(z(k)) for k in 1:nz]; vmax = maximum(sqrt((m[2] + 2m[3]) / m[1]) for m in node); dt = 0.3h / vmax; rho0 = 3.3; sc = (1 / rho0, dt^2 / h^2 / rho0, dt^2 / h^2 / rho0)
rx = QON ? relaxFit(dt; band=bandOf(), Tc=parse(Float64, get(ENV, "TC", "40"))) : nothing; nq = [vis(z(k))[2] for k in 1:nz] .* sc[3]; QON && (node = [vis(z(k))[1] for k in 1:nz]; @printf("relaxation: error %.1f %% of 1/Q, periods %s s\n", 100rx.misfit, string(round.(rx.periods; digits=1)))); gapsQ = Dict{Int,Any}(); anisoQ = Dict{Int,Any}()
disc = [R * log(t / R) for t in ref.top if t < R - 0.1]; gaps = Dict{Int,Any}(); aniso = Dict{Int,Any}(); special = cmb ? Int[1, nz] : Int[nz]
for k in 1:nz-1; any(d -> z(k) <= d <= z(k + 1), disc) || continue           # gap averages: Backus
    qv = [vis(z(k) + h * (i - 0.5) / 400) for i in 1:400]; q = first.(qv); QON && (e = backusQ(q, last.(qv)); gapsQ[k] = e[1] .* sc; anisoQ[k] = scaleRest(e[2], sc)); g, d = backus(q); gaps[k] = g .* sc; aniso[k] = scaleRest(d, sc); push!(special, k, k + 1); end
useSpecial || (gaps = Dict{Int,Any}(); aniso = Dict{Int,Any}(); special = [nz])
atten = QON ? (; relax=rx, mq=[nq[k] for i in 1:nx, j in 1:ny, k in 1:nz], gaps=gapsQ, aniso=anisoQ) : nothing; model = (hasproperty(ref, :model) ? ref.model : "PREM without ocean (crust to the surface), isotropic Voigt mean, elastic, sphere") * ", flattened box"; println("model: ", model)
mods = [[node[k][v] * sc[v] for i in 1:nx, j in 1:ny, k in 1:nz] for v in 1:3]
F, H = marchFunctions("OPT3", Float32; degree=2), halfFunctions(Float32); println("sum of the source weights ", round.([sum(F.R[e, c, :, :]) for e in 1:3, c in 1:3]; digits=6))
isapprox(ref.zf / h, round(ref.zf / h); atol=1e-6) || error("source depth not on a node plane")
ix, iy, kz = ceil(Int, pad / h), (ny + 1) ÷ 2, nz - round(Int, ref.zf / h); A = 1e6 * dt^2 / (rho0 * h^3)          # torque 1e6 (single precision)
force = [(CartesianIndex(ix + s * a, iy, kz) => (0.0, s * w / 2h * A, 0.0)) for s in (-1, 1), (a, w) in ((1, 8 / 12), (2, -1 / 12))]; fy = [(CartesianIndex(ix, iy + s * a, kz) => (-s * w / 2h * A, 0.0, 0.0)) for s in (-1, 1), (a, w) in ((1, 8 / 12), (2, -1 / 12))]
Tmax = parse(Float64, get(ENV, "TMAX", cmb ? "1200" : "850")); steps = ceil(Int, Tmax / dt); TP = parse(Float64, get(ENV, "TP", "40")); t0 = 2TP; f0 = 1 / TP;      # peak period of the Ricker wavelet
 vals = [ricker((s - 3 + k) * dt, f0, t0) for s in 1:steps, k in 1:3]
ideg = [deg * π / 180 * R / h for deg in ref.deg]; recs = [CartesianIndex(ix + floor(Int, d) + o, iy, nz) for d in ideg for o in -1:2]
npml = round(Int, parse(Float64, get(ENV, "PML", "0")) / h); zrate = parse(Float64, get(ENV, "ZRATE", "1.6")); npml > 0 && (Ls = 0.0); tag = get(ENV, "TAG", "")      # PML: width in km, replaces the side sponges; ZRATE: largest zeta (1/s)
P = (round(Int, Ls / h), round(Int, Ls / h), cmb ? 0 : round(Int, 330 / h), 0)   # damping exp(-rate dt (x/L)^2) per step
@printf("h %.1f km, %d x %d x %d = %.1f M nodes, dt %.4f s, %d steps, special planes %s\n", h, nx, ny, nz, nx * ny * nz / 1e6, dt, steps, string(sort(unique(special)) .- nz))
r = Base.invokelatest(layerMarch, F, H, mods, steps; gaps, aniso, special, atten, backend=KAM, P, damping=rate * dt, pml=(npml, npml), zmax=zrate * dt, shift=parse(Float64, get(ENV, "SHIFT", "0.05")) * dt, mix=parse(Float64, get(ENV, "MIX", "0.003")), source=(nodes=vec([force; fy]), values=vals), receivers=recs, report=steps ÷ 5)
@printf("%.0f s, %.1f M nodes*steps/s\n", r.seconds, r.rate); @printf("%.1f ms/step, arrays %.2f GB + PML %.2f GB, side %s\n", 1e3r.seconds / (steps - 5), r.bytes / 1e9, r.pmlBytes / 1e9, npml > 0 ? "PML $npml nodes, zeta $zrate" : "sponge $(P[1]) nodes")
L(x) = (-(x) * (x - 1) * (x - 2) / 6, (x + 1) * (x - 1) * (x - 2) / 2, -(x + 1) * x * (x - 2) / 2, (x + 1) * x * (x - 1) / 6)           # cubic interpolation to the exact distance
ts = (1:steps) .* dt; box = zeros(steps, 4); sphere = zeros(steps, 4); S(w) = (n = 0:0.25:200; sum(ricker(t, f0, t0) * cis(-w * t) for t in n) * 0.25)
Sw = [S(w - im * ref.wI) for w in ref.ws]; dw = ref.ws[2]
for j in 1:4
    w4 = L(ideg[j] - floor(ideg[j])); D = ref.deg[j] * π / 180
    for o in 1:4; box[:, j] .+= w4[o] .* Float64.(r.traces[2, 4(j-1)+o, :]) ./ 1e6 .* sqrt(D / sin(D)); end
    for (n, t) in enumerate(ts); sphere[n, j] = real(sum((i == 1 ? 0.5 : 1.0) * ref.U[i, j] * Sw[i] * cis(ref.ws[i] * t) for i in eachindex(ref.ws))) * dw / π * exp(ref.wI * t); end
end
serialize(joinpath(@__DIR__, "outputs", "box$(cmb ? "CMB" : "30")_h$(cmb ? round(h; digits=1) : h)$(QON ? "_Q" : "")$(useSpecial ? "" : "_nospecial")$(tag).jls"), (; ts, box, sphere, deg=ref.deg, h, model))
for j in 1:4
    a, b = box[:, j], sphere[:, j]; lag(s) = (n = round(Int, s / dt); n >= 0 ? sum(a[1+n:end] .* b[1:end-n]) : sum(a[1:end+n] .* b[1-n:end])); ls = -6:dt/1:6; c = lag.(ls); m = clamp(argmax(c), 2, length(c) - 1); dl = ls[m] + 0.5dt * (c[m-1] - c[m+1]) / (c[m-1] - 2c[m] + c[m+1])
    @printf("  %4.0f deg: |box - sphere|/|sphere| %.2f %%, peak ratio %.4f, box later by %+.2f s;", ref.deg[j], 100norm(a - b) / norm(b), maximum(abs, a) / maximum(abs, b), dl)
    for T in (50, 40, 30, 25, 20); g(x) = sum(x .* cis.(-2π / T .* ts)); q = g(a) / g(b); @printf("  %d s: %+.1f %%, %+.2f s", T, 100(abs(q) - 1), -angle(q) * T / 2π); end; println()
end
if cmb; for j in 1:4; w = findall(t -> 920 < t < 1190, ts); a, b = box[w, j], sphere[w, j]; @printf("  %2.0f deg, window of ScS and sScS 920-1190 s: difference %.2f %%, largest value box/sphere %.4f\n", ref.deg[j], 100norm(a - b) / norm(b), maximum(abs, a) / maximum(abs, b)); end; end
