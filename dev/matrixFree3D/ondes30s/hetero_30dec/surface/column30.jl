# The scheme without box edges: march of the column rows (layers.jl) for each horizontal wavenumber (along x, SH: u_y), Bessel sum, against sphere and box. column30.jl h
include("layers.jl"); include("atten.jl"); using Serialization, Statistics, SparseArrays; W = W3(); h = parse(Float64, ARGS[1]); src = read(joinpath(@__DIR__, "box30.jl"), String); j1(x) = ccall((:j1, "libm"), Float64, (Float64,), x)
QON = get(ENV, "Q", "0") == "1"; CMBRUN = get(ENV, "CMB", "0") == "1"; ref = deserialize(joinpath(@__DIR__, "outputs", CMBRUN ? (QON ? "sphereCMBQ_ext.jls" : "sphereCMB_ext.jls") : "sphere30_h2.0.jls")); R = ref.R; prof = ref.prof; r_of(z) = R * exp(z / R)
include_string(Main, src[findfirst("function matAt", src)[1]:findfirst("xmax = ", src)[1]-1]); zcmb = -R * log(ref.bottom[1] / R); CMBRUN && (h = zcmb / (55round(Int, zcmb / h / 55))); nz = CMBRUN ? round(Int, zcmb / h) + 1 : floor(Int, 3850 / h) + 1; z(k) = (k - nz) * h
vm = maximum(sqrt((m[2] + 2m[3]) / m[1]) for m in matAt.(z.(CMBRUN ? (1:nz) : (nz-ceil(Int, 1250 / h):nz)))); dt = 0.3h / vm; steps = ceil(Int, (CMBRUN ? 1200 : 850) / dt); ts = (1:steps) .* dt; sc = (1 / 3.3, dt^2 / h^2 / 3.3, dt^2 / h^2 / 3.3)
isapprox(ref.zf / h, round(ref.zf / h); atol=1e-6) || error("source depth not on a node plane")
rx = QON ? relaxFit(dt; band=bandOf(), Tc=parse(Float64, get(ENV, "TC", "40"))) : nothing; vis(z) = QON ? visco(matAt(z), iqAt(z), rx) : (matAt(z), 0.0); node = [vis(z(k))[1] for k in 1:nz]; nq = [vis(z(k))[2] for k in 1:nz]; gapQ = Dict{Int,NTuple{3,Float64}}(); anQ = Dict{Int,NTuple{12,Float64}}(); disc = [R * log(t / R) for t in ref.top if t < R - 0.1]; gap = Dict{Int,NTuple{3,Float64}}(); an = Dict{Int,NTuple{12,Float64}}(); sp = Set([1, nz])
for k in 1:nz-1; any(d -> z(k) <= d <= z(k + 1), disc) || continue; qv = [vis(z(k) + h * (i - 0.5) / 400) for i in 1:400]; g, d = backus(first.(qv)); QON && (e = backusQ(first.(qv), last.(qv)); gapQ[k] = e[1] .* sc; anQ[k] = scaleRest(e[2], sc)); gap[k] = g .* sc; an[k] = scaleRest(d, sc); push!(sp, k, k + 1); end
rows = layerRows(W, [n .* sc for n in node], gap, sp; aniso=an); rowsQ = QON ? layerRows(W, [(0.0, -2x / 3, x) .* sc for x in nq], gapQ, sp; aniso=anQ) : nothing; Rs = load(joinpath(@__DIR__, "..", "outputs", "tables_OPT3.jld2"), "R"); ks0 = nz - round(Int, ref.zf / h)
ricker(t, f0, t0) = (a = π * f0 * (t - t0); (1 - 2a^2) * exp(-a^2)); const TP = parse(Float64, get(ENV, "TP", "40")); g(t) = ricker(t, 1 / TP, 2TP)
off = [(mod(q - 1, 3) - 1, mod((q - 1) ÷ 3, 3) - 1, (q - 1) ÷ 9 - 1) for q in 1:27]
sy(rw, k) = (I = Int[]; J = Int[]; V = Float64[]; for (r, dx, dy, c, v) in rw; (r % 3 == 2 && c % 3 == 2) || continue; push!(I, (r + 1) ÷ 3); push!(J, (c + 1) ÷ 3); push!(V, v * cos(k * dx)); end; sparse(I, J, V, nz, nz))
mass = [sum(v for (r, dx, dy, c, v) in rows[1] if r == 3k - 1 && c % 3 == 2) for k in 1:nz]          # stiffness sums to zero
nk = floor(Int, min(π / h, 4 / TP) * R); A0 = dt^2 / (3.3 * h^3); lk = ReentrantLock(); total = zeros(steps, 4)
Threads.@threads for l in 1:nk
    k = (l + 0.5) / R; kr = get(ENV, "EXACTK", "0") == "1" ? sqrt((l - 1) * (l + 2)) / R : k; A, L1, L2 = (sy(rows[m], kr * h) for m in 1:3); F = zeros(nz, 3); for (q, o) in enumerate(off), s in 1:3; F[ks0-o[3], s] += Rs[2, 2, q, s] * cos(k * h * o[1]); end
    F .*= A0 * h^2 * (8sin(k * h) - sin(2k * h)) / 6h / 2             # h^2: one node per h^2 of the surface
    Kq = QON ? sum(sy(rowsQ[m], kr * h) for m in 1:3) : spzeros(nz, nz); zt = [zeros(nz) for _ in 1:3]
    u, um = zeros(nz), zeros(nz); tr = zeros(steps)
    for s in 1:steps; f = F * [g((s - 3 + m) * dt) for m in 1:3]; if QON; g1 = Kq * u; for l in 1:3; zt[l] .= rx.a[l] .* zt[l] .+ rx.b[l] .* g1; f .+= zt[l]; end; end; x = 2u - um; r0 = f - L1 * um - L2 * u; for _ in 1:2; x += (r0 - A * x) ./ mass; end; um = u; u = x; tr[s] = u[nz]; end
    c = [k / 2π / R * j1(k * d * π / 180 * R) * sqrt((d * π / 180) / sin(d * π / 180)) for d in ref.deg]; lock(lk) do; total .+= tr .* c'; end
end
# sphere and spectra at the periods >= Tmin: low pass, cosine taper from 1/Tmin to 1.25/Tmin
Sw = [sum(g(t) * cis(-(w - im * ref.wI) * t) for t in 0:0.25:200) * 0.25 for w in ref.ws]; dw = ref.ws[2]
sphere = [real(sum((i == 1 ? 0.5 : 1.0) * ref.U[i, j] * Sw[i] * cis(ref.ws[i] * t) for i in eachindex(ref.ws))) * dw / π * exp(ref.wI * t) for t in ts, j in 1:4]
function low(x, Tm); tp = [t > ts[end] - 50 ? cos(π / 2 * (t - ts[end] + 50) / 50)^2 : 1.0 for t in ts]; y = zeros(length(ts)); df = 1 / 1700
    for f in df:df:1.25/Tm; a = f < 1 / Tm ? 1.0 : 0.5 + 0.5cos(π * (f * Tm - 1) / 0.25); y .+= 2df * a .* real.(sum(x .* tp .* cis.(-2π * f .* ts)) * dt .* cis.(2π * f .* ts)); end; y; end
serialize(joinpath(@__DIR__, "outputs", (CMBRUN ? "columnCMB_h$(round(h; digits=1))$(QON ? "_Q" : "").jls" : "column30_h$(h).jls")), (; ts, total, sphere, deg=ref.deg, TP)); e(x, y) = 100norm(x - y) / norm(y)
bf = joinpath(@__DIR__, "outputs", CMBRUN ? "boxCMB_h$(round(h; digits=1))$(QON ? "_Q" : "")$(get(ENV, "TAG", "")).jls" : "box30_h$(h).jls"); bx = isfile(bf) ? deserialize(bf) : nothing; (bx !== nothing && length(bx.ts) == steps) || (bx = nothing)
for Tm in (0, 30, 40); p(x) = Tm == 0 ? x : low(x, Tm); @printf("h %4.1f, %s:", h, Tm == 0 ? "whole band" : "T >= $Tm s ")
    for j in 1:4; c, q = p(total[:, j]), p(sphere[:, j]); @printf("  %2.0f deg: scheme/sphere %.2f %%%s", ref.deg[j], e(c, q), bx === nothing ? "" : (y = p(bx.box[:, j]); @sprintf(", box/scheme %.2f %%, box/sphere %.2f %%", e(y, c), e(y, q)))); end; println(); end
CMBRUN || exit()
# ScS: windows, delay by correlation (scheme against sphere), amplitude ratio of ScS and of ScS/S
lagOf(a, b) = (ls = -20:20; c = [sum(a[max(1, 1 + n):min(end, end + n)] .* b[max(1, 1 - n):min(end, end - n)]) for n in ls]; m = clamp(argmax(c), 2, 40); (ls[m] + 0.5 * (c[m-1] - c[m+1]) / (c[m-1] - 2c[m] + c[m+1])) * dt)
sets = bx === nothing ? (("scheme", total),) : (("scheme", total), ("3-D box", bx.box))
for (nm, x) in sets, j in 1:4
    p(y) = low(y, 30); c, q = p(x[:, j]), p(sphere[:, j]); w = findall(t -> 920 < t < 1150, ts); W0 = findall(<(900), ts); A(y, i) = maximum(abs, y[i])
    @printf("h %4.1f T >= 30 s %-8s %2.0f deg: 920-1150 s (ScS, sScS): difference %5.2f %%, delay %+.3f s, amplitude ratio %.4f; ScS/(S, Love) sphere %.4f, ratio to it %.4f\n", h, nm, ref.deg[j], e(c[w], q[w]), lagOf(c[w], q[w]), A(c, w) / A(q, w), A(q, w) / A(q, W0), A(c, w) / A(c, W0) / (A(q, w) / A(q, W0)))
end
