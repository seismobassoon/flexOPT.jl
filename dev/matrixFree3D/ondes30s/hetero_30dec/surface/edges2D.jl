# Lateral edges: SH in the (x, z) section of the 14 km box to the CMB (flattened PREM without ocean, both free surfaces), second-order scheme, couple at 138.6 km, Ricker 40 s.
# Each edge against a box so wide that nothing returns. Error in % of the trace in the ScS window (920-1190 s) and in % of the largest direct wave (400-920 s | 920-1190 s).  edges2D.jl
using Serialization, Printf, LinearAlgebra
include("layers.jl"); src = read(joinpath(@__DIR__, "box30.jl"), String); ENV["CMB"] = "1"; ref = deserialize(joinpath(@__DIR__, "outputs", "sphereCMB_ext.jls")); const R = ref.R; const prof = ref.prof; r_of(z) = R * exp(z / R)
let a = findfirst("function matAt", src)[1], b = findfirst("xmax = ", src)[1]; include_string(Main, src[a:b-1]); end
const zcmb = -R * log(ref.bottom[1] / R); const N = 275; const h = zcmb / N; const nz = N + 1; const nd = [matAt((k - nz) * h) for k in 1:nz]; const dt = 0.2235; rk(t) = (a = (pi * (t - 80) / 40)^2; (1 - 2a) * exp(-a))
const mz = [nz > k ? 100 / sum(1 / matAt((k - nz + (i - 0.5) / 100) * h)[3] for i in 1:100) : 0.0 for k in 1:nz]; const cz = [sqrt(m[3] / m[1]) for m in nd]
"mode :sponge gamma = rate (x/L)^pw (c/4.5)^q; :pml zeta = rate (x/L)^pw (c/4.5)^q; pad, L in km"
function run2D(mode, pad, L; rate=0.15, pw=2, q=0.0, T=1200.0, init=0.0)
    xm = 20 * pi / 180 * R; nx = ceil(Int, (xm + 2pad) / h); ix = ceil(Int, pad / h); st = ceil(Int, T / dt); lz = L / h
    d(x) = (e = max(lz + 1 - x, x - (nx - lz), 0.0) / lz; e^pw); zn = [d(i) * rate * (cz[k] / 4.5)^q for k in 1:nz, i in 1:nx]; ze = [d(i - 0.5) * rate * (cz[k] / 4.5)^q for k in 1:nz, i in 1:nx+1]     # edge i: between i-1 and i
    zq = [k < nz ? (zn[k, i] + zn[k+1, i]) / 2 : 0.0 for k in 1:nz, i in 1:nx]
    u = init .* randn(nz, nx + 2); u[:, 1] .= 0; u[:, end] .= 0; um = copy(u); f = zeros(nz, nx + 1); U = zeros(nz, nx + 2); fx = zeros(nz, nx + 1); wk = [k in (1, nz) ? 0.5 : 1.0 for k in 1:nz]; mu = [m[3] for m in nd]; rho = [m[1] for m in nd]; a = dt^2 / h^2; pml = mode == :pml
    recs = [ix + dg * pi / 180 * R / h for dg in ref.deg]; tr = zeros(st, 4); amps = Float64[]; ks = nz - 10
    for s in 1:st
        @inbounds for i in 1:nx+1
            if pml && (i <= lz + 1 || i > nx - lz); @simd for k in 1:nz; g = mu[k] * (u[k, i+1] - u[k, i]); b = ze[k, i] * dt; f[k, i] = (f[k, i] * (1 - b / 2) - b * (g + fx[k, i]) / 2) / (1 + b / 2); fx[k, i] = g; end
            else; @simd for k in 1:nz; fx[k, i] = mu[k] * (u[k, i+1] - u[k, i]); end; end
        end
        @inbounds for i in 1:nx; lay = i <= lz + 1 || i > nx - lz
            if pml && lay; @simd for k in 1:nz; U[k, i+1] += dt * u[k, i+1] / 2; end; end
            @simd for k in 1:nz
                kp, km = min(k + 1, nz), max(k - 1, 1); v = wk[k] * (fx[k, i+1] - fx[k, i]) + mz[k] * (u[kp, i+1] - u[k, i+1]) - mz[km] * (u[k, i+1] - u[km, i+1]) * (k > 1)
                if pml && lay; v += wk[k] * (f[k, i+1] - f[k, i]) + mz[k] * zq[k, i] * (U[kp, i+1] - U[k, i+1]) - mz[km] * zq[km, i] * (U[k, i+1] - U[km, i+1]) * (k > 1); end
                y = a * v / (rho[k] * wk[k]); g = zn[k, i] * dt
                um[k, i+1] = pml ? (2u[k, i+1] - (1 - g / 2) * um[k, i+1] + y) / (1 + g / 2) : u[k, i+1] + exp(-g) * (u[k, i+1] - um[k, i+1] + y)
            end
        end
        if pml; @inbounds for i in 1:nx; (i <= lz + 1 || i > nx - lz) && @simd for k in 1:nz; U[k, i+1] += dt * u[k, i+1] / 2; end; end; end
        if init == 0; F = rk(s * dt); um[ks, ix+2] += F; um[ks, ix] -= F; end
        u, um = um, u; for j in 1:4; i = floor(Int, recs[j]); w = recs[j] - i; tr[s, j] = (1 - w) * u[nz, i+1] + w * u[nz, i+2]; end; s % (st ÷ 10) == 0 && push!(amps, maximum(abs, u))
    end
    tr, amps
end
if abspath(PROGRAM_FILE) == @__FILE__
    t = (1:ceil(Int, 1200 / dt)) .* dt; w = findall(x -> 920 < x < 1190, t); v = findall(x -> 400 < x < 920, t); t0 = time(); r0 = run2D(:sponge, 7000.0, 600.0)[1]; println("reference ", round(time() - t0; digits=1), " s; ScS window / direct wave: ", round.([100maximum(abs, r0[w, j]) / maximum(abs, r0[:, j]) for j in 1:4]; digits=2), " %")
    cases = Any[(:sponge, 700.0, 600.0, (; rate=0.15)), (:sponge, 1300.0, 1200.0, (; rate=0.075))]
    for L in (300.0, 600.0); for r in (0.15, 0.3, 0.6), q in (0.0, 1.0), pw in (2, 3); push!(cases, (:sponge, L + 100, L, (; rate=r, q, pw))); end; for r in (0.1, 0.2, 0.4, 0.8, 1.6), q in (0.0, 1.0); push!(cases, (:pml, L + 100, L, (; rate=r, q))); end; end
    res = Vector{Any}(undef, length(cases)); Threads.@threads :dynamic for n in eachindex(cases); m, p, L, kw = cases[n]; res[n] = run2D(m, p, L; kw...); end
    for (c, (x, am)) in zip(cases, res); e = [100norm(x[w, j] - r0[w, j]) / norm(r0[w, j]) for j in 1:4]; b(q) = maximum(100maximum(abs, x[q, j] - r0[q, j]) / maximum(abs, r0[:, j]) for j in 1:4)
        @printf("%-7s L %4.0f %-32s ScS window %6.1f %6.1f %6.1f %6.1f %%   edges/direct %.3f | %.3f %%\n", c[1], c[3], string(c[4]), e..., b(v), b(w)); end
end
