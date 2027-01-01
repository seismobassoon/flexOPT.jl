# Travel-time shift sphere -> ellipsoid by a ray integral of first order: the ray of the sphere (r0, angle) is moved to r = r0 (1 - (2/3) eps P2) at the same angles, speed v(r0) kept; by Fermat its time is right to first order in eps.
using Serialization, Printf; @isdefined(ELT) || include("ellip.jl")
# ellRay(phase, D, r0 source, (lat, lon, az)) -> [(time on the sphere, shift, p)] for all branches; vs isotropic Voigt PREM without ocean (or with: rS = 6368).
using LinearAlgebra; ref2 = deserialize(joinpath(@__DIR__, "outputs", "sphereCMBQ_ext.jls")); const LAY = let v = NTuple{3,Float64}[]; for a in 1:length(ref2.top); q = ref2.prof[41*(a-1)+1:41a]; for i in 1:40, m in 1:10; f(t) = (x = i - 1 + t; c = clamp(round(Int, x) + 1, 2, 40); d = x + 1 - c; g(s) = getfield(q[c-1], s) * d * (d - 1) / 2 + getfield(q[c], s) * (1 - d^2) + getfield(q[c+1], s) * d * (d + 1) / 2; (q[1].r + (q[41].r - q[1].r) * x / 40, sqrt(g(:mu) / g(:rho)))); a1, a2 = f((m - 1) / 10), f(m / 10); push!(v, (a1[1], a2[1], (a1[2] + a2[2]) / 2)); end; end; v; end
"points (r0, angle) of a leg from its deepest point up to rtop; nil if p does not turn or reach. In a layer v = a r^b (Mohorovicic): angle and time in closed form"
function leg(p, rtop, refl)
    r = Float64[]; an = Float64[]; tt = Float64[]; x = 0.0; t = 0.0; started = false
    for (r1, r2, v) in Iterators.reverse(LAY); r1 >= rtop - 1e-9 && continue; r2 = min(r2, rtop); u2, u1 = r2 / v, r1 / v
        if !started; push!(r, r2); push!(an, 0.0); push!(tt, 0.0); started = true; end; u2 <= p && (refl && return nothing; return r, an, tt)
        if u1 > p; x += acos(p / u2) - acos(p / u1); t += sqrt(u2^2 - p^2) - sqrt(u1^2 - p^2); push!(r, r1); push!(an, x); push!(tt, t); else; refl && return nothing; n = 8; for i in 1:n; c = acos(p / u2) * (1 - i / n)^1; push!(r, p * v / cos(c)); push!(an, x + acos(p / u2) - c); push!(tt, t + p * (tan(acos(p / u2)) - tan(c))); end; return r, an, tt; end
    end; refl ? (r, an, tt) : nothing
end
function path(phase, p, rs, rS)                                     # downgoing from the source, up to the surface (twice for SS)
    a, b = leg(p, rs, phase == "ScS"), leg(p, rS, phase == "ScS"); (a === nothing || b === nothing) && return nothing; r, x, t = copy(a[1]), copy(a[2]), copy(a[3])
    up() = (x0 = x[end]; t0 = t[end]; append!(r, reverse(b[1])[2:end]); append!(x, x0 .+ (b[2][end] .- reverse(b[2])[2:end])); append!(t, t0 .+ (b[3][end] .- reverse(b[3])[2:end]))); up()
    if phase == "SS"; x0 = x[end]; t0 = t[end]; append!(r, b[1][2:end]); append!(x, x0 .+ b[2][2:end]); append!(t, t0 .+ b[3][2:end]); up(); end; (r, x, t)
end
function shift(P, ll)
    r, x, t = P; q = [rEll(a, P2(onPath(ll..., rad2deg(b), 0.0)[1])) for (a, b) in zip(r, x)]; s = 0.0
    for i in 1:length(r)-1; c = cos(x[i+1] - x[i]); d0 = sqrt(r[i]^2 + r[i+1]^2 - 2r[i] * r[i+1] * c); d1 = sqrt(q[i]^2 + q[i+1]^2 - 2q[i] * q[i+1] * c); s += (t[i+1] - t[i]) * (d1 / d0 - 1); end; s
end
function ellRay(phase, D, rs, ll; rS=6371.0)
    ps = phase == "ScS" ? range(0.5, 478, 1500) : range(480, minimum((rs, rS)) / 4.42, 6000); out = NTuple{3,Float64}[]; f(p) = (P = path(phase, p, rs, rS); P === nothing ? NaN : rad2deg(P[2][end]) - D); fp = f.(ps)
    for i in 1:length(ps)-1; (isfinite(fp[i]) && isfinite(fp[i+1]) && fp[i] * fp[i+1] <= 0) || continue; lo, hi = ps[i], ps[i+1]; for _ in 1:40; m = (lo + hi) / 2; f(m) * fp[i] > 0 ? (lo = m) : (hi = m); end; abs(f(lo)) < 0.02 || continue; P = path(phase, lo, rs, rS); push!(out, (P[3][end], ll === nothing ? 0.0 : shift(P, ll), lo)); end; sort(out)
end
if abspath(PROGRAM_FILE) == @__FILE__
    for (nm, ll) in (("equator 140 E eastward", (0, 140, 90)), ("150 E northward from 0", (0, 150, 0))), ph in ("S", "SS", "ScS"), D in (8, 20, 40, 60); v = ellRay(ph, D, 6371 - 138.57, ll); @printf("%-24s %-3s %2d deg: %s\n", nm, ph, D, join((@sprintf("%.1f s %+.2f", a[1], a[2]) for a in v[1:min(3, end)]), " | ")); end
end
