# Q seen by each phase: runs with Q against elastic runs, in the box, in the scheme without edges and on the sphere. Spectral ratio in a tapered window at 45, 40, 35, 30 s:
# amplitude exp(-pi t* / T), delay t* ln(T / 1 s) / pi (PREM at 1 s). t* of the ScS ray (vertical slowness integral) for comparison.   recoverQ.jl tag   (14 km)
using Serialization, Printf, Statistics; o(f) = deserialize(joinpath(@__DIR__, "outputs", f)); tag = get(ARGS, 1, "_pml600small"); H = get(ENV, "H", "14.0")
cq, ce = o("columnCMB_h$(H)_Q.jls"), o("columnCMB_h$H.jls"); bq, be = o("boxCMB_h$(H)_Q$tag.jls"), o("boxCMB_h$H$tag.jls"); prof = o("sphereCMBQ_ext.jls").prof; println("with Q: ", bq.model)
function ray(D, zs)                                                  # ScS: time and t* at the slowness that gives the distance
    f(p) = (t = q = d = 0.0; for a in 1:length(prof)-1; x, y = prof[a], prof[a+1]; y.r > x.r || continue; r = (x.r + y.r) / 2; w = sqrt((x.rho + y.rho) / (x.mu + y.mu)); g = (r > 6371 - zs ? 1 : 2) * (y.r - x.r); c = sqrt(w^2 - (p / r)^2); t += g * w^2 / c; q += g * w^2 / c * x.iq; d += g * p / r^2 / c; end; (t, q, d))
    lo, hi = 0.0, 3480 / 7.27; for _ in 1:60; m = (lo + hi) / 2; f(m)[3] < D * pi / 180 ? (lo = m) : (hi = m); end; f(lo)
end
sp(x, t, a, b, T) = sum(x[i] * sin(pi * (t[i] - a) / (b - a))^2 * cis(-2pi * t[i] / T) for i in eachindex(t) if a < t[i] < b)
for (nm, wn) in (("direct S + Love", d -> (80 + d * 111.2 / 5.2 - 60, 80 + d * 111.2 / 4.0 + 90)), ("ScS", d -> (ray(d, 138.6)[1] + 80 - 45, ray(d, 138.6)[1] + 80 + 45)))
    for j in 1:4; d = bq.deg[j]; a, b = wn(d); t0, ts = ray(d, 138.6)[1:2]
        for (lab, q, e) in (("box", (bq.ts, bq.box), (be.ts, be.box)), ("scheme, no edges", (cq.ts, cq.total), (ce.ts, ce.total)), ("sphere", (cq.ts, cq.sphere), (ce.ts, ce.sphere)))
            r = [sp(q[2][:, j], q[1], a, b, T) / sp(e[2][:, j], e[1], a, b, T) for T in (45, 40, 35, 30)]; T = [45, 40, 35, 30]; ta = -log.(abs.(r)) .* T ./ pi; dl = -angle.(r) .* T ./ 2pi; td = dl .* pi ./ log.(T)
            @printf("%-16s %2.0f deg %-17s t* amplitude %s s, delay %s s (t* from it %s s)%s\n", nm, d, lab, join((@sprintf("%5.2f", x) for x in ta), " "), join((@sprintf("%5.2f", x) for x in dl), " "), join((@sprintf("%5.2f", x) for x in td), " "), nm == "ScS" ? @sprintf("  Q = %.0f (amplitude), %.0f (delay)", t0 / mean(ta), t0 / mean(td)) : "")
        end
        nm == "ScS" && @printf("%-16s %2.0f deg ray: time %.1f s, t* %.2f s, Q %.0f\n", nm, d, t0, ts, t0 / ts)
    end
end
