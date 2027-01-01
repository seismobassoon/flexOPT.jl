# Step of the spherical reference: ScS window (920-1150 s, T >= 30 s) for h = 4, 2, 1 km, and the k^2 of the Bessel form ((l + 1/2)^2 against (l-1)(l+2))
using Serialization, Printf
rf = Dict(h => deserialize(joinpath(@__DIR__, "outputs", "sphereCMB_h$h.jls")) for h in (4.0, 2.0, 1.0)); a = rf[1.0]; ts = 920:0.1:1150
rick(t) = (x = π / 40 * (t - 80); (1 - 2x^2) * exp(-x^2)); Sw = [sum(rick(t) * cis(-(w - im * a.wI) * t) for t in 0:0.25:200) * 0.25 for w in a.ws]
tap(w) = (f = 30w / 2π; f < 1 ? 1.0 : f > 1.25 ? 0.0 : 0.5 + 0.5cos(π * (f - 1) / 0.25))
tr(r, j) = [real(sum(tap(w) * r.U[i, j] * Sw[i] * cis(w * t) for (i, w) in enumerate(r.ws))) * a.ws[2] / π * exp(a.wI * t) for t in ts]
lag(x, y) = (c = [sum(x[max(1, 1 + n):min(end, end + n)] .* y[max(1, 1 - n):min(end, end - n)]) for n in -20:20]; m = clamp(argmax(c), 2, 40); (m - 21 + 0.5 * (c[m-1] - c[m+1]) / (c[m-1] - 2c[m] + c[m+1])) * 0.1)
for j in 1:4; x = [tr(rf[h], j) for h in (4.0, 2.0, 1.0)]; @printf("%2.0f deg: ScS of h = 4 km against 1 km: %+.3f s; 2 km against 1 km: %+.3f s\n", a.deg[j], lag(x[1], x[3]), lag(x[2], x[3])); end
