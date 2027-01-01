# Long Metal Float32 march of a varying material with free surface, Moho, 410, 660 and sea load: growth and speed. longMetal.jl steps
include("layerMarch.jl"); using Metal; const KAM = Metal.MetalBackend()
mat(rho, vp, vs) = (rho / 3.3, rho / 3.3 * (vp^2 - 2vs^2), rho / 3.3 * vs^2); s = (0.3 / 10.9)^2; sc(m) = (m[1], m[2] * s, m[3] * s)
crust, lid, tz, lm = sc.((mat(2.9, 6.6, 3.7), mat(3.38, 8.1, 4.5), mat(3.75, 9.3, 5.05), mat(4.4, 10.9, 6.05)))
mix(a, b, f) = (h(x, y) = 1 / (f / x + (1 - f) / y); m = h(a[3], b[3]); (f * a[1] + (1 - f) * b[1], h(a[2] + 2a[3], b[2] + 2b[3]) - 2m, m))
nx, ny, nz = 120, 100, 100; k6, k4, km = 34, 59, 98; at(k) = k <= k6 ? lm : k <= k4 ? tz : k <= km ? lid : crust       # h = 10 km: 660 at 34.0+, 410 at 59+, Moho 0.7 h below the surface
f(i, j, k, a) = 1 + 0.05 * sin(2π * i / 40 + a) * cos(2π * j / 33 + 2a) * cos(2π * k / 37 + a)
mods = [[at(k)[v] * f(i, j, k, v) for i in 1:nx, j in 1:ny, k in 1:nz] for v in 1:3]; g(a, b, fr, k) = (q = mix(a, b, fr); ntuple(v -> [q[v] * f(i, j, k + 0.5, v) for i in 1:nx, j in 1:ny], 3))
gaps = Dict(k6 => g(lm, tz, 0.0 + 0.1, k6), k4 => g(tz, lid, 0.1, k4), km => g(lid, crust, 0.35, km)); sp = [k6, k6 + 1, k4, k4 + 1, km, km + 1, nz]
F, H = marchFunctions("OPT3", Float32; degree=2), halfFunctions(Float32); steps = parse(Int, get(ARGS, 1, "3000")); load = 1.03 * 4.5 / (3.3 * 10)
src = (nodes=[CartesianIndex(60, 50, 90) => (1.0, 0.7, 0.5)], values=sourceValues(steps; T0=30.0))
for (nm, G, S_, L) in (("grid ends as before (no surface, no interface rows)", Dict(), Int[], 0.0), ("free surface, 3 interfaces, sea", gaps, sp, load))
    for P in ((10, 10, 10, 0), (0, 0, 0, 0))
        r = Base.invokelatest(layerMarch, F, H, mods, steps; gaps=G, special=S_, load=L, backend=KAM, P, source=src, report=steps ÷ 10)
        @printf("%s, sponge %s: %.1f M nodes*steps/s, %.2f ms/step; max|u| every %d steps: %s\n", nm, P, r.rate, 1e3r.seconds / (steps - 5), steps ÷ 10, join((@sprintf("%.1e", a) for a in r.amps), " ")); flush(stdout)
    end
end
