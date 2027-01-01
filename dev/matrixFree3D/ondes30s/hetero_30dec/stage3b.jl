# Stage 3b, Metal Float32: extra cost of the attenuation, and long-march stability with a variable Q (50 ... 600).
#   stage3b.jl OPT3 "100,171,216" [stability steps]
include("march.jl"); include("models.jl"); using Metal
sc = ARGS[1]; Ns = parse.(Int, split(ARGS[2], ",")); bk = MetalBackend(); P = 10; F = marchFunctions(sc, Float32; degree=2); T0 = 25.0
rx = relaxation((2π / 3T0, 2π * 3 / T0)); target = parse(Float64, get(ENV, "TARGET_S", "3"))
qmodel(n) = [1 / (50 + 550 * (0.5 + 0.5 * sin(2π * I[1] / 37) * sin(2π * I[2] / 41) * sin(2π * I[3] / 33))) for I in CartesianIndices(n)]
function go(n, m, att, steps, rep; rec=true)
    c = CartesianIndex(cld.(n, 2))
    Base.invokelatest(heteroMarch, F, m, steps; backend=bk, P, source=(node=c, dir=(0.3, 0.5, 0.8), values=sourceValues(steps)),
        receivers=[c + CartesianIndex(5k, 2k, 3k) for k in 1:5], repeats=rep, atten=att)
end
for N in Ns
    n = (N, N, N); m = heteroModel(n; amp=0.04, wl=32.0); att = (invQ=qmodel(n), relax=rx); med = Float64[]
    for (nm, a) in (("elastic", nothing), ("attenuation", att))
        steps = clamp(round(Int, target / (go(n, m, a, 10, 1).times[1] / 10)), 20, 1000); GC.gc()
        r = go(n, m, a, steps, 3); s = sort(r.times); v = prod(n) * steps ./ s ./ 1e6; push!(med, s[2] / steps)
        @printf("STAGE3 %s %-11s %4d^3 = %6.2f M nodes, %4d steps: %.2f ms/step, median %.1f (min %.1f, max %.1f) M nodes*steps/s, arrays %.0f B/node, load %.0f\n", sc, nm, N, prod(n) / 1e6, steps,
            1e3s[2] / steps, v[2], v[3], v[1], r.bytes / prod(n), Sys.loadavg()[1]); flush(stdout); GC.gc()
    end
    @printf("STAGE3 %s %d^3: time with attenuation / elastic = %.2f\n", sc, N, med[2] / med[1])
end
if length(ARGS) > 2
    n = (100, 100, 100); m = heteroModel(n; amp=0.04, wl=32.0); att = (invQ=qmodel(n), relax=rx)
    for (nm, a) in (("elastic", nothing), ("attenuation, Q 50-600", att))
        st = parse(Int, ARGS[3]); r = go(n, m, a, st, 1); w(a_, b) = maximum(abs, r.traces[:, :, max(1, round(Int, a_ * st)):round(Int, b * st)])
        @printf("STABILITY %s %s %d steps: max|u| at receivers in 5 equal windows %s; final field max %.1e\n", sc, nm, st, join([@sprintf("%.1e", w((k - 1) / 5, k / 5)) for k in 1:5], " "), r.amax); flush(stdout)
    end
end
