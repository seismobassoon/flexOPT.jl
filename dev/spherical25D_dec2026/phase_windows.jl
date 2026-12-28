# dev/spherical25D_dec2026/phase_windows.jl -- 2.5-D against flexOPT 1-D (figure A) in PREM phase windows: L2, amplitude, delay
R = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(R, "dev", "spherical25D_dec2026", "compare3_mt.jl"))
include(joinpath(R, "dev", "raytheory", "lib", "rayTheory.jl"))
prem = readDSMModel(joinpath(R, "dataInput", "model", "earth", "PREM.psv.model"))
arr(ph, Δ) = (a = try taupArrivals(prem, ph, 590.0, Δ) catch; [] end; isempty(a) ? NaN : minimum(x.time for x in a))
A = Dict((ph, j) => arr(ph, th) for ph in ("P","PcP","S","ScS","SKS","PKP","PKIKP","sS","SS") for (j, th) in enumerate(θd))
println("PHASES T at 40°: ", [(p, round(A[(p, 8)], digits=1)) for p in ("P","PcP","S","ScS","SKS","sS","SS")])
# window: from T+t0-45 (Gaussian centred on t0) to T+t0+100 (causal filter delay included)
W(T) = (ts .>= T + t0 - 45) .& (ts .<= min(T + t0 + 100, Tmax))
function lagof(x, r)   # delay of x against r (s), parabolic
    L = 25; c = [sum(x[max(1,1+l):min(end,end+l)] .* r[max(1,1-l):min(end,end-l)]) for l in -L:L]; i = argmax(c)
    (i == 1 || i == length(c)) && return NaN
    (i - L - 1 + 0.5 * (c[i-1] - c[i+1]) / (c[i-1] - 2c[i] + c[i+1])) * Δt
end
println("PHASEWIN method phase comp | band: L2 ratio lag n  (only stations where no listed core/direct phase arrives within 100 s is NOT enforced; overlap flagged *)")
for a in filter(k -> haskey(tr, k), ("2.5-D freq", "2.5-D time visco")), (ph, c) in (("P",1),("PcP",1),("S",2),("S",3),("ScS",2),("ScS",3),("SKS",2),("PKP",1),("PKIKP",1),("sS",3),("SS",3))
    @printf("%-17s %-6s %-4s", a, ph, comps[c])
    for (lo, hi) in ((5,30),(31,90),(91,140),(141,180))
        n2 = 0.0; d2 = 0.0; xr = 0.0; n = 0; lags = Float64[]
        for (j, th) in enumerate(θd)
            lo <= th <= hi || continue; Tt = A[(ph, j)]; (isnan(Tt) || Tt + t0 + 100 > Tmax) && continue
            w = W(Tt); r = tr[refN][c][w, j]; x = tr[a][c][w, j]; s = maximum(abs, tr[refN][c][sel0, j])
            n2 += sum(abs2, x .- r) / s^2; d2 += sum(abs2, r) / s^2; xr += dot(x, r) / s^2; n += 1; push!(lags, lagof(x, r))
        end
        n == 0 ? @printf(" | %-26s", "-") : @printf(" | %.3f %.3f %+5.2fs n%-3d   ", sqrt(n2/d2), xr/d2, sort(lags)[cld(n,2)], n)
    end
    println()
end
println("SHIFT whole trace, per station: L2 raw, best lag, L2 after lag")
for c in 1:3, j in (4,8,12,16,20,24,28,32)
    r = tr[refN][c][sel0, j]; x = tr[haskey(tr, "2.5-D freq") ? "2.5-D freq" : "2.5-D time visco"][c][sel0, j]; l = lagof(x, r); X = fft_shift = nothing
    k = isnan(l) ? 0 : round(Int, l/Δt); xs = circshift(x, -k)
    @printf("  %s %3.0f°: %.3f lag %+.2f s\n", comps[c], θd[j], norm(x.-r)/norm(r), l)
end
