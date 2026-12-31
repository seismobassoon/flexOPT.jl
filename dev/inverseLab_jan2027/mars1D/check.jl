# dev/inverseLab_jan2027/mars1D/check.jl — checks of marsDSM.jl (Claude, Dec 2026)
#   julia --project=. dev/inverseLab_jan2027/mars1D/check.jl
# 1. grid convergence h = 10 vs 5 km (OPT3, f ≤ 1/30 Hz), S1222a geometry, double couple, at InSight;
# 2. impact (vertical force at the surface), S1094b geometry;
# 3. arrival times of P and S picked on the synthetics (first break above 5 % / envelope) vs the rays of MarsCore.jl;
# writes outputs/check_*.csv (git-ignored) for a look.
include(joinpath(@__DIR__, "..", "..", "common", "devBootstrap.jl"))
include(joinpath(@__DIR__, "env.jl"))
include(joinpath(flexopt_root, "application", "InverseLab", "pluto", "MarsCore.jl"))
include(joinpath(@__DIR__, "marsDSM.jl"))
using DelimitedFiles
out = joinpath(@__DIR__, "outputs"); mkpath(out)
m = startModel()
src = (-3.0, 171.9, 22.0)                                      # S1222a (lab's events.csv)
M = doubleCouple(strike=30, dip=60, rake=90, M0=1e17)
rel(a, b) = norm(a .- b) / norm(b)
res = Dict()
for h in (10.0, 5.0)
    p = marsDSMParams(h=h)
    t = @elapsed sys = marsSystems(m, p; recipes=marsRecipes, configs=shConfigs)
    r = marsSeismograms(m; source=src, stations=[INSIGHT], M=M, params=p, recipes=marsRecipes, configs=shConfigs, systems=sys)
    @printf("h = %4.1f km: systems %.1f s, solve %.1f s, nω %d, lmax %d, dofs P-SV %d SH %d, Δ = %.2f°\n", h, t,
            r.info.solve_s, r.info.nω, r.info.lmax, r.info.dofsPSV, r.info.dofsSH, r.Δ[1])
    res[h] = r
    writedlm(joinpath(out, "check_s1222a_h$(Int(h)).csv"), hcat(r.t, r.Z, r.R, r.T), ',')
end
for c in (:Z, :R, :T)
    @printf("  %s: relative L2 (h 10 vs 5) = %.3e\n", c, rel(getfield(res[10.0], c), getfield(res[5.0], c)))
end
# arrival check (h = 5): first time |u| exceeds 5 % of the max in a window starting 60 s before the ray time
r = res[5.0]; arr = arrivals(m, deg2rad(r.Δ[1]), src[3])
for (ph, c) in (("P", :Z), ("S", :T))
    a = findfirst(x -> x[1] == ph, arr); tr = arr[a][2]; u = vec(getfield(r, c))
    w = findall(t -> tr - 60 <= t <= tr + 60, r.t); mx = maximum(abs, u[w]); k = w[findfirst(i -> abs(u[i]) > 0.3mx, w)]
    @printf("  %s on %s: ray %.1f s, synthetic onset (30 %% of window max) %.1f s\n", ph, c, tr, r.t[k])
end
# impact
p = marsDSMParams(h=10.0); sys = marsSystems(m, p; recipes=marsRecipes, configs=shConfigs)
ri = marsSeismograms(m; source=(34.8, 189.9, 0.0), stations=[INSIGHT], F=(1e10, 0.0, 0.0), params=p, recipes=marsRecipes,
                     configs=shConfigs, systems=sys)
@printf("impact S1094b: Δ = %.2f°, max |vZ| %.3e, |vT|/|vZ| = %.2e (a vertical force gives no SH), solve %.1f s\n",
        ri.Δ[1], maximum(abs, ri.Z), maximum(abs, ri.T) / maximum(abs, ri.Z), ri.info.solve_s)
writedlm(joinpath(out, "check_s1094b.csv"), hcat(ri.t, ri.Z, ri.R, ri.T), ',')
