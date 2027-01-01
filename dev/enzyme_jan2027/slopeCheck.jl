# dev/enzyme_jan2027/slopeCheck.jl -- checks of lib/slope.jl: exact steady solutions under the real surface, water balance.
#   julia --project=. -t4 dev/enzyme_jan2027/slopeCheck.jl
isdefined(Main, :Slope) || include(joinpath(@__DIR__, "lib", "slopeSetup.jl"))
println("Julia ", VERSION, ", threads ", Threads.nthreads())
tab = poissonTables(2); L, h = readProfile(0.01; base=1225)        # same shape as the mountain, 100 times smaller (11 m x 4.6 m)
isdefined(Main, :COMBOS) || (COMBOS = ((2, 1, 0),))                       # degrees of the ghosts: head, soil laws, test side
# Gardner soil, Ks = 1: Φ = exp(αψ) obeys ∇²Φ + α ∂Φ/∂z = 0
α = 1.0; k = 2π / L * 2; β = (-α + sqrt(α^2 + 4k^2)) / 2; β2 = (-α - sqrt(α^2 + 4k^2)) / 2
cases = (("rain of uniform rate, water table at the bottom", (x, z) -> 0.3 + 0.7exp(-α * z), (x, z) -> (0.0, -α * 0.7exp(-α * z))),
    ("flow along x and z", (x, z) -> 0.3 + 0.5exp(-α * z) + 0.15cos(k * x) * exp(β2 * z) + 0.002cos(k * x) * exp(β * z),
        (x, z) -> (-k * sin(k * x) * (0.15exp(β2 * z) + 0.002exp(β * z)), -0.5α * exp(-α * z) + cos(k * x) * (0.15β2 * exp(β2 * z) + 0.002β * exp(β * z)))))
for (name, Φ, dΦ) in cases, (q, qlaw, qtest) in COMBOS
    println("\n== exact solution: ", name, "; ghosts of degree ", q, " (head), ", qlaw, " (laws), ", qtest, " (test side)"); last = nothing
    for Δ in L ./ (22, 44, 88, 176)
        p = Slope(tab, Gardner(0.1, 0.4, α), h, L, Δ; Ks=(x, z) -> 1.0, bottomHead=x -> log(Φ(x, 0.0)) / α, q, qlaw, qtest)
        inflow = [(g = dΦ(p.xq[1, a], p.xq[2, a]); (g[1] * p.nq[1, a] + g[2] * p.nq[2, a]) / α + Φ(p.xq[1, a], p.xq[2, a]) * p.nq[2, a]) for a in eachindex(p.ds)]
        x = [p.x[mod1(i, p.shape[1])] for i in p.own]; z = p.z[p.own]; exact = log.(Φ.(x, z)) ./ α .+ z
        H = copy(z) .- 0.2
        for dt in (0.1, 1.0, 10.0, 1e3, 1e9); slopeStep!(H, waterContent(p, H), p, inflow, dt; tol=1e-11) < 0 && println("   no convergence, dt = ", dt); end
        e = (norm(H - exact, Inf), sqrt(sum(abs2, H - exact) / length(H)))
        @printf("   Δ = %.4f m, %5d nodes   max %.2e m   rms %.2e m%s   (self-check %.0e)\n", Δ, length(H), e...,
            last === nothing ? "" : @sprintf("   orders %.2f %.2f", log2.(last ./ e)...), p.selfcheck)
        last = e
    end
end
