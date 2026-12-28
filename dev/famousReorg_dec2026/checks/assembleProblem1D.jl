# dev/famousReorg_dec2026/checks/assembleProblem1D.jl -- assembleProblem on "1DelasticBarTwoLayers" (28 Dec 2026,
# Claude-authored). The operator built from the problem (entries, materials, ω from famousProblems) must equal the
# hand-built one of checks/nitscheBar1D.jl (same functions), and give the same convergence (7.0e-5 at 32 ppw, OPT5).
ROOT = ENV["FLEXOPT_ROOT"]
Sys.isapple() && (using Metal)
include(joinpath(ROOT, "src", "batchFiles", "batchGPU.jl")); include(joinpath(ROOT, "src", "commonBatchs.jl"))
include(joinpath(ROOT, "src", "flexOPT.jl"))
using .commonBatchs, .flexOPT, LinearAlgebra, SparseArrays, Printf
const F = flexOPT
F.set_default_form!(:weak)
η = 0.37
function exactFields(x, a, ω; ρA = 1.0, bA = 1.0, ρB = 1.5, bB = 3.0)
    kA = ω * sqrt(ρA / bA); kB = ω * sqrt(ρB / bB); β = bA * kA / (bB * kB)
    (cos.(kA .* (x .- a)) .+ sin.(kA .* (x .- a)), cos.(kB .* (x .- a)) .+ β .* sin.(kB .* (x .- a)))
end
prev = nothing
for ppw in (6, 8, 12, 16, 24, 32)
    ω = 2π / ppw; n = ceil(Int, 3ppw) + 9; a = floor(Int, n / 2) + η
    P = F.famousProblems("1DelasticBarTwoLayers"; ω = [ω])
    S = F.assembleProblem(P; ω = ω, n = n, a = a)
    uA, uB = exactFields(S.x, a, ω); zex = vcat(uA[S.iA], uB[S.iB])
    known = vcat(S.x[S.iA] .< 4, S.x[S.iB] .> n - 1 - 4); free = .!known
    z = copy(zex); z[free] .= S.A[free, free] \ (-(S.A[free, known] * zex[known]))
    e = maximum(abs, z[free] .- zex[free]) / maximum(abs, zex)
    @printf("assembleProblem 1DelasticBarTwoLayers OPT5 ppw %2d: %.3e%s\n", ppw, e,
        prev === nothing ? "" : @sprintf("  (order %.1f)", log(prev[1] / e) / log(ppw / prev[2])))
    global prev = (e, ppw); flush(stdout)
end
print(F.describeProblem(F.famousProblems("1DelasticBarTwoLayers")))
