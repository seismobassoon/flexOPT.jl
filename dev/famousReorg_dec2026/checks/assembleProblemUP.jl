# dev/famousReorg_dec2026/checks/assembleProblemUP.jl -- assembleProblem on "2DfluidSolidUPFreq" (28 Dec 2026,
# Claude-authored): a tilted sea floor through a small 2-D box (water over rock, sponge-free), the u + p operator from
# the problem (recipe of its entry 2DelasticPSVFreqIsoHetero) vs the direct src call with the old entry name
# 2DsismoFreqIsoHetero (the path of dev/japanTrench_dec2026 cut / tilt / trench): must be identical, so the numbers
# of those stages (README of japanTrench_dec2026) hold for the problem.
ROOT = ENV["FLEXOPT_ROOT"]
Sys.isapple() && (using Metal)
include(joinpath(ROOT, "src", "batchFiles", "batchGPU.jl")); include(joinpath(ROOT, "src", "commonBatchs.jl"))
include(joinpath(ROOT, "src", "flexOPT.jl"))
using .commonBatchs, .flexOPT, LinearAlgebra, SparseArrays, Printf
const F = flexOPT
F.set_default_form!(:weak)
shape = (24, 20); dx = 500.0; θ = deg2rad(20)
ax = ntuple(a -> collect(0.0:shape[a]-1), 2)
ls = F.levelSetFromFunction(r -> (r[1] - 11.3) * sin(θ) + (r[2] - 9.6) * cos(θ), ax)
ρa = fill(2700.0, shape); μa = ρa .* 3000.0^2; λa = ρa .* (5200.0^2 - 2 * 3000.0^2)
P = F.famousProblems("2DfluidSolidUPFreq")
pd = P.domains[1]; pd.materials[:ρ] = 1020.0; pd.materials[:c] = 1500.0
t1 = @elapsed (parts, op) = F.assembleProblem(P, ls, dx; λ = λa, μ = μa, ρ = ρa)
t2 = @elapsed rsOld = F.problemCutRecipe("2DsismoFreqIsoHetero", 2)
t3 = @elapsed partsOld = F.FluidSolidCut.cutUPParts(rsOld..., ls, dx; λ = λa, μ = μa, ρ = ρa, ρf = 1020.0, cf = 1500.0)
@printf("built: problem %.1f s, old recipe %.1f s, old parts %.1f s\n", t1, t2, t3)
for f in (0.1, 0.3)
    A, c = op(2π * f); B, cb = F.FluidSolidCut.cutUPOperator(partsOld, 2π * f)
    @printf("f = %.1f Hz: %d × %d, |A_problem − A_src|max = %.1e (|A|max %.2e), constrained rows equal: %s\n",
        f, size(A)..., maximum(abs, A - B), maximum(abs, A), c == cb)
end
