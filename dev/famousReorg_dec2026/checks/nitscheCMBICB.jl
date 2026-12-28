# dev/famousReorg_dec2026/checks/nitscheCMBICB.jl -- step B3, light check for the CMB and ICB of the 2.5-D system
# (28 Dec 2026, Claude-authored). On a small grid with two circular interfaces (CMB-like and ICB-like radii, in cells):
#  (1) boundary moments: dev boundaryMoments2D (used by dev/spherical25D_dec2026/lib/spherical25DLayered.jl) vs
#      src flexOPT.nitscheBoundaryMoments2D, for p = 2, 3, 5: must be identical;
#  (2) welded blocks: the combination written in boundaryMomentTerms25D (consistency + penalty, no symmetric term,
#      V of side A) vs flexOPT.nitscheWeldedBlocks(…; symmetric = false) with K = 0, on random sparse F, V.
ROOT = ENV["FLEXOPT_ROOT"]
flexopt_root = ROOT
Sys.isapple() && (using Metal)
include(joinpath(ROOT, "src", "batchFiles", "batchGPU.jl")); include(joinpath(ROOT, "src", "commonBatchs.jl"))
include(joinpath(ROOT, "src", "flexOPT.jl"))
using .commonBatchs, .flexOPT
using .flexOPT: numericalOperatorConstruction, prepareLinearSystem
using LinearAlgebra, SparseArrays, Printf, StaticArrays, Symbolics, UnPack, Random
const F = flexOPT
F.set_default_form!(:weak)
const W = normpath(joinpath(@__DIR__, "..", "..", ".."))
include(joinpath(W, "dev", "cutCells", "boundaryMoments", "boundaryMoments.jl"))
n = 64; ax = (collect(0.0:n-1), collect(0.0:n-1))
for (name, R) in (("CMB", 0.546 * 60), ("ICB", 0.192 * 60))
    ls = F.levelSetFromFunction(r -> hypot(r[1], r[2]) - R, ax)
    geom = F.CutCellGeometry(ls)
    for p in (2, 3, 5)
        a = boundaryMoments2D(geom, p); b = F.nitscheBoundaryMoments2D(geom, p)
        same = keys(a) == keys(b) && all(a[c] == b[c] for c in keys(a))
        @printf("%s (R = %.1f cells) p = %d: %d cut cells, dev vs src boundary moments identical: %s\n", name, R, p, length(a), same)
    end
end
rng = MersenneTwister(3); N = 300
FA, FB, V = (sprand(rng, N, N, 0.02) for _ in 1:3); γ = 20.0; μ̄ = 1.7
dev = (-0.5 .* FA .+ γ * μ̄ .* V, -0.5 .* FB .- γ * μ̄ .* V, 0.5 .* FA .- γ * μ̄ .* V, 0.5 .* FB .+ γ * μ̄ .* V)
Z = spzeros(N, N)
src = F.nitscheWeldedBlocks((K = Z, F = FA, S = Z, V = V), (K = Z, F = FB, S = Z, V = V), γ, μ̄; symmetric = false)
@printf("welded blocks, 2.5-D formula vs src nitscheWeldedBlocks(symmetric = false): max |Δ| = %.1e\n",
    maximum(maximum(abs, x .- y) for (x, y) in zip(dev, src)))
