# dev/famousReorg_dec2026/checks/upOperatorDump.jl -- the src u + p cut operator (path of dev/japanTrench_dec2026 cut /
# tilt / trench, entry 2DsismoFreqIsoHetero) on a 20°-tilted sea floor, 24 × 20, dx 500 m, at 0.1 and 0.3 Hz, saved to
# UP_OUT: run on two roots (before / after a src step) and compare (28 Dec 2026, Claude-authored).
ROOT = ENV["FLEXOPT_ROOT"]; OUT = ENV["UP_OUT"]
Sys.isapple() && (using Metal)
include(joinpath(ROOT, "src", "batchFiles", "batchGPU.jl")); include(joinpath(ROOT, "src", "commonBatchs.jl"))
include(joinpath(ROOT, "src", "flexOPT.jl"))
using .commonBatchs, .flexOPT, SparseArrays, Serialization
const F = flexOPT
F.set_default_form!(:weak)
shape = (24, 20); dx = 500.0; θ = deg2rad(20)
ax = ntuple(a -> collect(0.0:shape[a]-1), 2)
ls = F.levelSetFromFunction(r -> (r[1] - 11.3) * sin(θ) + (r[2] - 9.6) * cos(θ), ax)
ρa = fill(2700.0, shape); μa = ρa .* 3000.0^2; λa = ρa .* (5200.0^2 - 2 * 3000.0^2)
itp = (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=1)
p = Dict{String,Any}("famousEquationType" => "2DsismoFreqIsoHetero", "Δ" => (1.0, 1.0), "orderBtime" => 1,
    "orderBspace" => 1, "pointsInSpace" => 3, "pointsInTime" => 1, "supplementaryOrder" => 2,
    "variationalForm" => :weak, "taylor_inverse_mode" => :weak_operator_optimized,
    "fieldItpl" => itp, "materItpl" => itp, "recipe_backend" => :cpu)
parts = F.FluidSolidCut.cutUPParts(F.makeOPTsemiSymbolic(p), F.CutCellScheme(p), ls, dx; λ = λa, μ = μa, ρ = ρa,
    ρf = 1020.0, cf = 1500.0)
res = Dict(f => F.FluidSolidCut.cutUPOperator(parts, 2π * f) for f in (0.1, 0.3))
serialize(OUT, res)
println("saved ", OUT, ": ", [(f, size(r[1]), nnz(r[1])) for (f, r) in res])
