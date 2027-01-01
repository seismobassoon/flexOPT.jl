# dev/enzyme_jan2027/assembly.jl -- time of the numerical assembly, as it is in src/ and with two small corrections
# tried here on a copy of the source in memory (src/ is not modified):
#   1. maskingField is an Array{Any}: every weight of every coupling is boxed -> Array{Float64};
#   2. reduce(vcat, generator) copies the growing vector for each chunk -> reduce(vcat, [..]) allocates once.
#   julia --project=. -t4 dev/enzyme_jan2027/assembly.jl 2      (or 3: recipe about 2 minutes)
try; @eval using flexOPT; catch; @eval using flexOPT; end
using Printf, KernelAbstractions
flexOPT.commonBatchs.CACHE_ENABLED[] = false
quiet(f) = redirect_stdout(f, devnull)
const D = parse(Int, get(ARGS, 1, "2"))
eq, n = D == 2 ? ("2DsismoTimeIsoHeteroSingleForce", 200) : ("3DelasticTimeIsoHetero", 24)
itpl = (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1)
rec = quiet(() -> makeOPTsemiSymbolic(Dict{String,Any}("famousEquationType" => eq, "Δ" => ntuple(_ -> 1.0, D + 1), "orderBtime" => 1,
    "orderBspace" => 1, "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => 2, "variationalForm" => :weak,
    "taylor_inverse_mode" => :weak_operator_optimized, "fieldItpl" => itpl, "materItpl" => itpl, "recipe_backend" => KernelAbstractions.CPU())))
models = [1 .+ 0.1 .* rand(ntuple(_ -> n, D)...) for _ in 1:3]
function assemble()
    fam = (models=models, modelPoints=getModelPoints(models[1], 3, rec["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching),
        Δ=ntuple(_ -> 1.0, D + 1), modelName="enzyme")
    numericalOperatorConstruction(Dict{String,Any}("optRec" => rec, "modelFam" => fam, "absorbingBoundaries" => nothing,
        "maskedRegionInSpace" => nothing, "boundaryConditions" => nothing, "representation" => "matrixfree"))["numOperators"].costfunctions.table
end
timed() = quiet(() -> (assemble(); GC.gc(); minimum(@elapsed(Base.invokelatest(assemble)) for _ in 1:4)))
t0 = timed(); before = quiet(assemble)
file = joinpath(pkgdir(flexOPT), "src", "fullyNumericalOPT", "makeCostFunctions.jl"); text = read(file, String)
fixes = ("maskingField=Array{Any,newD-1}" => "maskingField=Array{Float64,newD-1}",
    "reduce(vcat, (p[1] for p in parts); init=Int32[])" => "reduce(vcat, Vector{Int32}[p[1] for p in parts])",
    "reduce(vcat, (p[2] for p in parts); init=Int32[])" => "reduce(vcat, Vector{Int32}[p[2] for p in parts])",
    "reduce(vcat, (convert(Vector{valType}, p[3]) for p in parts); init=valType[])" => "reduce(vcat, Vector{valType}[p[3] for p in parts])")
for (label, set) in ("correction 1" => fixes[1:1], "corrections 1 + 2" => fixes)
    all(f -> occursin(f.first, text), set) || error("these corrections are already in src/ (branch claude/assembly-allocations): run this comparison on 4ddc1f1")
    Base.include_string(flexOPT, replace(text, set...), file)
    t = Base.invokelatest(timed); after = quiet(() -> Base.invokelatest(assemble))
    @printf("%d-D, %d^%d, %d couplings, %d threads: src %.3f s, %s %.3f s (x %.1f), same numbers: %s\n", D, n, D, length(before.vals),
        Threads.nthreads(), t0, label, t, t0 / t, before.rows == after.rows && before.cols == after.cols && before.vals == after.vals)
end
