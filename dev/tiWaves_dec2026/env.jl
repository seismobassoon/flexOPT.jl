# Loads src/ and the recipe helpers (OPT3 by default, as dev/geodynamica_dec2026/stages/env.jl).
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(ROOT, "src", "commonBatchs.jl")); using .commonBatchs
include(joinpath(ROOT, "src", "batchFiles", "batchGPU.jl"))
include(joinpath(ROOT, "src", "flexOPT.jl")); using .flexOPT
include(joinpath(ROOT, "helpers", "transverseIsotropy.jl")); using .TransverseIsotropy
using LinearAlgebra, SparseArrays, Printf, KernelAbstractions

"OPT recipe on the grid Δ = 1; points = 3 (OPT3) or 5 (OPT5, hat W)."
function tiRecipe(equation; points=3)
    ch, _ = flexOPT.famousEquations(equation)
    timeDomain = any(c -> string(c) == "t", ch.coordinates)
    itpl = (ptsSpace=1, ptsTime=1, offsetSpace=(points - 1) / 2, offsetTime=1, YorderBspace=-1,
        YorderBtime=(timeDomain ? -1 : 1))
    p = Dict{String,Any}("famousEquationType" => equation, "Δ" => ntuple(_ -> 1.0, length(ch.coordinates)),
        "orderBtime" => 1, "orderBspace" => 1, "pointsInSpace" => points,
        "pointsInTime" => (timeDomain ? 3 : 1), "supplementaryOrder" => 2,
        "taylorInverseMode" => :hierarchical_constrained, "fieldItpl" => itpl, "materItpl" => itpl,
        "recipe_backend" => KernelAbstractions.CPU())
    return makeOPTsemiSymbolic(p), ch
end

"Sparse operator of a recipe on the grid of `models` (one array per material; numbers for a \"Homo\" entry, with `shape`)."
function tiAssemble(recipe, models; shape=size(models[1]))
    tm = recipe["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
    pts = tm ? flexOPT.getModelPoints(zeros(shape), length(shape), tm) : shape
    fam = (models=models, modelPoints=pts, Δ=ntuple(_ -> 1.0, length(shape) + tm), modelName="ti")
    num = numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe, "modelFam" => fam,
        "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing,
        "representation" => "matrixfree"))["numOperators"]
    return prepareLinearSystem(num)
end

using Serialization
"""
Elastic recipe (OPT3, time domain) and its cut-cell scheme, N = 2 or 3. The 3-D recipe takes minutes:
it is kept in dev/tiWaves_dec2026/outputs. Delete that file after any change of src/motorsOPT.
"""
function elasticSetup(N)
    name = N == 2 ? "2DelasticPSVTimeAnisoHetero" : "3DelasticTimeAnisoHetero"
    file = joinpath(mkpath(joinpath(@__DIR__, "outputs")), "recipe_$(name)_$(VERSION).jls")
    ch, _ = flexOPT.famousEquations(name)
    if !isfile(file)
        itpl = (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1)
        scheme = flexOPT.CutCellScheme(Dict{String,Any}("famousEquationType" => name, "Δ" => ntuple(_ -> 1.0, N + 1),
            "orderBtime" => 1, "orderBspace" => 1, "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => 2,
            "taylorInverseMode" => :hierarchical_constrained, "fieldItpl" => itpl, "materItpl" => itpl))
        serialize(file, (tiRecipe(name)[1], scheme))
    end
    recipe, scheme = deserialize(file)
    return recipe, ch, scheme
end
