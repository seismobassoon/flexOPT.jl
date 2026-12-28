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

"Sparse operator of a recipe on the grid of `models` (one array per material, spatial shape)."
function tiAssemble(recipe, models)
    tm = recipe["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
    pts = tm ? flexOPT.getModelPoints(models[1], ndims(models[1]), tm) : size(models[1])
    fam = (models=models, modelPoints=pts, Δ=ntuple(_ -> 1.0, ndims(models[1]) + tm), modelName="ti")
    num = numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe, "modelFam" => fam,
        "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing,
        "representation" => "matrixfree"))["numOperators"]
    return prepareLinearSystem(num)
end
