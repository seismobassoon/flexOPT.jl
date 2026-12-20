# dev/geodynamica_dec2026/stages/env.jl
# Load src/ once per Julia session (after editing src/: restart Julia).
!@isdefined(commonBatchs) && include(joinpath(flexopt_root, "src", "commonBatchs.jl"))
using .commonBatchs
!@isdefined(backend) && include(joinpath(flexopt_root, "src", "batchFiles", "batchGPU.jl"))
!@isdefined(flexOPT) && include(joinpath(flexopt_root, "src", "flexOPT.jl"))
using .flexOPT
using CairoMakie, LinearAlgebra, SparseArrays, Statistics, Printf
using KernelAbstractions
CairoMakie.activate!(type="png")

GEO_CACHE_DIR = "dev/geodynamica_dec2026"

"Save a figure as outputs/<name>.png and .pdf (one clean figure per gallery item)."
function geoSave(fig, name)
    dir = DEV_OUTPUT_DIR[]
    mkpath(dir)
    for ext in ("png", "pdf")
        path = joinpath(dir, "$(name).$(ext)")
        for attempt in 1:4          # the disk sometimes times out on close (seen 3 times on 17 Dec): retry
            try
                save(path, fig; (ext == "png" ? (px_per_unit=2,) : ())...)
                break
            catch err
                (err isa SystemError && attempt < 4) || rethrow()
                println("  save $(path): ", sprint(showerror, err), " -- retry"); sleep(2)
            end
        end
        println("figure -> ", path)
    end
end

"""
OPT3 recipe parameters for a gallery equation (as dev/asama_dec2026 freq.jl and
dev/freeSurfacePlaneWave): Δ = 1 in every coordinate (scaled grid), 3 points,
hat test functions, supplementary order 2, hierarchical constrained Taylor inverse.
Equations without t get pointsInTime = 1.
"""
function geoRecipeParameters(equation; timeDomain=false)
    itpl = (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1,
        YorderBtime=(timeDomain ? -1 : 1))
    ch, _ = flexOPT.famousEquations(equation)
    nd = length(ch.coordinates)
    Dict{String,Any}("famousEquationType" => equation, "Δ" => ntuple(_ -> 1.0, nd),
        "orderBtime" => 1, "orderBspace" => 1, "pointsInSpace" => 3,
        "pointsInTime" => (timeDomain ? 3 : 1), "supplementaryOrder" => 2,
        "taylorInverseMode" => :hierarchical_constrained,
        "fieldItpl" => itpl, "materItpl" => itpl)
end

"OPT3 recipe, built once on the CPU and cached in data/semiSymbolic (as asama / japanTrench)."
function geoRecipe(equation; timeDomain=false)
    p = geoRecipeParameters(equation; timeDomain)
    cacheP = copy(p)
    cacheP["recipe_cache_version"] = 3
    cacheP["recipe_backend_name"] = "CPU"
    myProduceOrLoad(cacheP, "semiSymbolic", "geodynamica_$(equation)_OPT3") do rc
        runtime = Dict{String,Any}(rc)
        foreach(k -> pop!(runtime, k, nothing), ("hash_id", "recipe_cache_version", "recipe_backend_name"))
        runtime["recipe_backend"] = KernelAbstractions.CPU()
        makeOPTsemiSymbolic(runtime)
    end
end

"""
Sparse operators of a static / frequency recipe on a grid of the material `models`
(one array per entry of `vars`, in order). Returns (A, R): rows interleaved
(field, point), unknown columns blocked (point + Np (field-1)), R maps a force
given at every node (blocked as well) to the right-hand side.
"""
function geoAssemble(recipe, models; name="geo")
    fam = (models=models, modelPoints=size(models[1]), Δ=ntuple(_ -> 1.0, ndims(models[1])), modelName=name)
    num = numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe, "modelFam" => fam,
        "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing,
        "representation" => "matrixfree"))["numOperators"]
    lin = prepareLinearSystem(num)
    Tuple(lin.spaceShape) == size(models[1]) ||
        error("operator grid $(lin.spaceShape) differs from the model grid $(size(models[1]))")
    return (A=lin.A_unknown, R=lin.R_force, NField=lin.NField, shape=Tuple(lin.spaceShape))
end

"Replace the rows of `rowsNodes` (linear node indices, all fields) by identity: u = 0 there."
function geoPin(A, nodes, NField, Np)
    rows = Int[]; cols = Int[]
    for p in nodes, f in 1:NField
        push!(rows, (p - 1) * NField + f); push!(cols, p + (f - 1) * Np)
    end
    keep = trues(size(A, 1)); keep[rows] .= false
    D = spdiagm(0 => Float64.(keep))
    A2 = D * A + sparse(rows, cols, ones(length(rows)), size(A)...)
    return A2, rows
end
