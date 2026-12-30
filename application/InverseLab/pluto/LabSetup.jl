# application/InverseLab/pluto/LabSetup.jl -- shared preamble of the flexOPT-based Pluto notebooks
# (02 to 07 and 10). Claude-authored; nothing in src/ is touched.
#
# Included at the top level of a notebook: activates flexOPT's environment, stacks a small
# environment next to the notebooks for the interface packages (PlutoUI, Plots), loads flexOPT
# as in dev/inverseLab_jan2027/run.jl, then the lab equations, the stored OPT recipes and
# InverseLabCore.jl. Returns `true` (notebooks use it as a dependency sentinel: LAB_READY).

import Pkg
if !@isdefined(FLEXOPT_DIR)
    FLEXOPT_DIR = get(ENV, "FLEXOPT_DIR", normpath(joinpath(@__DIR__, "..", "..", "..")))
end
let plotenv = joinpath(@__DIR__, "plotenv")
    Pkg.activate(plotenv; io=devnull)
    isfile(joinpath(plotenv, "Manifest.toml")) || Pkg.add(["PlutoUI", "Plots"]; io=devnull)
    Pkg.instantiate(; io=devnull)
    Pkg.activate(FLEXOPT_DIR; io=devnull)
    Pkg.instantiate(; io=devnull)
    plotenv in LOAD_PATH || push!(LOAD_PATH, plotenv)
end
using PlutoUI, Plots, SparseArrays, LinearAlgebra, Printf, Random, Statistics
gr(); default(fontfamily="sans-serif", titlefontsize=10, guidefontsize=9, legendfontsize=8)

include(joinpath(FLEXOPT_DIR, "dev", "common", "devBootstrap.jl"))
!isdefined(@__MODULE__, :commonBatchs) && include(joinpath(FLEXOPT_DIR, "src", "commonBatchs.jl"))
!isdefined(@__MODULE__, :backend) && include(joinpath(FLEXOPT_DIR, "src", "batchFiles", "batchGPU.jl"))
!isdefined(@__MODULE__, :flexOPT) && include(joinpath(FLEXOPT_DIR, "src", "flexOPT.jl"))
using .commonBatchs, .flexOPT
# the stored recipes were saved from scripts where these modules live in Main (Main.flexOPT…);
# Pluto puts them in its workspace module, so JLD2 would not find their types: alias them in Main
for n in (:commonBatchs, :flexOPT)
    isdefined(Main, n) || Core.eval(Main, :(const $n = $(getfield(@__MODULE__, n))))
end
flexOPT.set_default_form!(:weak)
include(joinpath(FLEXOPT_DIR, "helpers", "labEquations.jl"))
include(joinpath(FLEXOPT_DIR, "helpers", "famousOperators.jl"))
include(joinpath(FLEXOPT_DIR, "helpers", "exportRecipeJSON.jl"))
include(joinpath(@__DIR__, "InverseLabCore.jl"))

"Recipe of a lab equation as a Dict of monomials (stored recipe: nothing is rebuilt)."
labRecipe(pde, form; scheme="OPT3") = (nm = "lab2D_$(pde)_$(form)_$(scheme)";
    recipeToDict(famousOperator(nm), _famousParams(FAMOUS_OPERATOR_CATALOGUE[nm]...); name=nm))

"Material variable names of a recipe Dict (\"μ(x, z)\" → \"μ\"), as used by the model dictionaries."
labVars(RD) = [replace(v, r"\(.*\)\s*$" => "") for v in RD["vars"]]

true
