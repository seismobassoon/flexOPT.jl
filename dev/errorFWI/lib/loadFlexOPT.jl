# dev/errorFWI/lib/loadFlexOPT.jl -- load flexOPT by include (src/ and helpers/ are only read).
using Symbolics
using KernelAbstractions: CPU
if !@isdefined(flexOPT)
    include(joinpath(EF_ROOT, "src", "commonBatchs.jl"))
    include(joinpath(EF_ROOT, "src", "flexOPT.jl"))
end
using .commonBatchs
using .flexOPT
flexOPT.set_default_form!(:weak)
include(joinpath(EF_ROOT, "helpers", "labEquations.jl"))
include(joinpath(EF_ROOT, "helpers", "famousOperators.jl"))   # famousOperator (read), recipeEngineHash
include(joinpath(EF_ROOT, "helpers", "exportRecipeJSON.jl"))  # recipeToDict
