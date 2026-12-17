# dev/numericRecipe/profile.jl (Claude, 17 Dec 2026): where does makeOPTsemiSymbolic spend its time?
using flexOPT, Profile
include(joinpath(@__DIR__, "cases.jl"))
name = isempty(ARGS) ? "elastic2D_OPT5" : ARGS[1]
p = copy(cases[name]); p["recipeForm"] = :affine
flexOPT.makeOPTsemiSymbolic(cases["elastic2D_OPT3"])   # compile
Profile.init(n=10^8, delay=0.05)
@profile flexOPT.makeOPTsemiSymbolic(p)
open(joinpath(@__DIR__, "profile_$(name).txt"), "w") do io
    Profile.print(IOContext(io, :displaysize => (500, 250)); format=:flat, sortedby=:count, mincount=50, noisefloor=2)
end
