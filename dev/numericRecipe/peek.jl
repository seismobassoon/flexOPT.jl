# dev/numericRecipe/peek.jl (Claude, 17 Dec 2026): profile the first `seconds` of a recipe build.
using flexOPT, Profile
include(joinpath(@__DIR__, "cases.jl"))
name = ARGS[1]; seconds = parse(Float64, ARGS[2])
p = copy(cases[name]); p["recipeForm"] = :affine
Profile.init(n=10^8, delay=0.02)
Profile.start_timer()
t = Threads.@spawn flexOPT.makeOPTsemiSymbolic(p)
t0 = time(); while !istaskdone(t) && time() - t0 < seconds; sleep(1); end
Profile.stop_timer()
println("done: ", istaskdone(t), " after ", round(time() - t0), " s")
open(joinpath(@__DIR__, "peek_$(name).txt"), "w") do io
    Profile.print(IOContext(io, :displaysize => (500, 250)); format=:flat, sortedby=:count, mincount=20, noisefloor=2)
end
exit()
