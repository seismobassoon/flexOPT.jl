# helpers/cmame/evenP/compareSnapshots.jl  (Claude-authored): compare two recipeSnapshot files.
include(joinpath(@__DIR__, "..", "cmame_common.jl"))
using JLD2
a = load(ARGS[1], "snap"); b = load(ARGS[2], "snap")
same(x, y) = size(x) == size(y) && all(i -> isequal(x[i], y[i]) || string(x[i]) == string(y[i]), eachindex(x))
for k in sort(collect(keys(a)))
    ok = haskey(b, k) && same(a[k].A, b[k].A) && same(a[k].G, b[k].G)
    println(rpad(k, 40), ok ? "identical" : "DIFFERENT")
end
