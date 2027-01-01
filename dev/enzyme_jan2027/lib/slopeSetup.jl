try; @eval using flexOPT; catch; @eval using flexOPT; end
using Printf, LinearAlgebra, SparseArrays, StaticArrays, JLD2
flexOPT.commonBatchs.CACHE_ENABLED[] = false
for f in ("stencil", "richards", "jacobians", "slope"); include(joinpath(@__DIR__, f * ".jl")); end
include(joinpath(@__DIR__, "..", "..", "..", "helpers", "ghostFreeSurface.jl"))       # surfaceHeight: smooth z = h(x)
"Karakuni-dake profile: length and height above `base` [m], multiplied by `scale`."
function readProfile(scale=1.0; base)
    v = [parse.(Float64, split(l, ',')) for l in eachline(joinpath(@__DIR__, "karakuni_az240.csv")) if !startswith(l, '#')]
    x, a = first.(v), last.(v); f = surfaceHeight(scale .* x, scale .* (a .- base))
    return scale * x[end], f
end
