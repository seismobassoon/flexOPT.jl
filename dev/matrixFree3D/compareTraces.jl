# julia --project=. dev/matrixFree3D/compareTraces.jl ref.jld2 new.jld2 : max|Δu| / max|u| over all traces
using JLD2
ta = load(ARGS[1], "traces"); tb = load(ARGS[2], "traces")
m = 0.0; s = 0.0
for k in keys(ta), c in (:u1, :u2, :un)
    x = getproperty(ta[k], c); y = getproperty(tb[k], c)
    global m = max(m, maximum(abs.(x .- y))); global s = max(s, maximum(abs.(x)))
end
println("traces: ", length(ta), "  max|Δu|/max|u| = ", m / s)
