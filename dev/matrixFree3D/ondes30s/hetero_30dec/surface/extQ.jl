# ext.jl for the reference with Q
using Serialization; o(h) = joinpath(@__DIR__, "outputs", "sphereCMBQ_$h.jls"); a, b = deserialize(o("h2.0")), deserialize(o("h1.0")); serialize(o("ext"), merge(b, (; U=b.U .+ (b.U .- a.U) ./ 3)))
