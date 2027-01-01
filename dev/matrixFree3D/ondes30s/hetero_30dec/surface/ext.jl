# Richardson extrapolation of the spherical reference in its step (second order): h = 2 and 1 km
using Serialization; o(h) = joinpath(@__DIR__, "outputs", "sphereCMB_$h.jls"); a, b = deserialize(o("h2.0")), deserialize(o("h1.0")); serialize(o("ext"), merge(b, (; U=b.U .+ (b.U .- a.U) ./ 3)))
