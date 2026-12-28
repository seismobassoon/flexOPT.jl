# Load check of the 2.5-D Cartesian entries (no computation, Nobu 20 Dec 2026)
using flexOPT, Symbolics
include(joinpath(@__DIR__, "lib", "cartesian25DEquations.jl"))
for n in cartesian25DNames()
    e = flexOPT.famousEquation(Val(Symbol("eq_" * n)))
    ex = e[1] isa Tuple ? e[1] : (e[1],)
    println(rpad(n, 44), length(ex), " residual(s), fields ", e[2])
end
# k = 0 limit: U_y decouples (SH: ρü_y − ∂x(μ∂xU_y) − ∂z(μ∂zU_y))
e = flexOPT.famousEquation(Val(:eq_2p5DcartesianElasticTimeSingleForce))
k = only(filter(v -> string(v) == "k", collect(e[3])))
println("k = 0, U_y row: ", Symbolics.simplify(Symbolics.substitute(e[1][2], Dict(k => 0))))
