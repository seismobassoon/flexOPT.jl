# Three regions of different axes under a free surface, slightly tilted surfaces: shared by check_long.jl and cost_matrixfree.jl.
const PROPORTIONAL = true
include(joinpath(@__DIR__, "env.jl")); include(joinpath(@__DIR__, "cases.jl"))
include(joinpath(ROOT, "helpers", "regionalMatrixFree.jl")); using .RegionalMatrixFree
"`shape`: grid; the outer `margin` nodes are imposed (0) except under the free surface. P waves at Courant 0.3.
`fluids`: an ocean, two solids and a liquid core instead."
function layered(k, shape; visco, T=Float32, degree=2, margin=4, fluids=false, kw...)
    s = 0.3^2 / (17.5 / 1.25)
    bump(I) = 1 + 0.05 * sin(2π * I[1] / 23) * sin(2π * I[2] / 29) * sin(2π * I[3] / 31)
    smooth = [bump(I) for I in CartesianIndices(shape)]
    region(r) = (v(p) = s .* p .* smooth; d = r.d[1]; q = 0.1;                # Q of S waves about 100
        TIConstants(r.axis; A=v(r.p.A), C=v(r.p.C), F=v(r.p.F), L=v(r.p.L), N=v(r.p.N), ρ=r.ρ, D=visco ? (A=v(q * d.A), C=v(q * d.C), F=v(q * d.F), L=v(q * d.L), N=v(q * d.N)) : nothing))
    n3 = shape[3]; at(z) = [shape[1] / 2, shape[2] / 2, z]
    surfaces = [Surface(at(n3 - margin - 0.7), [0.02, 0.01, 1.0]), Surface(at(0.72n3), [0.05, -0.02, 1.0]), Surface(at(0.45n3), [-0.03, 0.04, 1.0])]
    fluids && (surfaces = [Surface(at(n3 - margin - 0.7), [0.02, 0.01, 1.0]), Surface(at(0.80n3), [0.05, -0.02, 1.0]), Surface(at(0.6n3), [-0.03, 0.04, 1.0]), Surface(at(0.3n3), [0.04, 0.03, 1.0])])
    liquid(f) = fluidConstants(κ=s .* f.ρ .* f.c^2 .* smooth, ρ=f.ρ)
    regions = fluids ? [liquid((ρ=0.4, c=0.95Vs)), region(upper), region(lower), liquid((ρ=1.8, c=1.8Vs))] : [region(upper), region(lower), region((; upper..., axis=(0.1, 0.9, 0.4)))]
    imposed = [any(i -> !(margin < Tuple(I)[i] <= shape[i] - margin), 1:2) || I[3] <= margin for I in CartesianIndices(shape)]
    rates = visco ? relaxationRates(2, 0.02, 0.2) : Float64[]      # rad per step
    matrixFreeOperator(k, regions, surfaces, rates, visco ? collect(weights) : Float64[]; shape, imposed, T, degree, kw...)
end
