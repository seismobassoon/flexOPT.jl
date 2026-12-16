# helpers/cmame/opt2/opt2_equations.jl  (Claude-authored, 16 Dec 2026; does not modify src/)
#
# Loads flexOPT and adds three FIRST-ORDER equations to its gallery by method
# extension of `flexOPT.famousEquation` (the src/ file famousEquations.jl is untouched):
#
#   1DadvectionHomo     u' = f
#   1DadvectionHetero   (a(x) u)' = f
#   1DacousticFirstFreq first-order acoustics in the frequency domain, written with real
#                       coefficients: with q = i v,  iωρ v = -p' , iωK⁻¹ p = -v'  become
#                           ω ρ q + p' = f₁ ,   ω s p - q' = f₂      (s = 1/K)
#
# and a loader `opt2_recipe` that builds one recipe on the dimensionless grid Δ = 1.

import Pkg
const ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
Pkg.activate(ROOT; io=devnull)
using KernelAbstractions: CPU
using Printf, Symbolics, LinearAlgebra
include(joinpath(ROOT, "src", "batchFiles", "batchGPU.jl"))
include(joinpath(ROOT, "src", "commonBatchs.jl"))
include(joinpath(ROOT, "src", "planet1D.jl"))
include(joinpath(ROOT, "src", "flexOPT.jl"))
using .flexOPT: makeOPTsemiSymbolic
const x = commonBatchs.x          # the gallery's coordinate symbol
const ∂x = commonBatchs.∂x

function flexOPT.famousEquation(::Val{:eq_1DadvectionHomo})
    @variables u(x) f(x)
    exprs = ∂x(u)
    vars = 1
    fields = u
    coordinates = (x,)
    ∂, ∂² = commonBatchs.usefulPartials(coordinates)
    return exprs, fields, vars, f, f, f, coordinates, ∂, ∂²
end

function flexOPT.famousEquation(::Val{:eq_1DadvectionHetero})
    @variables a(x) u(x) f(x)
    exprs = ∂x(a * u)
    vars = a
    fields = u
    coordinates = (x,)
    ∂, ∂² = commonBatchs.usefulPartials(coordinates)
    return exprs, fields, vars, f, f, f, coordinates, ∂, ∂²
end

function flexOPT.famousEquation(::Val{:eq_1DacousticFirstFreq})
    @variables ρ(x) s(x) ω q(x) p(x)
    @variables f(x)[1:2]
    exprs = (ω * ρ * q + ∂x(p), ω * s * p - ∂x(q))
    fields = (q, p)
    vars = (ρ, s, ω)
    extexprs = (f[1], f[2])
    coordinates = (x,)
    ∂, ∂² = commonBatchs.usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extexprs, extexprs, coordinates, ∂, ∂²
end

"""
    opt2_recipe(eq, P, kind; exact=false)

kind = :FD  : strong form, collocation (orderBspace = -1)
kind = :OPT : natural weak form, hat test function (orderBspace = 1), centred on node ν
Both with supplementaryOrder = 0, Δ = 1, single-centre reconstruction of degree P-1.
"""
function opt2_recipe(eq, P, kind; exact=false)
    itpl = (ptsSpace=1, ptsTime=1, offsetSpace=(P - 1) / 2, offsetTime=0.0,
        YorderBspace=-1, YorderBtime=-1)
    fd = kind === :FD
    p = Dict{String,Any}("famousEquationType" => eq, "Δ" => (1.0,),
        "orderBtime" => 0, "orderBspace" => fd ? -1 : 1,
        "pointsInSpace" => P, "pointsInTime" => 1, "supplementaryOrder" => 0,
        "fieldItpl" => itpl, "materItpl" => itpl, "nuGeometryMode" => :middle,
        "taylorInverseMode" => :hierarchical_constrained, "recipe_backend" => CPU(),
        "variationalForm" => fd ? :strong : :weak)
    exact && (p["exactRational"] = true)
    return redirect_stdout(devnull) do
        makeOPTsemiSymbolic(p)["recette"]
    end
end
