# helpers/cmame/timeW/timeW_equations.jl  (Claude-authored, 18 Dec 2026; does not modify src/)
#
# Owner (18 Dec, 01:43): "pour parler de W box … une équation qui contient la vitesse, genre
# advection en 2D plus temps … ou une équation qui mélange la vitesse et l'accélération".
# Adds, by method extension of flexOPT.famousEquation (src/ untouched), time-domain equations
# with a FIRST time derivative:
#   1DadvectionTime   ∂t u + c ∂x u = f
#   2DadvectionTime   ∂t u + cx ∂x u + cy ∂y u = f
#   1DtelegraphTime   ∂t² u + γ ∂t u − c2 ∂x² u = f     (damped wave: velocity + acceleration)
# and `timeW_recipe(eq, ncoord; Wspace, Wtime)` with W = :box (orderB = −1) or :hat (orderB = 1),
# strong form (the only form that admits the box), 3 points per dimension, Δ = 1.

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
const x, y, t = commonBatchs.x, commonBatchs.y, commonBatchs.t
const ∂x, ∂y, ∂t, ∂x², ∂t² = commonBatchs.∂x, commonBatchs.∂y, commonBatchs.∂t, commonBatchs.∂x², commonBatchs.∂t²

function flexOPT.famousEquation(::Val{:eq_1DadvectionTime})
    @variables c u(x, t) f(x, t)
    coordinates = (x, t)
    ∂, ∂² = commonBatchs.usefulPartials(coordinates)
    return ∂t(u) + c * ∂x(u), u, c, f, f, f, coordinates, ∂, ∂²
end

function flexOPT.famousEquation(::Val{:eq_2DadvectionTime})
    @variables cx cy u(x, y, t) f(x, y, t)
    coordinates = (x, y, t)
    ∂, ∂² = commonBatchs.usefulPartials(coordinates)
    return ∂t(u) + cx * ∂x(u) + cy * ∂y(u), u, (cx, cy), f, f, f, coordinates, ∂, ∂²
end

function flexOPT.famousEquation(::Val{:eq_1DtelegraphTime})
    @variables γ c2 u(x, t) f(x, t)
    coordinates = (x, t)
    ∂, ∂² = commonBatchs.usefulPartials(coordinates)
    return ∂t²(u) + γ * ∂t(u) - c2 * ∂x²(u), u, (γ, c2), f, f, f, coordinates, ∂, ∂²
end

const ORDERB = Dict(:box => -1, :hat => 1)

function timeW_recipe(eq, ncoord; Wspace=:hat, Wtime=:hat, exact=true)
    itpl = (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1)
    p = Dict{String,Any}("famousEquationType" => eq, "Δ" => Tuple(fill(1.0, ncoord)),
        "orderBtime" => ORDERB[Wtime], "orderBspace" => ORDERB[Wspace],
        "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => 0,
        "fieldItpl" => itpl, "materItpl" => itpl, "nuGeometryMode" => :middle,
        "recipe_backend" => CPU(), "variationalForm" => :strong)
    exact && (p["exactRational"] = true)
    return redirect_stdout(devnull) do
        makeOPTsemiSymbolic(p)["recette"]
    end
end

value_of(name, vals) = (for (k, v) in vals; occursin(k, name) && return v; end; error("no value for $name"))

"stencil (offset tuple => coefficient) of the lhs after substituting the material values (name pattern => value)"
function stencil(r, vals; part=:lhs)
    rep = Dict{Any,Any}()
    for s in vec(r.lhs.varM)
        rep[s isa Num ? s[] : s] = value_of(string(s), vals)
    end
    nodes = r.nodes[1]; c = nodes[r.centresIndices[1]]
    A = part === :lhs ? r.lhs.Ajiννᶜ : r.rhs.Γjiννᶜ
    out = Dict{Tuple,Any}()
    for (node, a) in zip(nodes, A[:, 1, 1, 1])
        v = Symbolics.value(Symbolics.substitute(a, rep))
        v = v isa Num ? Symbolics.value(v) : v
        out[Tuple(round.(Int, node .- c))] = v
    end
    return out
end
