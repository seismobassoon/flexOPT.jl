# helpers/exportRecipeJSON.jl -- write an OPT recipe as plain JSON for the browser (flexOPT Lab)
# (Claude-authored, Dec. 2026; nothing in src/ is touched).
#
# A recipe's coefficients Ajiννᶜ[ν′, field, expr, geometry] are polynomials in the material values
# at the nodes of the local stencil (μ₁ … μ_R, ρ₁ …, ω₁ …). The browser cannot read Symbolics, so
# every coefficient is written as a list of monomials:
#
#   {"expr":1, "field":1, "offset":[dx,dz,dt],
#    "terms":[{"c":0.0833, "m":[["μ",[0,1,0],1], ["ρ",[0,0,0],1]]}, ...]}
#
# meaning  row(expr) += Σ_terms c · Π (var at node offset)^power · field(at offset).
# Offsets are integers relative to the stencil centre, in the order of the recipe's coordinates
# (e.g. x, z, t). Only the interior geometry (configuration 1) is exported: the lab grids are
# rectangles with absorbing layers, no free surface.
#
#   exportRecipeJSON("lab2D_SH_div_OPT3"; to="application/Playground/web/operators")
#
# The JSON is small (a few kB to a few hundred kB) and is what the web lab loads.

using JSON, Symbolics

_baseAndIndex(s) = begin
    str = string(s)
    m = match(r"^(.*?)([₀₁₂₃₄₅₆₇₈₉]+)$", str)
    m === nothing && return (str, 0)
    digits = map(c -> Char(Int(c) - Int('₀') + Int('0')), collect(m.captures[2]))
    return (m.captures[1], parse(Int, String(digits)))
end

# stencil shape: pointsInSpace per space coordinate, pointsInTime for t
function _stencilShape(params, coordinates)
    pS = params["pointsInSpace"]; pT = params["pointsInTime"]
    return Tuple(string(c) == "t" ? pT : (pS isa Tuple ? pS[i] : pS) for (i, c) in enumerate(coordinates))
end

function _offsetOf(k, shape)
    R = CartesianIndices(shape)
    c = Tuple(R[k])
    return [c[i] - (shape[i] + 1) ÷ 2 for i in eachindex(shape)]
end

function _monomialTerms(c, shape)
    v = Symbolics.unwrap(c)
    if v isa Number
        iszero(v) && return Any[]
        return Any[Dict("c" => Float64(v), "m" => Any[])]
    end
    syms = Symbolics.get_variables(v)
    coeffs, residual = Symbolics.polynomial_coeffs(c, syms)
    iszero(Symbolics.unwrap(residual)) || error("coefficient is not a polynomial in the node values: $c")
    terms = Any[]
    for (mono, coef) in coeffs
        cf = Symbolics.unwrap(coef)
        cf isa Number || error("non-numeric coefficient $coef in $c")
        iszero(cf) && continue
        factors = Any[]
        for s in Symbolics.get_variables(mono)
            base, idx = _baseAndIndex(s)
            push!(factors, Any[base, idx == 0 ? nothing : _offsetOf(idx, shape), Symbolics.degree(mono, s)])
        end
        push!(terms, Dict("c" => Float64(cf), "m" => factors))
    end
    return terms
end

# Recipes built by the current engine (recipeForm = :affine) hold AffineCoefficientRecipe coefficients,
# already numbers: constant + Σ weight × (node value). Each weight is a one-factor monomial.
function _monomialTerms(c::flexOPT.AffineCoefficientRecipe, shape)
    terms = Any[]
    iszero(c.constant) || push!(terms, Dict("c" => Float64(c.constant), "m" => Any[]))
    for (s, w) in zip(c.vars, c.weights)
        iszero(w) && continue
        base, idx = _baseAndIndex(s)
        push!(terms, Dict("c" => Float64(w), "m" => Any[Any[base, idx == 0 ? nothing : _offsetOf(idx, shape), 1]]))
    end
    return terms
end

"""
    recipeToDict(recipe, params) -> Dict   (JSON-ready)

`params` = the Dict given to makeOPTsemiSymbolic (pointsInSpace/pointsInTime give the stencil shape).
"""
function recipeToDict(recipe, params; name="")
    rec = recipe["recette"]
    characteristics, _ = flexOPT.famousEquations(params["famousEquationType"])
    coordinates = characteristics.coordinates
    shape = _stencilShape(params, coordinates)
    function block(A)
        out = Any[]
        nP, nF, nE = size(A, 1), size(A, 2), size(A, 3)
        nP == prod(shape) || error("recipe has $nP local points, stencil shape $shape has $(prod(shape))")
        for e in 1:nE, f in 1:nF, p in 1:nP
            terms = _monomialTerms(A[p, f, e, 1], shape)
            isempty(terms) || push!(out, Dict("expr" => e, "field" => f, "offset" => _offsetOf(p, shape), "terms" => terms))
        end
        out
    end
    return Dict(
        "name" => name, "equation" => params["famousEquationType"],
        "coordinates" => string.(collect(coordinates)), "shape" => collect(shape),
        "Δ" => collect(params["Δ"]), "form" => string(rec.form),
        "fields" => string.(collect(characteristics.fields isa Tuple ? characteristics.fields : (characteristics.fields,))),
        "vars" => string.(collect(characteristics.vars isa Tuple ? characteristics.vars : (characteristics.vars,))),
        "lhs" => block(rec.lhs.Ajiννᶜ), "rhs" => block(rec.rhs.Γjiννᶜ),
        "provenance" => Dict("engineHash" => recipeEngineHash(), "gitCommit" => _gitCommit(), "exported" => string(now())))
end

function exportRecipeJSON(name::AbstractString; to=joinpath(@__DIR__, "..", "application", "Playground", "web", "operators"))
    recipe = famousOperator(name)
    equation, scheme, Δ = FAMOUS_OPERATOR_CATALOGUE[name]
    d = recipeToDict(recipe, _famousParams(equation, scheme, Δ); name=name)
    mkpath(to)
    file = joinpath(to, name * ".json")
    open(io -> JSON.print(io, d), file, "w")
    println(rpad(name, 40), lpad(string(round(filesize(file) / 1e3; digits=1)), 8), " kB  ", file)
    return file
end

# ---------------------------------------------------------------- applying an exported stencil in Julia
# Used by the checks (and as the reference for the JavaScript port): value of row `expr` at the
# centre for given field and material functions of the offset vector (in grid units).
function applyStencilDict(d, expr; field::Function, material::Dict{String,<:Function}, scalars=Dict{String,Float64}())
    total = 0.0
    for e in d["lhs"]
        e["expr"] == expr || continue
        uval = field(e["field"], Float64.(e["offset"]))
        for t in e["terms"]
            v = t["c"]
            for (base, off, pow) in t["m"]
                v *= (off === nothing ? scalars[base] : material[base](Float64.(off)))^pow
            end
            total += v * uval
        end
    end
    return total
end
