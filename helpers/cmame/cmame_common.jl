#
# helpers/cmame/cmame_common.jl   (Claude-authored, Dec 2026; does not modify src/)
#
# Shared machinery for the CMAME benchmarks (Fuji & Duretz, OPT operators).
# Builds on helpers/runPoissonMixedTestFunction.jl, which itself includes
# scripts/runWavePeriodicFDvsOPT.jl (flexOPT loading, equations, material
# scenarios, manufactured solutions, periodic residual, compiled recipes).
#
# Default recipe options are those of makeOPTsemiSymbolic:
#   taylorInverseMode = :hierarchical_constrained, variationalForm = :weak
#   (= :natural_weak). FD references use variationalForm = :strong with the
#   box-car / collocation test (orderBspace = -1), which is not available in
#   the natural weak form.
# Recipes are built at the PHYSICAL grid spacing Δx for every resolution (the
# path of scripts/runWavePeriodicFDvsOPT.jl); the Δ=1 + rescale path of
# src/motorsOPT/nondimensionalisation.jl is compared separately (bench1D.jl).

include(joinpath(@__DIR__, "..", "runPoissonMixedTestFunction.jl"))

using SparseArrays
using Dates

const CM_OUT = joinpath(@__DIR__, "outputs")
mkpath(CM_OUT)

cm_log(msg) = (println(stderr, "[", Dates.format(now(), "HH:MM:SS"), "] ", msg); flush(stderr))

# ---------------------------------------------------------------- schemes
#
# kind :FD  -> strong form, collocation test (orderB = -1), supplementary 0
# kind :OPT -> natural weak form, hat (orderB = 1) or mixture of hats, supp. 2
# parts     -> [(spacings per space axis, weight)]; spacing a = hat on [ν-a, ν+a]

cm_scheme(name, P, kind; parts=nothing) = (; name, P, kind, parts)

function cm_mixture_parts(P, dimension)
    haskey(TF_WEIGHTS, P) || return nothing
    w = TF_WEIGHTS[P].w
    parts = Any[]
    for combo in Iterators.product(ntuple(_ -> (1, 2), dimension)...)
        push!(parts, (Tuple(combo), prod(w[a] for a in combo)))
    end
    return parts
end

# ---------------------------------------------------------------- recipes

function cm_component_recipe(equation, P, kind, dx; dt=nothing, spacings=nothing)
    d = equation.space_dimension
    has_time = equation.has_time
    deltas = has_time ? Tuple(vcat(fill(Float64(dx), d), Float64(dt))) :
        Tuple(fill(Float64(dx), d))
    itpl = (ptsSpace=1, ptsTime=1, offsetSpace=(P - 1) / 2,
        offsetTime=has_time ? 1.0 : 0.0, YorderBspace=-1, YorderBtime=-1)
    fd = kind === :FD
    params = Dict{String,Any}(
        "famousEquationType" => equation.equation,
        "Δ" => deltas,
        "orderBtime" => has_time ? (fd ? -1 : 1) : 0,
        "orderBspace" => fd ? -1 : 1,
        "pointsInSpace" => P,
        "pointsInTime" => has_time ? 3 : 1,
        "supplementaryOrder" => fd ? 0 : 2,
        "fieldItpl" => itpl,
        "materItpl" => itpl,
        "nuGeometryMode" => :middle,
        "taylorInverseMode" => :hierarchical_constrained,
        "recipe_backend" => CPU(),
        "variationalForm" => fd ? :strong : :weak,
    )
    # CMAME_EVEN_CENTRE=1: even P, test function centred on μ = ν + 1/2
    # (option evenPointsTestCentre of makeOPTsemiSymbolic, Dec 2026)
    if get(ENV, "CMAME_EVEN_CENTRE", "0") == "1" && iseven(P)
        params["evenPointsTestCentre"] = true
    end
    if spacings !== nothing && any(!=(1), spacings)
        knots = Any[something(hat_knots(P, a), collect(1:P)) for a in spacings]
        has_time && push!(knots, [1, 2, 3])
        params["trialFunctionRefPoints"] = length(knots) == 1 ? knots[1] : Tuple(knots)
    end
    return makeOPTsemiSymbolic(params)["recette"]
end

"Recipe of a scheme (mixtures assembled from their hat components)."
function cm_recipe(equation, scheme, dx; dt=nothing)
    if scheme.parts === nothing
        return cm_component_recipe(equation, scheme.P, scheme.kind, dx; dt)
    end
    recipes = [cm_component_recipe(equation, scheme.P, scheme.kind, dx; dt, spacings=s)
               for (s, _) in scheme.parts]
    return combine_recipes(recipes, [w for (_, w) in scheme.parts])
end

# quiet wrapper: the recipe constructor prints a lot (@show, reports)
function cm_quiet(f)
    out = Ref{Any}()
    redirect_stdout(devnull) do
        out[] = f()
    end
    return out[]
end

# ---------------------------------------------------------------- material mapping

CM_OMEGA_SH(d) = 0.8 * sqrt(BASE.mu / BASE.rho) * norm(FIELD_WAVE[1:d])

function cm_mapping(numeric, equation, scenario, centre, dx, dt; omega=nothing)
    d = equation.space_dimension
    mapping = Dict{Any,Any}()
    om = omega === nothing ? CM_OMEGA_SH(d) : omega
    for local_index in eachindex(numeric.offsets)
        offset = numeric.offsets[local_index]
        point = centre .+ [offset[j] * (j <= d ? dx : dt) for j in eachindex(offset)]
        rho, _ = material_value_gradient(scenario, :rho, point[1:d], d)
        mu, _ = material_value_gradient(scenario, :mu, point[1:d], d)
        lambda, _ = material_value_gradient(scenario, :lambda, point[1:d], d)
        velocity, _ = material_value_gradient(scenario, :velocity, point[1:d], d)
        kappa, _ = material_value_gradient(scenario, :kappa, point[1:d], d)
        for variable_index in axes(numeric.lhs_varm, 1)
            symbol = numeric.lhs_varm[variable_index, local_index]
            text = string(symbol)
            mapping[symbol] = occursin("ρ", text) ? rho :
                occursin("μ", text) ? mu :
                occursin("λ", text) ? lambda :
                (startswith(text, "v") || occursin("v(", text)) ? velocity :
                occursin("κ", text) ? kappa :
                occursin("ω", text) ? om : 1.0
        end
    end
    return mapping
end

# ---------------------------------------------------------------- predictions (moment theory)

"(constant-coefficient order, variable-coefficient order) of a hat/mixture OPT_P."
function cm_predicted(P, W; mass=false, qmax=12)
    nodes = defaultStencilNodes(P)
    mmax = 2 * length(nodes) + qmax + 2
    M = testFunctionMoments(W; mmax)
    cst = qmax + 1
    var = qmax + 1
    for q in 0:qmax
        rows = truncationRows(nodes, q; mmax, mass)
        for (ab, row) in rows
            iszero(sum(row .* M)) && continue
            var = min(var, q)
            isconst = ab isa Tuple && length(ab) == 2 && ab[1] == 0
            # mass rows (:mass, c, b): c ≥ 1 means variable ρ; constant ρ rows do not exist
            isconst && (cst = min(cst, q))
        end
        cst <= qmax && var <= qmax && break
    end
    return cst, var
end

function cm_W(P, parts)
    parts === nothing && return hatTestFunction(1)
    w = TF_WEIGHTS[P].w
    return mixTestFunctions(collect(w), [hatTestFunction(1), hatTestFunction(2)])
end

function cm_prediction_label(scheme; mass=false)
    scheme.kind === :FD && return scheme.P == 3 ? (2, 2) : scheme.P == 5 ? (4, 4) : (NaN, NaN)
    try
        return cm_predicted(scheme.P, cm_W(scheme.P, scheme.parts); mass)
    catch err
        cm_log("prediction failed for $(scheme.name): $(short_err(err))")
        return (NaN, NaN)
    end
end

# ---------------------------------------------------------------- I/O

function cm_write_csv(file, rows)
    isempty(rows) && return
    names = collect(keys(first(rows)))
    open(file, "w") do io
        println(io, join(string.(names), ","))
        for r in rows
            vals = map(names) do k
                v = hasproperty(r, k) ? getproperty(r, k) : missing
                v isa AbstractString ? "\"" * replace(v, "\"" => "'") * "\"" : string(v)
            end
            println(io, join(vals, ","))
        end
    end
end

function cm_orders(rows, keycols, errcol; ncol=:n)
    out = NamedTuple[]
    groups = Dict{Any,Vector{Int}}()
    for (i, r) in pairs(rows)
        push!(get!(groups, Tuple(getproperty(r, k) for k in keycols), Int[]), i)
    end
    orders = fill(NaN, length(rows))
    for idx in values(groups)
        sort!(idx; by=i -> getproperty(rows[i], ncol))
        for p in 2:length(idx)
            a, b = rows[idx[p-1]], rows[idx[p]]
            ea, eb = getproperty(a, errcol), getproperty(b, errcol)
            (isfinite(ea) && isfinite(eb) && ea > 0 && eb > 0) || continue
            orders[idx[p]] = log(ea / eb) / log(getproperty(b, ncol) / getproperty(a, ncol))
        end
    end
    return orders
end
