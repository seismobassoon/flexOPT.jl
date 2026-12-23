# dev/errorFWI/lib/recipes.jl -- the operators compared here, all made by flexOPT.
#
# Notation: A u = Γ f (OPT, no mark), Ã ũ = Γ̃ f (conventional, less well approximated).
#
#   :OPT3     weak form, hat test function, supplementaryOrder 2, 3 points, 3 time levels
#             (:OPT3 = taylorInverseMode :hierarchical_constrained, default of flexOPT and cmame;
#             :OPT3w = :weak_operator_optimized, the one of helpers/famousOperators and most of dev/)
#   :OPT5w     as :OPT3w with 5 points in space (schemeParameters of dev/cutCells/env.jl)
#   :CONVbox  "FD3" of helpers/cmame/cmame_common.jl (cm_component_recipe(kind = :FD)): strong form,
#             orderBspace = orderBtime = -1, supplementaryOrder 0. The test function is a BOX on
#             [ν-1, ν+1] (helpers/cmame/outputs/SUMMARY.md), so this is not the textbook FD.
#   :CONVfd   the same recipe with the box narrowed to [ν-ε, ν+ε] (testIntegrationBounds):
#             collocation at the node, i.e. the textbook O(2,2) leapfrog up to O(ε²).
#
# Every recipe is divided by ΣΓ, so that ΣΓ = 1. Without this, the defect A ũ - Γ f put into the rows
# of Ã (Ã e = A ũ - Γ f) would have the wrong scale (ΣΓ = 4hΔt for the box, hΔt for the hat).
const EF_EPS = 1e-3

function efParams(equation, scheme::Symbol, Δ)
    scheme in (:OPT3, :OPT3w, :OPT5w, :CONVbox, :CONVfd) || error("unknown scheme $scheme")
    fd = scheme in (:CONVbox, :CONVfd)
    P5 = scheme === :OPT5w; inverse = scheme in (:OPT3w, :OPT5w) ? :weak_operator_optimized : :hierarchical_constrained
    itpl = (ptsSpace=1, ptsTime=1, offsetSpace=P5 ? 2.0 : 1.0, offsetTime=1.0, YorderBspace=-1, YorderBtime=-1)
    p = Dict{String,Any}("famousEquationType" => equation, "Δ" => Tuple(Float64.(Δ)),
        "orderBtime" => fd ? -1 : 1, "orderBspace" => fd ? -1 : 1,
        "pointsInSpace" => P5 ? 5 : 3, "pointsInTime" => 3, "supplementaryOrder" => fd ? 0 : 2,
        "fieldItpl" => itpl, "materItpl" => itpl, "nuGeometryMode" => :middle,
        "taylorInverseMode" => inverse, "variationalForm" => fd ? :strong : :weak,
        "recipeForm" => :symbolic)            # recipeToDict reads Symbolics coefficients
    scheme === :CONVfd && (p["testIntegrationBounds"] = ntuple(_ -> (2 - EF_EPS, 2 + EF_EPS), length(Δ)))
    return p
end

"Multiply every coefficient of a recipe Dict so that ΣΓ = 1; drop round-off terms."
function normaliseRecipe!(d; tol=1e-11)
    s = sum(t["c"] for e in d["rhs"] for t in e["terms"])
    for b in ("lhs", "rhs")
        big = maximum(abs(t["c"]) for e in d[b] for t in e["terms"]) / abs(s)
        for e in d[b]
            foreach(t -> (t["c"] /= s), e["terms"])
            filter!(t -> abs(t["c"]) > tol * big, e["terms"])
        end
        filter!(e -> !isempty(e["terms"]), d[b])
    end
    d["ΣΓraw"] = s
    return d
end

# materials do not depend on t, but the recipe names one value per space-time node:
# merge the monomials that only differ by the time offset of the material.
function mergeTimeCopies!(d)
    for b in ("lhs", "rhs"), e in d[b]
        acc = Dict{Any,Float64}()
        for t in e["terms"]
            k = Tuple(sort([(f[1], f[2] === nothing ? nothing : Tuple(f[2][1:end-1]), f[3]) for f in t["m"]]; by=string))
            acc[k] = get(acc, k, 0.0) + t["c"]
        end
        e["terms"] = Any[Dict("c" => c, "m" => Any[Any[v, o === nothing ? nothing : [o..., 0], p] for (v, o, p) in k])
                         for (k, c) in sort(collect(acc); by=string)]
    end
    return d
end

"Content hash of the src/ files that build recipes (same rule as helpers/famousOperators.jl)."
function efEngineHash()
    files = [joinpath(EF_ROOT, "src", "batchFiles", "batchSymbolics.jl")]
    for sub in ("motorsOPT", "compactSymbolicFunctions"), f in readdir(joinpath(EF_ROOT, "src", sub); join=true)
        endswith(f, ".jl") && push!(files, f)
    end
    bytes2hex(sha1(join(read.(sort(files), String))))[1:12]
end
const EF_ENGINE = efEngineHash()

"Textbook conservative finite differences for 2-D SH, -∇·(μ∇u) with the arithmetic mean of μ at the half cells, as a recipe (Δ = (1, 1, 0.5)); `:CONVcons`."
function conservativeRecipe()
    nb = ((1, 0), (-1, 0), (0, 1), (0, -1)); t(c, v, o=(0, 0)) = Dict{String,Any}("c" => c, "m" => Any[Any[v, [o..., 0], 1]]); L = Any[Dict{String,Any}("offset" => [0, 0, k], "terms" => Any[t(c, "ρ")]) for (k, c) in ((1, 4.0), (0, -8.0), (-1, 4.0))]
    push!(L[2]["terms"], t(2.0, "μ")); foreach(o -> push!(L[2]["terms"], t(0.5, "μ", o)), nb); for o in nb; push!(L, Dict{String,Any}("offset" => [o..., 0], "terms" => Any[t(-0.5, "μ"), t(-0.5, "μ", o)])); end
    foreach(e -> (e["expr"] = 1; e["field"] = 1), L)
    return Dict{String,Any}("lhs" => L, "rhs" => Any[Dict{String,Any}("offset" => [0, 0, 0], "expr" => 1, "field" => 1, "terms" => Any[Dict{String,Any}("c" => 1.0, "m" => Any[])])], "ΣΓraw" => 1.0)
end

function efRecipe(equation, scheme::Symbol, Δ; build=false)
    scheme === :CONVcons && (equation == "lab2D_SH_div" && Tuple(Δ) == (1.0, 1.0, 0.5) || error("CONVcons: 2-D SH only"); return merge(efRecipe(equation, :CONVfd, Δ), conservativeRecipe()))      # other keys (names, coordinates): those of CONVfd
    p = efParams(equation, scheme, Δ)
    key = bytes2hex(sha1(repr(sort(collect(p); by=first)) * EF_ENGINE * "v3"))[1:10]
    file = joinpath(EF_CACHE, "$(equation)_$(scheme)_$(key).jld2")
    isfile(file) && return JLD2.load(file, "d")
    build || error("$equation $scheme is not cached: julia --project=. dev/errorFWI/run.jl recipes")
    rt = copy(p); rt["recipe_backend"] = CPU()
    # integralWYYKK writes a report below pwd()/tmp: keep it inside dev/errorFWI; no data/ cache
    old = commonBatchs.CACHE_ENABLED[]
    commonBatchs.CACHE_ENABLED[] = false
    rec = try
        cd(() -> redirect_stdout(() -> flexOPT.makeOPTsemiSymbolic(rt), devnull), EF_CACHE)
    finally
        commonBatchs.CACHE_ENABLED[] = old
    end
    d = normaliseRecipe!(mergeTimeCopies!(recipeToDict(rec, p; name="$(equation)_$(scheme)")))
    jldsave(file; d)
    return d
end

"Coefficients Dict(offset => value) of a block (\"lhs\" or \"rhs\") for uniform materials."
uniformCoefficients(d, block, mat) = Dict(Tuple(e["offset"]) =>
    sum(t["c"] * prod((get(mat, b, 1.0)^p for (b, _, p) in t["m"]); init=1.0) for t in e["terms"]) for e in d[block])
