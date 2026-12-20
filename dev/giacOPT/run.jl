#!/usr/bin/env julia
# dev/giacOPT/run.jl  (Claude-authored, 18 Dec 2026)
# Builds the recipes of cases.jl with GiacOPT and compares them, exactly, with the
# src reference (outputs/ref_<case>.txt, written by reference.jl).
#
#   julia --project=dev/giacOPT dev/giacOPT/run.jl [case ...]          # check vs src
#   julia --project=dev/giacOPT dev/giacOPT/run.jl show <case>          # print A and Γ

include(joinpath(@__DIR__, "lib", "GiacOPT.jl"))
using .GiacOPT, Giac, Printf
include(joinpath(@__DIR__, "equations.jl"))
include(joinpath(@__DIR__, "cases.jl"))

const Q = Rational{BigInt}
caseByName(name) = only(c for c in CASES if c[1] == name)

function giacRecipe(name)
    _, eq, P, supp = caseByName(name)
    t = @elapsed r = GiacOPT.buildRecipe(EQUATIONS[eq], RecipeOptions(points=P, supplementaryOrder=supp))
    return r, t
end

function readReference(name)
    file = joinpath(@__DIR__, "outputs", "ref_$(name).txt")
    isfile(file) || return nothing
    ref = Dict{Tuple,Union{Q,Float64}}()
    for line in eachline(file)
        startswith(line, "#") && continue
        w = split(line)
        kind, j, i = w[1], parse(Int, w[2]), parse(Int, w[3])
        node = Tuple(parse.(Int, w[4:end-2])); a = parse(Int, w[end-1])
        v = w[end]
        ref[(kind, j, i, node, a)] = occursin(r"[.eE]", v) ? parse(Float64, v) :
            (occursin("//", v) ? Q(parse(BigInt, split(v, "//")[1]), parse(BigInt, split(v, "//")[2])) : Q(parse(BigInt, v)))
    end
    return ref
end

function check(name)
    r, t = giacRecipe(name)
    ref = readReference(name)
    nA = 0; nbad = 0; worst = 0.0; isfloat = false
    for a in 1:2
        A, Γ = evaluateRecipe(r, (k, idx) -> materialValue(k, idx, a))
        ref === nothing && continue
        for (kind, M) in (("A", A), ("G", Γ)), j in axes(M, 1), i in axes(M, 2), b in axes(M, 3)
            key = (kind, j, i, Tuple(r.nodes[b]), a)
            haskey(ref, key) || error("$name: no reference for $key")
            nA += 1
            rv = ref[key]
            if rv isa Float64
                # Float64 reference: relative to the largest coefficient of the recipe
                isfloat = true
                d = abs(Float64(M[j, i, b]) - rv); worst = max(worst, d)
                d > 1e-10 * max(1.0, abs(rv)) && (nbad += 1)
            elseif M[j, i, b] != rv
                nbad += 1; worst = max(worst, Float64(abs(M[j, i, b] - rv)))
            end
        end
    end
    tt = r.timings
    status = ref === nothing ? "no reference (run reference.jl)" :
        nbad == 0 ? (isfloat ? "AGREE with src Float64 ($nA coefficients, max |Δ| = $(round(worst, sigdigits=2)))" :
                              "IDENTICAL ($nA exact coefficients)") :
                    "DIFFERENT: $nbad / $nA, max |Δ| = $(round(worst, sigdigits=3))"
    @printf("%-20s Giac %6.1f s (taylor %.1f, moments %.1f, terms %.1f, assembly %.1f)  %s\n",
        name, t, tt["taylor"], tt["moments"], tt["terms"], tt["assembly"], status)
    return r
end

function show(name)
    r, _ = giacRecipe(name)
    c = r.ν
    for j in eachindex(r.A), i in eachindex(r.A[j])
        println("A[eq $j, $(r.pde.fields[i])]")
        for (b, node) in enumerate(r.nodes)
            println("  ", rpad(string(Tuple(node) .- Tuple(c)), 14), string(r.A[j][i][b]))
        end
    end
    for j in eachindex(r.Γ), k in eachindex(r.Γ[j])
        all(e -> string(e) == "0", r.Γ[j][k]) && continue
        println("Γ[eq $j, $(r.pde.sources[k])]")
        for (b, node) in enumerate(r.nodes)
            println("  ", rpad(string(Tuple(node) .- Tuple(c)), 14), string(r.Γ[j][k][b]))
        end
    end
    return r
end

if !isempty(ARGS) && ARGS[1] == "show"
    show(ARGS[2])
else
    for name in (isempty(ARGS) ? [c[1] for c in CASES] : ARGS)
        check(name)
    end
end
