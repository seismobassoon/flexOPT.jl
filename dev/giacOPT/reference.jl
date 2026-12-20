#!/usr/bin/env julia
# dev/giacOPT/reference.jl  (Claude-authored, 18 Dec 2026)
# Reference recipes from src (makeOPTsemiSymbolic, exactRational=true, Δ = 1, hat W,
# :hierarchical_constrained), evaluated exactly at the material values of cases.jl.
# Runs in the ROOT environment (Symbolics); src/ is only read.
#
#   julia --project=. dev/giacOPT/reference.jl [case ...]
# writes dev/giacOPT/outputs/ref_<case>.txt: "A|G j i node... a value"

import Pkg
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
# GIACOPT_REF_ENV: another environment with the root Project/Manifest (e.g. an instantiated
# copy, when the root manifest is out of sync); default: the root environment.
Pkg.activate(get(ENV, "GIACOPT_REF_ENV", ROOT))
using KernelAbstractions: CPU
using Symbolics
include(joinpath(ROOT, "src", "batchFiles", "batchGPU.jl"))
include(joinpath(ROOT, "src", "commonBatchs.jl"))
include(joinpath(ROOT, "src", "planet1D.jl"))
include(joinpath(ROOT, "src", "flexOPT.jl"))
using .flexOPT: makeOPTsemiSymbolic
include(joinpath(@__DIR__, "cases.jl"))

function srcRecipe(eq, P, supp)
    timeMarching = length(P) > 1 && eq in ("1DsismoTimeHomo", "2DacousticHomoTime", "1DsismoTime",
        "2DsismoTimeIsoHeteroSingleForceExplicit")
    Ps = P[1]
    itpl = (ptsSpace=1, ptsTime=1, offsetSpace=(Ps - 1) / 2, offsetTime=1, YorderBspace=-1, YorderBtime=-1)
    p = Dict{String,Any}("famousEquationType" => eq, "Δ" => Tuple(fill(1.0, length(P))),
        "orderBtime" => 1, "orderBspace" => 1, "pointsInSpace" => Ps,
        "pointsInTime" => timeMarching ? P[end] : 3, "supplementaryOrder" => supp,
        "fieldItpl" => itpl, "materItpl" => itpl, "nuGeometryMode" => :middle,
        "recipe_backend" => CPU(), "exactRational" => true)
    exact = true
    t = @elapsed r = try
        redirect_stdout(devnull) do
            makeOPTsemiSymbolic(p)["recette"]
        end
    catch err
        # exactRational rebuilds the Float64 moment integrals as fractions with
        # denominators ≤ 1e5; with high Taylor orders that fails: use Float64.
        @warn "exactRational failed, Float64 symbolic recipe instead" err
        exact = false
        p["exactRational"] = false; p["recipeForm"] = :symbolic
        redirect_stdout(devnull) do
            makeOPTsemiSymbolic(p)["recette"]
        end
    end
    return r, t, exact
end

function numberOf(x, exact)
    v = Symbolics.value(x isa Num ? x : Num(x))
    v isa Number || error("coefficient is not a number after substitution: $x")
    return exact ? Rational{BigInt}(v) : Float64(v)
end

selected = isempty(ARGS) ? [c[1] for c in CASES] : ARGS
mkpath(joinpath(@__DIR__, "outputs"))
for (name, eq, P, supp) in CASES
    name in selected || continue
    r, t, exact = srcRecipe(eq, P, supp)
    varM = r.lhs.varM; deps = r.lhs.CartesianDependencies
    R = CartesianIndices(Tuple(r.numbersOfTheSystem.numbersOfTheSystemL.pointsUsed))
    nodes = r.nodes[1]
    open(joinpath(@__DIR__, "outputs", "ref_$(name).txt"), "w") do io
        println(io, "# src makeOPTsemiSymbolic exactRational=true, $eq, points=$P, supp=$supp, $(exact ? "exact" : "float"), $(round(t, digits=1)) s")
        for a in 1:2
            rep = Dict{Any,Any}()
            for iVar in axes(varM, 1), k in axes(varM, 2)
                idx = Tuple((Tuple(R[k]) .- 1) .* deps[:, iVar] .+ 1)
                s = varM[iVar, k]
                rep[s isa Num ? Symbolics.value(s) : s] = materialValue(iVar, idx, a)
            end
            # rhs "materials": src builds symbols even for extvars = 1 (named 1₁, ...);
            # a numeric name stands for that number.
            for s in vec(r.rhs.varF), v in Symbolics.get_variables(s isa Num ? s : Num(s))
                m = match(r"^(?:var\")?([0-9]+)", string(v))
                m === nothing || (rep[v] = parse(Int, m.captures[1]))
            end
            A = r.lhs.Ajiννᶜ; G = r.rhs.Γjiννᶜ
            for j in axes(A, 3), i in axes(A, 2), b in axes(A, 1)
                v = numberOf(Symbolics.substitute(A[b, i, j, 1], rep), exact)
                println(io, "A $j $i $(join(Int.(nodes[b]), " ")) $a $v")
            end
            for j in axes(G, 3), k in axes(G, 2), b in axes(G, 1)
                v = numberOf(Symbolics.substitute(G[b, k, j, 1], rep), exact)
                println(io, "G $j $k $(join(Int.(nodes[b]), " ")) $a $v")
            end
        end
    end
    println("reference $name ($eq, P=$P, supp=$supp, $(exact ? "exact" : "Float64")): $(round(t, digits=1)) s")
end
