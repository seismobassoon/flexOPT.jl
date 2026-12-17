#!/usr/bin/env julia
# helpers/cmame/evenP/recipeSnapshot.jl  (Claude-authored, Dec 2026)
# Builds recipes without cache and saves their lhs/rhs coefficient arrays, so that
# src/ changes can be checked to leave them bit-identical.
# Usage: julia --project=. helpers/cmame/evenP/recipeSnapshot.jl <tag>
include(joinpath(@__DIR__, "..", "cmame_common.jl"))
using JLD2
tag = isempty(ARGS) ? "before" : ARGS[1]
cm_equation(id) = only(filter(e -> e.equation == id, EQUATIONS))
snap = Dict{String,Any}()
cases = Any[]
for eq in ("1DpoissonHetero", "1DsismoFreqHetero"), (name, P, kind) in
        (("FD3", 3, :FD), ("FD5", 5, :FD), ("OPT2", 2, :OPT), ("OPT3", 3, :OPT),
         ("OPT4", 4, :OPT), ("OPT5", 5, :OPT), ("OPT7", 7, :OPT))
    push!(cases, (eq, name, P, kind, nothing))
end
for eq in ("1DpoissonHetero", "1DsismoFreqHetero"), P in (5, 7), (s, _) in cm_mixture_parts(P, 1)
    push!(cases, (eq, "OPT$(P)part$(s)", P, :OPT, s))
end
push!(cases, ("2DacousticTime", "OPT3", 3, :OPT, nothing))
for (eqid, name, P, kind, s) in cases
    eq = cm_equation(eqid)
    dt = eq.has_time ? 0.05 : nothing
    key = "$(eqid)_$(name)"
    try
        r = cm_quiet(() -> cm_component_recipe(eq, P, kind, 0.1; dt, spacings=s))
        snap[key] = (A=r.lhs.Ajiννᶜ, G=r.rhs.Γjiννᶜ)
        println(key, " ok")
    catch err
        println(key, " FAILED ", sprint(showerror, err)[1:min(end, 200)])
    end
end
jldsave(joinpath(@__DIR__, "snapshot_$(tag).jld2"); snap)
