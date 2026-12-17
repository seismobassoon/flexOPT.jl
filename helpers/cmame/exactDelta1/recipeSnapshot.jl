#!/usr/bin/env julia
# helpers/cmame/exactDelta1/recipeSnapshot.jl  (Claude-authored, 16 Dec 2026)
# Default (Float64) recipes before/after adding the opt-in exact-rational mode of
# makeOPTsemiSymbolic: same cases as evenP/recipeSnapshot.jl plus the homogeneous
# Geller-Takeuchi equations. Compare with evenP/compareSnapshots.jl.
# Usage: julia --project=. helpers/cmame/exactDelta1/recipeSnapshot.jl <tag>
include(joinpath(@__DIR__, "..", "cmame_common.jl"))
using JLD2
tag = isempty(ARGS) ? "before" : ARGS[1]
cm_equation(id) = only(filter(e -> e.equation == id, EQUATIONS))
snap = Dict{String,Any}()
cases = Any[]
for eq in ("1DpoissonHetero", "1DsismoFreqHetero"), (name, P, kind) in
        (("FD3", 3, :FD), ("FD5", 5, :FD), ("OPT3", 3, :OPT), ("OPT5", 5, :OPT), ("OPT7", 7, :OPT))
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
# homogeneous GT95 / GT98 / TG2000 recipes as in scripts/compareTakeuchiGellerRecette.jl
gtitpl = (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1)
for (eqid, Δ, so) in (("1DsismoFreqHomo", (1.0,), 0), ("1DsismoFreqHomo", (1.0,), 2),
                      ("1DsismoTimeHomo", (1.0, 1.0), 0), ("1DsismoTimeHomo", (1.0, 1.0), 2),
                      ("2DacousticHomoTime", (1.0, 1.0, 1.0), 0))
    key = "$(eqid)_so$(so)"
    p = Dict{String,Any}("famousEquationType" => eqid, "Δ" => Δ, "orderBtime" => 1, "orderBspace" => 1,
        "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => so,
        "fieldItpl" => gtitpl, "materItpl" => gtitpl, "nuGeometryMode" => :middle, "recipe_backend" => CPU())
    try
        r = cm_quiet(() -> makeOPTsemiSymbolic(p)["recette"])
        snap[key] = (A=r.lhs.Ajiννᶜ, G=r.rhs.Γjiννᶜ)
        println(key, " ok")
    catch err
        println(key, " FAILED ", sprint(showerror, err)[1:min(end, 200)])
    end
end
jldsave(joinpath(@__DIR__, "snapshot_$(tag).jld2"); snap)
