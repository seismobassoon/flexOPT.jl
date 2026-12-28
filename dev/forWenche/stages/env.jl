# dev/forWenche/stages/env.jl -- solver + kernel libs, model, systems (cached), measurement table
include(joinpath(flexopt_root, "dev", "spherical1DelasticKernel", "stages", "env.jl"))
include(joinpath(flexopt_root, "dev", "spherical1DelasticKernel", "codeVersions.jl"))
include(joinpath(@__DIR__, "..", "lib", "wencheKernels.jl"))
using CSV

"P-SV + SH systems (and the 1/Q, 1/Q² ones), cached; run step w0 once before any job array."
function weSystems(cfg, model; tag=cfg.model)
    params = Dict{String,Any}("stage" => "we_systems", "codeVersion" => "v1-2026-12-22", "model" => tag,
        "scheme" => cfg.scheme, "h" => cfg.h, "attenuation" => cfg.attenuation, "configs" => shConfigs,
        "equationRevisions" => EQUATION_REVISIONS)
    d = myProduceOrLoad(params, joinpath("dev", "forWenche"), "we_systems") do _
        gP = elasticRadialGrid(model; h=cfg.h, region=:all); gS = elasticRadialGrid(model; h=cfg.h, region=:outerSolid)
        kw = (scheme=cfg.scheme, configs=shConfigs, recipes=kerRecipes, label=cfg.scheme)
        Dict("psv" => elasticGlobalSystem(:PSV, model, gP; kw...), "sh" => elasticGlobalSystem(:SH, model, gS; kw...),
             "an" => cfg.attenuation ? (psv=anelasticSystems(:PSV, model, gP; kw...), sh=anelasticSystems(:SH, model, gS; kw...)) : nothing)
    end
    return (psv=d["psv"], sh=d["sh"], an=d["an"])
end

"Measurements grouped by event (order of the CSV kept)."
function weEvents(cfg, R)
    rows = collect(CSV.File(cfg.pairsFile; types=Dict(:event_id => String, :net => String, :sta => String, :component => String, :phase => String, :origin_time_utc => String, :group => String)))
    ev = Dict{String,Any}(); order = String[]
    for r in rows
        dep = Float64(r.evdp_km); cfg.depthStep > 0 && (dep = round(dep / cfg.depthStep) * cfg.depthStep)
        if !haskey(ev, r.event_id)
            push!(order, r.event_id)
            M = momentTensor(Float64.((r.Mrr_Nm, r.Mtt_Nm, r.Mpp_Nm, r.Mrt_Nm, r.Mrp_Nm, r.Mtp_Nm)) ./ 1e18)   # 1e25 dyn·cm
            ev[r.event_id] = (id=r.event_id, S=pointFromLatLon(R, dep, r.evla_deg, r.evlo_deg), M=M, rows=Any[], data=Any[])
        end
        e = ev[r.event_id]; push!(e.rows, r)
        push!(e.data, (Rcv=pointFromLatLon(R, 0.0, r.stla_deg, r.stlo_deg), comp=Symbol(r.component), t1=Float64(r.win_start_s), t2=Float64(r.win_end_s)))
    end
    return [ev[k] for k in order]
end

weModel = planet1D.getSet1Dmodel!(Symbol(CFG.model))
weR = weModel.averagedPlanetRadiusInKilometer
weVox = buildVoxels(CFG, weModel)
