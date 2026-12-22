# dev/spherical1Delastic/checkStiffnessMass.jl (Claude, 22 Dec 2026, plan of N. Fuji): ω² out of the recipes.
#  (1) recipes: K + Ω²·M (affine stiffness and mass recipes, lib/stiffnessMass1D.jl) against the cached symbolic recipe
#      of the full equation (with ω), evaluated on random materials and random Ω, for SH, P-SV and fluid, OPT3 and OPT5,
#      interior and near-boundary (clippedFamily) recipes;
#  (2) basis matrices T, H0, Hk, HΛ of every zone (PREM, h = 10 km): new flexOPTZoneBasis vs the former one (full recipes);
#  (3) spectra of the 500 km example (OPT5 h = 10 km, Γ source, full l, f ≤ 0.01 Hz), new vs former.
#   julia --project=. -t 4 dev/spherical1Delastic/checkStiffnessMass.jl            (CHECK_PARTS=1,2,3)
include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))
DEV = (reload=false, redo=String[], full=false)
include(joinpath(flexopt_root, "dev", "spherical1Delastic", "stages", "env.jl"))
include(joinpath(flexopt_root, "dev", "spherical1Delastic", "stages", "configs.jl"))
include(joinpath(@__DIR__, "lib", "oldZoneBasis.jl"))
using Random, Printf, LinearAlgebra
parts = parse.(Int, split(get(ENV, "CHECK_PARTS", "1,2,3"), ","))
recipes = Dict{Any,Any}()
rel(a, b) = maximum(abs, a .- b) / max(maximum(abs, a), 1e-300)
worst = Dict{String,Float64}()
note!(k, v) = (worst[k] = max(get(worst, k, 0.0), v))

if 1 in parts
    rng = MersenneTwister(22)
    n = 31
    for kind in (:SH, :PSV, :fluid)
        nf = _nfields(kind); eqFull = _equationOf(kind); eqK, eqM = stiffnessMassEquations(kind)
        nv = kind === :SH ? 5 : kind === :PSV ? 11 : 4           # full vars, ω last
        for name in ("OPT3", "OPT5")
            cfg = only(filter(c -> c.name == name, shConfigs))
            nb = max(maximum(recipeOffsets(getRecipe!(recipes, cfg, eqK))), 1)
            cfgs = vcat([cfg], [nearBoundaryConfig(cfg; j=j) for j in 0:nb-1])
            for c in cfgs
                full = getRecipe!(recipes, c, eqFull); K = getRecipe!(recipes, c, eqK); M = getRecipe!(recipes, c, eqM)
                for trial in 1:3
                    mats = Any[0.5 .+ rand(rng, n) for _ in 1:nv-1]
                    Ω = 0.5 + 20rand(rng)
                    sets, keepK = stiffnessMassSets((T=vcat(mats, Ω), H0=vcat(mats, Ω), Hk=nothing, HΛ=nothing), kind)
                    Afull = flexOPTOperator(full, vcat(mats, Ω), nf)
                    Akm = flexOPTOperator(K, sets.H0, nf) .+ Ω^2 .* flexOPTOperator(M, sets.T, nf)
                    e = rel(Afull, Akm); note!("recipes", e)
                    trial == 1 && @printf("(1) %-5s %-28s Ω = %6.2f  max|A_full - (K + Ω²M)| / max|A_full| = %.2e\n", kind, c.name, Ω, e)
                end
            end
        end
    end
end

prem = planet1D.getSet1Dmodel!(:PREM); R = prem.averagedPlanetRadiusInKilometer
if 2 in parts
    for (kind, region) in ((:SH, :outerSolid), (:PSV, :all))
        grid = elasticRadialGrid(prem; h=10.0, region=region)
        for seg in grid.segments
            zk = seg.fluid ? :fluid : kind
            for name in ("OPT3", "OPT5")
                cfg = only(filter(c -> c.name == name, shConfigs))
                Bn = flexOPTZoneBasis(zk, cfg, recipes, prem, seg; configs=shConfigs, nearRows=:clippedFamily)
                Bo = oldFlexOPTZoneBasis(zk, cfg, recipes, prem, seg; configs=shConfigs, nearRows=:clippedFamily)
                for key in (:T, :H0, :Hk, :HΛ)
                    iszero(Bo[key]) && iszero(Bn[key]) && continue
                    note!("bases", rel(Bo[key], Bn[key]))
                end
            end
        end
    end
    @printf("(2) basis matrices T, H0, Hk, HΛ, every zone of PREM (h = 10 km), OPT3 and OPT5: max rel. difference %.2e\n", worst["bases"])
end

if 3 in parts
    cfg = only(filter(c -> c.name == "OPT5", shConfigs)); gamma = sourceGammaStencils(cfg; verbose=false)
    src = Dict("MT" => pointSource(M=(1.0, -0.3, -0.7, 0.6, -0.8, 0.4)))
    function spectra()
        kw = (scheme="OPT5", configs=shConfigs, recipes=recipes, label="OPT5 h=10", nearRows=:clippedFamily)
        psv = elasticGlobalSystem(:PSV, prem, elasticRadialGrid(prem; h=10.0, region=:all); kw...)
        sh = elasticGlobalSystem(:SH, prem, elasticRadialGrid(prem; h=10.0, region=:outerSolid); kw...)
        pointSourceSynthetics(psv, sh, R; rs_km=R - 500.0, sources=src, radial=(method=:gamma, p=sourceOrderOf("OPT5"), gamma=gamma),
                              fmax=0.01, lmaxOf=ω -> ceil(Int, ω * R / 2.5) + 250, verbose=false)["MT"]
    end
    new = spectra()
    # former path (full recipes): the a32eb8b function under its own name, same signature (overwrites the method)
    include_string(Main, replace(read(joinpath(@__DIR__, "lib", "oldZoneBasis.jl"), String),
                                 "function oldFlexOPTZoneBasis(" => "function flexOPTZoneBasis("))
    old = spectra()
    for c in (:ur, :uθ, :uφ)
        a = getproperty(old, c); b = getproperty(new, c); e = rel(a, b); note!("spectra", e)
        @printf("(3) %-3s max|u| = %.3e  max|former - new| = %.2e  (relative %.2e)\n", c, maximum(abs, a), maximum(abs, a .- b), e)
    end
end
println("worst: ", worst)
