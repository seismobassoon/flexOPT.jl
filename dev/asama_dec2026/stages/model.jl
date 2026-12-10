# dev/asama_dec2026/stages/model.jl -- STEP 1c: three material models on the box (cached)
#
#   A = iasp91:   getParamsAndTopo(geoBox, radii, precision; velocity_model=:planet1D) with
#                 planet1D set to :iasp (env.jl). Every node reads ρ, Vp, Vs, Qμ, Qκ of iasp91
#                 at its effective radius; nodes above the DEM become air.
#   B = A + CRUST1.0: solid nodes above the (interpolated) CRUST1.0 Moho take the
#                 Vp, Vs, ρ of their CRUST1.0 layer (crust1.jl). The 1° layering is HUNG
#                 FROM THE TRUE SURFACE: CRUST1.0's own top is a 1° average (0.9 km at Asama,
#                 the summit is at 2.5 km), so every boundary is shifted by (h_true − top_CRUST)
#                 (as SPECFEM3D_GLOBE stretches its crust under the topography).
#   C = B + NIED: GeoPoints.apply_nied_velocity_model! replaces Vp, Vs where the NIED
#                 3-D model is reliable (confidence ≤ 0.8). ρ and Q stay from B / iasp91.
# Point sampling (no sub-cell averaging). Then, not cached: the model the waves see
# (MODEL_FOR_WAVES): Vs ≥ VS_MIN_SOLID, Vp/Vs ≥ VP_OVER_VS_MIN, and every column extended
# upwards from its top solid node, because with cut cells the free surface is decided by the
# level set of the true topography (surface.jl), not by the model's air cells.

modelParams = Dict{String,Any}("stage" => "model", "codeVersion" => CODE_VERSION["model"],
    "centre" => ASAMA, "axis" => BOX_AXIS_AZIMUTH, "half" => BOX_HALF_WIDTH, "dx" => dx,
    "altMin" => altMin, "altMax" => altMax, "planet1D" => string(planet1D.DEFAULT_1D_MODEL[]),
    "topoPrecisionKm" => TOPO_PRECISION_KM, "air" => AIR,
    "nied" => nied_velocity_source_key(niedVelocitySource), "niedConfidenceMax" => NIED_CONFIDENCE_MAX)
devRedo!("model", modelParams, ASAMA_CACHE_DIR, "model")
println("model cache: ", devCacheFile(modelParams, ASAMA_CACHE_DIR, "model"))

modelResult = myProduceOrLoad(modelParams, ASAMA_CACHE_DIR, "model") do c
    # ---- A: iasp91 + topography (air above the DEM)
    a = getParamsAndTopo(geoBox, copy(box.effectiveRadii), TOPO_PRECISION_KM;
        VpAir=AIR.vp, ρAir=AIR.ρ, velocity_model=:planet1D)
    air = a.ρ .<= 0.01
    A = Dict("ρ" => copy(a.ρ), "Vp" => copy(a.Vpv), "Vs" => copy(a.Vsv))
    # ---- B: + CRUST1.0 (one interpolated profile per column)
    B = Dict(k => copy(v) for (k, v) in A)
    crustLayer = zeros(Int8, Nx, Ny, Nz)
    mohoKm = zeros(Nx, Ny)
    for j in 1:Ny, i in 1:Nx
        g = geoBox[i, j, end]
        pr = crust1Profile(g.lat, g.lon)
        shiftKm = surfaceAt(xBox[i], yBox[j]) / 1e3 - pr.tops[1]     # hang the layers from the true surface
        mohoKm[i, j] = -(pr.tops[9] + shiftKm)
        for k in 1:Nz
            air[i, j, k] && continue
            s = crust1Sample(pr, geoBox[i, j, k].alt / 1e3 - shiftKm)
            isnothing(s) && continue
            B["Vp"][i, j, k] = s.vp; B["Vs"][i, j, k] = s.vs; B["ρ"][i, j, k] = s.rho
            crustLayer[i, j, k] = s.layer
        end
    end
    # ---- C: + NIED where reliable (NIED depths start at its top: clamp points above it)
    nied = load_nied_velocity_model(; source=niedVelocitySource)
    niedTop = -minimum(nied.depth_km) * 1e3                 # altitude of NIED's shallowest level (m)
    geoClamped = [p.alt > niedTop ? GeoPoint(p.lat, p.lon; alt=niedTop) : p for p in geoBox]
    C = (ρ=copy(B["ρ"]), Vpv=copy(B["Vp"]), Vph=copy(B["Vp"]), Vsv=copy(B["Vs"]), Vsh=copy(B["Vs"]))
    nf = GeoPoints.apply_nied_velocity_model!(C, geoClamped; source=niedVelocitySource,
        confidence_max=NIED_CONFIDENCE_MAX, outside=:planet1D, low_confidence=:planet1D)
    for (k, v) in pairs(C)                                   # air stays air
        k === :ρ ? (v[air] .= AIR.ρ) : (v[air] .= (k in (:Vpv, :Vph) ? AIR.vp : 0.0))
    end
    Dict{String,Any}("A" => A, "B" => B, "C" => Dict("ρ" => C.ρ, "Vp" => C.Vpv, "Vs" => C.Vsv),
        "Qμ" => a.Qμ, "Qκ" => a.Qκ, "air" => air, "crustLayer" => crustLayer, "mohoKm" => mohoKm,
        "niedMask" => Array(nf.nied_mask) .& .!air, "niedTopKm" => niedTop / 1e3)
end
airModel = BitArray(modelResult["air"])
QμModel, QκModel = modelResult["Qμ"], modelResult["Qκ"]
niedMask = BitArray(modelResult["niedMask"])
models = Dict(name => modelResult[name] for name in ("A", "B", "C"))
MODEL_TITLES = Dict("A" => "A: iasp91", "B" => "B: iasp91 + CRUST1.0", "C" => "C: iasp91 + CRUST1.0 + NIED")
solidModel = .!airModel
@printf("model: %.1f %% solid; NIED used on %.1f %% of the solid nodes; CRUST1.0 Moho %.1f-%.1f km\n",
    100count(solidModel) / length(solidModel), 100count(niedMask) / count(solidModel),
    extrema(modelResult["mohoKm"])...)
for name in ("A", "B", "C")
    m = models[name]
    @printf("   %-28s Vp %.2f-%.2f, Vs %.2f-%.2f km/s, ρ %.2f-%.2f g/cm³\n", MODEL_TITLES[name],
        extrema(m["Vp"][solidModel])..., extrema(m["Vs"][solidModel])..., extrema(m["ρ"][solidModel])...)
end

# ---------------------------------------------------------------- the model the waves see
let m = models[string(MODEL_FOR_WAVES)]
    global vpW = copy(m["Vp"]); global vsW = copy(m["Vs"]); global rhoW = copy(m["ρ"])
end
nClamp = count(solidModel .& (vsW .< VS_MIN_SOLID))
vsW[solidModel] .= max.(vsW[solidModel], VS_MIN_SOLID)
vpW[solidModel] .= max.(vpW[solidModel], VP_OVER_VS_MIN .* vsW[solidModel])
topSolid = [something(findlast(@view solidModel[i, j, :]), 0) for i in 1:Nx, j in 1:Ny]
all(>(0), topSolid) || error("a column has no solid node")
for j in 1:Ny, i in 1:Nx                  # columns extended upwards (the void is decided by φ)
    k = topSolid[i, j]
    vpW[i, j, k+1:end] .= vpW[i, j, k]; vsW[i, j, k+1:end] .= vsW[i, j, k]; rhoW[i, j, k+1:end] .= rhoW[i, j, k]
end
vpMaximum = maximum(vpW)                  # km/s
waveModelHash = string(hash((vpW, vsW, rhoW)); base=16)
@printf("waves: model %s, %d solid nodes raised to Vs = %.1f km/s; Vp max %.2f km/s\n",
    MODEL_FOR_WAVES, nClamp, VS_MIN_SOLID, vpMaximum)
