# dev/geodynamica_dec2026/stages/geopoints.jl -- "from heterogeneous data to numerical media"
#
# One figure, six panels, everything read by src/ (GeoPoints, planet1D, imageReader, batchStagYY):
#   (a) map: a 2-D GeoPoints box across the Japan Trench (38.3°N, 144.3°E -> 140.6°E) and a 3-D box
#       around Asama, drawn on GMT earth_relief;
#   (b) the 2-D box filled from PREM + GMT topography/bathymetry (getParamsAndTopo, :planet1D):
#       air, water, rock; dashed: the WGS84 sea level in the box frame (Earth curvature, ~2 km);
#   (c) the same box with the NIED 3-D velocities (getParamsAndTopo, :NIED);
#   (d) planet1D radial models (Earth PREM/ak135/iasp91, Moon VPREMOON, Mars DWAK and EH45Tcold);
#   (e) a StagYY snapshot (P. Tackley, read by batchStagYY): lateral S-velocity anomaly
#       (panel taken from dev/new_Paul_models outputs);
#   (f) an image turned into a model (read2DimageModel: colours -> values, Marmousi picture).
# Cached: data/dev/geodynamica_dec2026/geopoints_<hash>.jld2 (sections and profiles).
!@isdefined(planet1D) && include(joinpath(flexopt_root, "src", "planet1D.jl"))
planet1D.configure_input!()
!@isdefined(GeoPoints) && include(joinpath(flexopt_root, "src", "GeoPoints.jl"))
using .GeoPoints: GeoPoint, constructLocalBox, getParamsAndTopo, read2DimageModel
import GMT
using FileIO

GEOP = (p1=(38.3, 144.3), p2=(38.3, 140.6), dx=2000.0, dz=1000.0, altMin=-82e3, altMax=3e3,
    topoKm=1.0, asama=(36.4063, 138.5231), asamaHalf=25e3,
    region=(136.0, 146.0, 34.5, 41.5), profiles=(:PREM, :ak135, :iasp, :vprem, :DWAKr, :EH45Tcold))

geopointsParams = Dict{String,Any}("stage" => "geopoints", "codeVersion" => CODE_VERSION["geopoints"], "geop" => GEOP)
devRedo!("geopoints", geopointsParams, GEO_CACHE_DIR, "geopoints")
geopointsResult = myProduceOrLoad(geopointsParams, GEO_CACHE_DIR, "geopoints") do cfg
    G = GEOP
    # ---- (d) radial models
    prof = Dict{String,Any}()
    for name in G.profiles
        m = try planet1D.getSet1Dmodel!(name) catch; nothing end
        m === nothing && (println("  planet1D: model $name could not be read, skipped"); continue)
        x, par = planet1D.compute1DseismicParamtersFromPolynomialCoefficients(m, 30)
        R = m.averagedPlanetRadiusInKilometer
        prof[string(name)] = Dict("depth" => R .* (1 .- x), "Vp" => par.Vpv, "Vs" => par.Vsv, "R" => R)
    end
    @eval planet1D my1DDSMmodel = getSet1Dmodel!(:PREM)          # back to PREM for the boxes
    # ---- (b), (c) the 2-D box
    p1 = GeoPoint(G.p1...); p2 = GeoPoint(G.p2...)
    t = @elapsed box = constructLocalBox(p1, p2, G.dx, G.dz, G.altMin, G.altMax)
    xs = [c.xz[1] for c in box.allGridsInCartesian[:, 1]]
    zs = [c.xz[2] for c in box.allGridsInCartesian[1, :]]
    seaZ = [zs[argmin(abs.([g.alt for g in box.allGridsInGeoPoints[i, :]]))] for i in eachindex(xs)]
    lonTop = [box.allGridsInGeoPoints[i, end].lon for i in eachindex(xs)]
    latTop = [box.allGridsInGeoPoints[i, end].lat for i in eachindex(xs)]
    t1 = @elapsed a = getParamsAndTopo(box.allGridsInGeoPoints, copy(box.effectiveRadii), G.topoKm; velocity_model=:planet1D)
    t2 = @elapsed b = getParamsAndTopo(box.allGridsInGeoPoints, copy(box.effectiveRadii), G.topoKm; velocity_model=:NIED)
    @printf("  section box %d × %d nodes (%.1f s); PREM+topo %.1f s, +NIED %.1f s\n", length(xs), length(zs), t, t1, t2)
    # ---- (a) Asama 3-D box corners (coarse: only its outline is drawn)
    pA = GeoPoint(G.asama...)
    boxA = constructLocalBox(pA, 5e3, 5e3, 5e3, -G.asamaHalf, G.asamaHalf, -G.asamaHalf, G.asamaHalf, 0.0, 0.0)
    gA = boxA.allGridsInGeoPoints[:, :, 1]
    ring = vcat(gA[:, 1], gA[end, :], reverse(gA[:, end]), reverse(gA[1, :]))
    Dict{String,Any}("prof" => prof, "xs" => xs, "zs" => zs, "seaZ" => seaZ, "lonTop" => lonTop, "latTop" => latTop,
        "VsA" => a.Vsv, "VpA" => a.Vpv, "rhoA" => a.ρ, "VsB" => b.Vsv, "VpB" => b.Vpv,
        "asamaLon" => [g.lon for g in ring], "asamaLat" => [g.lat for g in ring],
        "seconds" => (box=t, prem=t1, nied=t2))
end

let r = geopointsResult, G = GEOP
    fig = Figure(size=(1500, 1350), fontsize=13)
    # (a) map
    grd = GMT.grdcut("@earth_relief_01m", region=collect(G.region))
    top = fig[1, 1:4] = GridLayout()
    axA = Axis(top[1, 1], title="(a) GeoPoints boxes on the WGS84 ellipsoid", xlabel="longitude (°E)", ylabel="latitude (°N)",
        aspect=DataAspect())
    gx, gy, gz = collect(grd.x), collect(grd.y), Float64.(grd.z)
    gz = size(gz) == (length(gy), length(gx)) ? permutedims(gz) : gz          # (lon, lat)
    length(gx) == size(gz, 1) + 1 && (gx = gx[1:end-1]); length(gy) == size(gz, 2) + 1 && (gy = gy[1:end-1])
    hm = heatmap!(axA, gx, gy, gz, colormap=:oleron, colorrange=(-8000, 8000))
    lines!(axA, r["lonTop"], r["latTop"], color=:red, linewidth=3, label="2-D section box (b, c)")
    lines!(axA, r["asamaLon"], r["asamaLat"], color=:orange, linewidth=2.5, label="3-D box, Asama ±25 km")
    axislegend(axA, position=:lb, framevisible=true, labelsize=11)
    Colorbar(top[1, 2], hm, label="elevation (m)")
    # (b), (c) sections
    xs, zs = -r["xs"] ./ 1e3, r["zs"] ./ 1e3          # box x points west (p1 -> p2): plot east to the right
    ord = sortperm(xs); xs = xs[ord]
    for (k, (key, ttl)) in enumerate((("VsA", "(b) PREM + GMT topography/bathymetry (getParamsAndTopo, :planet1D)"),
            ("VsB", "(c) + NIED 3-D velocities where reliable (velocity_model = :NIED)")))
        ax = Axis(fig[1+k, 1:3], title=ttl, xlabel=(k == 2 ? "distance east of the section centre (km)   [west: Tohoku, east: Japan Trench]" : ""),
            ylabel="z (km)", limits=(extrema(xs)..., -60, 3))
        V = copy(r[key]); V[r["rhoA"] .< 0.01] .= NaN                # air blank
        V = V[ord, :]
        h = heatmap!(ax, xs, zs, V, colormap=:viridis, colorrange=(0, 5), nan_color=:white, lowclip=:navy)
        lines!(ax, xs, r["seaZ"][ord] ./ 1e3, color=:black, linestyle=:dash, linewidth=1.5, label="WGS84 sea level in the box frame")
        k == 1 && axislegend(ax, position=:rb, labelsize=11)
        Colorbar(fig[1+k, 4], h, label="Vs (km/s)   water: navy")
    end
    # (d) radial models
    gd = fig[4, 1:4] = GridLayout()
    axD = Axis(top[1, 3], title="(d) planet1D radial models", xlabel="velocity (km/s)", ylabel="depth (km)", yreversed=true)
    cols = Dict("PREM" => :black, "ak135" => :red, "iasp" => :blue, "vprem" => :gray50, "DWAKr" => :darkorange, "TAYAKr" => :darkorange, "DWThotCrust1r" => :darkorange, "EH45Tcold" => :purple)
    labs = Dict("PREM" => "Earth PREM", "ak135" => "Earth ak135", "iasp" => "Earth iasp91", "vprem" => "Moon VPREMOON", "DWAKr" => "Mars DWAK", "TAYAKr" => "Mars TAYAK", "DWThotCrust1r" => "Mars DWThot", "EH45Tcold" => "Mars EH45Tcold")
    for name in string.(G.profiles)
        haskey(r["prof"], name) || continue
        p = r["prof"][name]
        lines!(axD, p["Vp"], p["depth"], color=cols[name], label=labs[name])
        lines!(axD, p["Vs"], p["depth"], color=cols[name], linestyle=:dash)
    end
    axislegend(axD, position=:lb, labelsize=10)
    # (e) StagYY panel from dev/new_Paul_models
    svel = nothing
    for root in (flexopt_root, "/Users/nobuaki/Documents/Github/flexOPT")
        f = joinpath(root, "dev", "new_Paul_models", "outputs", "figures_G1m20_sb21", "03240_Svel.png")
        isfile(f) && (svel = load(f); break)
    end
    axE = Axis(gd[1, 1], title="(e) StagYY snapshot (P. Tackley): δVs, batchStagYY", aspect=DataAspect())
    hidedecorations!(axE); hidespines!(axE)
    if svel !== nothing
        H, W = size(svel)
        crop = svel[round(Int, 0.12H):round(Int, 0.92H), round(Int, 0.42W):round(Int, 0.71W)]
        image!(axE, rotr90(crop))
    end
    # (f) image -> model
    img = joinpath(flexopt_root, "dataInput", "model", "random", "marmousi.png")
    m = read2DimageModel(img, "jet"; min=1.5, max=5.5, showRecoveredImage=false, reverseOrNot=true)
    axF = Axis(gd[1, 2], title="(f) picture → model (read2DimageModel)", xlabel="pixel", ylabel="pixel", aspect=DataAspect())
    hf = heatmap!(axF, m, colormap=:jet, colorrange=(1.5, 5.5))
    Colorbar(gd[1, 3], hf, label="value (colour scale inverted)")
    colsize!(top, 3, Relative(0.4))
    rowsize!(fig.layout, 4, Relative(0.3))
    geoSave(fig, "geopoints_media")
end
