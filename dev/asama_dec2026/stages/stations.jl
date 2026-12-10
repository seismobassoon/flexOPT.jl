# dev/asama_dec2026/stages/stations.jl -- STEP 2: Hi-net stations, surface normals, ZNE
#
# 1. Station list: src/seismicStations.jl `fetch_nied_stations(network=:HiNet)` reads NIED's
#    public station CSV (no login; waveforms need one). Cached once (data/dev/asama_dec2026).
# 2. Surface normal at every Hi-net station of Japan from the DEM (earth_relief_15s,
#    ≈ 450 m): n = (−∂e/∂E, −∂e/∂N, 1)/|…| in the local East-North-Up frame; tilt and
#    downslope azimuth. For the stations in the box also from the 90 m DEM at several
#    baselines (NORMAL_SCALES): the normal depends on the scale you look at.
# 3. Rotation of the simulated displacement (box components x, y, z) to Z, N, E at each
#    station:  u_ZNE = [U'; N'; E'] · R_box · u_xyz,  with (E, N, U) = GeoPoints.enuBasis at
#    the station (U = ellipsoid normal = the vertical of a seismometer) and R_box the box axes
#    in ECEF. The box z axis is the GEOCENTRIC radius at the summit, so even there Z ≠ z by
#    0.19°, and away from the summit the frame also turns (meridian convergence).
#    The topographic normal is NOT the Z of ZNE: a borehole seismometer is levelled to
#    gravity. The normal is what the free surface sees (traction-free along n), the frame
#    of the cut-cell geometry, and what u_n (normal motion) is projected on.
# 4. Receivers of the runs (`receivers`): the Hi-net sensors in the box (at their borehole
#    depth, ZNE) + surface lines E-W and N-S through the summit (box components).

# ---------------------------------------------------------------- 1. the list
stationParams = Dict{String,Any}("stage" => "hinet", "listDate" => "2026-12-09")   # bump the date to refetch
hinetAll = myProduceOrLoad(stationParams, ASAMA_CACHE_DIR, "hinet") do c
    Dict{String,Any}("stations" => fetch_nied_stations(; network=:HiNet, active_only=true))
end["stations"]
println("Hi-net: ", length(hinetAll), " active stations")

# ---------------------------------------------------------------- 2a. normals of ALL Hi-net stations (15 s DEM)
"Normal (ENU), tilt (°) and downslope azimuth (° from N) from a DEM interpolator at baseline s (m)."
function demNormal(itp, lat, lon, s)
    R = 6.371e6
    δlat = rad2deg(s / R); δlon = rad2deg(s / (R * cosd(lat)))
    eE = (itp(lon + δlon, lat) - itp(lon - δlon, lat)) / 2s
    eN = (itp(lon, lat + δlat) - itp(lon, lat - δlat)) / 2s
    n = normalize(SVector(-eE, -eN, 1.0))
    return (n=n, tilt=acosd(n[3]), downslope=mod(atand(-eE, -eN), 360))
end
normalsAll = let
    lats = [s.latitude for s in hinetAll]; lons = [s.longitude for s in hinetAll]
    dem = demGrid(minimum(lons) - 0.1, maximum(lons) + 0.1, minimum(lats) - 0.1, maximum(lats) + 0.1, 1.0)   # 1.0 km -> @earth_relief_15s
    [demNormal(dem.itp, s.latitude, s.longitude, 450.0) for s in hinetAll]
end
let dir = joinpath(DEV_OUTPUT_DIR[], DEV_STEP[]); mkpath(dir)
    open(joinpath(dir, "hinet_normals_all.csv"), "w") do io
        println(io, "station,name,lat,lon,ground_m,sensor_m,nE,nN,nU,tilt_deg,downslope_az_deg")
        for (s, nm) in zip(hinetAll, normalsAll)
            @printf(io, "%s,%s,%.4f,%.4f,%.1f,%.2f,%.5f,%.5f,%.5f,%.2f,%.1f\n", s.station, s.name, s.latitude,
                s.longitude, s.ground_elevation_m, s.sensor_elevation_m, nm.n..., nm.tilt, nm.downslope)
        end
    end
    println("normals of all ", length(hinetAll), " Hi-net stations -> ", joinpath(dir, "hinet_normals_all.csv"))
    tilts = [nm.tilt for nm in normalsAll]
    @printf("   tilt at 450 m: median %.1f°, 90 %% %.1f°, max %.1f°\n", median(tilts), quantile(tilts, 0.9), maximum(tilts))
end

# ---------------------------------------------------------------- 2b. the stations in the box
inBox(x, y) = abs(x) <= BOX_HALF_WIDTH && abs(y) <= BOX_HALF_WIDTH
stationRows = NamedTuple[]
for s in hinetAll
    g = toBox(GeoPoint(s.latitude, s.longitude; alt=s.ground_elevation_m).ecef)
    inBox(g[1], g[2]) || continue
    sen = toBox(GeoPoint(s.latitude, s.longitude; alt=s.sensor_elevation_m).ecef)
    E, N, U = GeoPoints.enuBasis(GeoPoint(s.latitude, s.longitude))
    RZNE = vcat(U', N', E') * boxR                       # box components -> (Z, N, E)
    # normals in the box frame from the 90 m surface h(x, y), at several baselines
    nBox = map(NORMAL_SCALES) do L
        hx = (surfaceAt(g[1] + L, g[2]) - surfaceAt(g[1] - L, g[2])) / 2L
        hy = (surfaceAt(g[1], g[2] + L) - surfaceAt(g[1], g[2] - L)) / 2L
        normalize(SVector(-hx, -hy, 1.0))
    end
    push!(stationRows, (code=s.station, name=s.name, lat=s.latitude, lon=s.longitude, ground=g, sensor=sen,
        depth=s.sensor_depth_m, RZNE=RZNE, nBox=nBox, hDEM=surfaceAt(g[1], g[2]),
        zTilt=acosd(clamp(dot(U, boxR[:, 3]), -1, 1))))
end
nStations = length(stationRows)
println("Hi-net stations in the box: ", nStations)
for r in stationRows
    nZNE = [r.RZNE * n for n in r.nBox]                  # normal in (Z, N, E)
    @printf("  %-7s %-10s x %6.1f y %6.1f km, ground z %6.0f m (DEM h %6.0f), sensor %5.0f m deep; Z vs box z %.3f°\n",
        r.code, r.name, r.ground[1] / 1e3, r.ground[2] / 1e3, r.ground[3], r.hDEM, r.depth, r.zTilt)
    @printf("          tilt of the normal at %s m: %s°\n", join(Int.(NORMAL_SCALES), "/"),
        join([@sprintf("%.1f", acosd(clamp(n[1], -1, 1))) for n in nZNE], "/"))
end
let dir = joinpath(DEV_OUTPUT_DIR[], DEV_STEP[])
    open(joinpath(dir, "hinet_in_box.csv"), "w") do io
        println(io, "station,x_m,y_m,z_ground_m,z_sensor_m,h_dem_m," *
            join(["n$(c)_$(Int(L))m" for L in NORMAL_SCALES for c in ("x", "y", "z")], ",") *
            ",R11,R12,R13,R21,R22,R23,R31,R32,R33  (R: box xyz -> Z N E)")
        for r in stationRows
            @printf(io, "%s,%.1f,%.1f,%.1f,%.1f,%.1f,%s,%s\n", r.code, r.ground[1], r.ground[2], r.ground[3], r.sensor[3], r.hDEM,
                join([@sprintf("%.5f", v) for n in r.nBox for v in n], ","), join([@sprintf("%.7f", v) for v in permutedims(r.RZNE)], ","))
        end
    end
end

# ---------------------------------------------------------------- 4. receivers of the runs
# Hi-net: at the sensor; ZNE. Lines: on the surface (h), components x, y, z of the box.
receivers = NamedTuple[]
for r in stationRows
    push!(receivers, (name=r.code, kind=:hinet, x=r.sensor[1], y=r.sensor[2], z=r.sensor[3], R=r.RZNE, comps=("Z", "N", "E")))
end
Rid = Matrix{Float64}(I, 3, 3)[[3, 2, 1], :]             # (z, y, x) ~ (Z, N, E) for the lines
lineX = collect(-BOX_HALF_WIDTH+cfg.sheetTaper:cfg.lineStep:BOX_HALF_WIDTH-cfg.sheetTaper)
for (k, x) in enumerate(lineX)
    push!(receivers, (name=@sprintf("EW%02d", k), kind=:lineEW, x=x, y=0.0, z=surfaceAt(x, 0.0), R=Rid, comps=("z", "y", "x")))
end
for (k, y) in enumerate(lineX)
    push!(receivers, (name=@sprintf("NS%02d", k), kind=:lineNS, x=0.0, y=y, z=surfaceAt(0.0, y), R=Rid, comps=("z", "y", "x")))
end
nReceivers = length(receivers)
println("receivers: ", nStations, " Hi-net + ", 2length(lineX), " on the E-W and N-S lines (every ", cfg.lineStep / 1e3, " km)")

# ---------------------------------------------------------------- figures (step `stations` only)
if DEV_STEP[] == "stations_" * asamaCase
    let
        fig = Figure(size=(1500, 700))
        ax = Axis(fig[1, 1]; title="all active Hi-net stations: tilt of the surface normal (450 m DEM)",
            xlabel="longitude", ylabel="latitude", aspect=DataAspect())
        sc = scatter!(ax, [s.longitude for s in hinetAll], [s.latitude for s in hinetAll];
            color=[nm.tilt for nm in normalsAll], colormap=:viridis, colorrange=(0, 25), markersize=6)
        Colorbar(fig[1, 2], sc; label="tilt (°)")
        cornersGeo = [toGeo(a * BOX_HALF_WIDTH, b * BOX_HALF_WIDTH, 0.0) for (a, b) in ((-1, -1), (1, -1), (1, 1), (-1, 1), (-1, -1))]
        lines!(ax, [p.lon for p in cornersGeo], [p.lat for p in cornersGeo]; color=:red, linewidth=2)
        xKm, yKm = xBox ./ 1e3, yBox ./ 1e3
        hBox = [surfaceAt(x, y) for x in xBox, y in yBox]
        ax = Axis(fig[1, 3]; title="Hi-net in the box: horizontal part of the normal (×20) at 90 m / 1 km",
            xlabel="x east (km)", ylabel="y north (km)", aspect=DataAspect())
        hm = heatmap!(ax, xKm, yKm, hBox; colormap=:terrain)
        Colorbar(fig[1, 4], hm; label="h (m)")
        contour!(ax, xKm, yKm, hBox; levels=0:250:3000, color=(:black, 0.3), linewidth=0.5)
        for r in stationRows
            p = (r.ground[1] / 1e3, r.ground[2] / 1e3)
            for (n, col) in ((r.nBox[1], :red), (r.nBox[3], :blue))
                arrows!(ax, [p[1]], [p[2]], [20n[1]], [20n[2]]; color=col, linewidth=2, arrowsize=10)
            end
            scatter!(ax, [p[1]], [p[2]]; marker=:utriangle, color=:white, strokecolor=:black, strokewidth=1, markersize=16)
            text!(ax, p[1], p[2]; text=" " * r.code, fontsize=12, align=(:left, :bottom))
        end
        lines!(ax, lineX ./ 1e3, zeros(length(lineX)); color=:black, linestyle=:dash)
        lines!(ax, zeros(length(lineX)), lineX ./ 1e3; color=:black, linestyle=:dash)
        scatter!(ax, [0.0], [0.0]; marker=:star5, color=:red, markersize=14)
        colsize!(fig.layout, 1, Relative(0.45))
        devSave(fig, "stations_normals")
    end
end
