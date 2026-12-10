# dev/asama_dec2026/stages/surface.jl -- STEP 1b: the true topography in the box frame
#
# The cut cells need the free surface as a level set φ(x, y, z) = z − h(x, y) (solid where
# φ ≤ 0) on the Cartesian grid, i.e. the surface height h IN THE BOX FRAME, not the
# elevation above the ellipsoid. For a local point (x, y):
#   1. (x, y, 0) -> GeoPoint (lat, lon, alt0): alt0 < 0 away from the centre (Earth curvature);
#   2. DEM elevation e(lat, lon) (GMT earth_relief, cached in data/topoViaGMT);
#   3. h = e − alt0, corrected once at (x, y, h) (the vertical is not exactly z there).
# h is sampled every SURFACE_STEP over the box + Cerjan padding + SPECFEM3D margin and read
# bilinearly (`surfaceAt`). The same h is used by the cut cells, the station normals and
# SPECFEM3D's top interface, so both codes see exactly the same surface.

"GMT earth_relief grid around (lon, lat) bounds, cached (same call as getParamsAndTopo)."
function demGrid(lonMin, lonMax, latMin, latMax, precisionKm)
    precision = GeoPoints.GMTprecision(precisionKm)
    region = [lonMin, lonMax, latMin, latMax]
    topo = myProduceOrLoad(GeoPoints.getTopoViaGMT, @strdict(precision, region), "topoViaGMT")["topo"]
    # grid vs pixel registration (as getParamsAndTopo): x, y = node coordinates of z
    if size(topo.x)[1] !== size(topo.z)[2]
        lon = (topo.x[1:end-1] .+ topo.x[2:end]) ./ 2
        lat = (topo.y[1:end-1] .+ topo.y[2:end]) ./ 2
    else
        lon, lat = topo.x, topo.y
    end
    z = Float64.(topo.z)                      # (lat, lon)
    itp = LinearInterpolation((Float64.(lon), Float64.(lat)), permutedims(z); extrapolation_bc=Flat())
    return (itp=itp, lon=lon, lat=lat, z=z, precision=precision)
end

surfaceHalf = BOX_HALF_WIDTH + max(CERJAN_CELLS * dx, SPECFEM_MARGIN) + 2dx
surfaceParams = Dict{String,Any}("stage" => "surface", "codeVersion" => CODE_VERSION["surface"],
    "centre" => ASAMA, "axis" => BOX_AXIS_AZIMUTH, "half" => surfaceHalf, "step" => SURFACE_STEP,
    "precisionKm" => SURFACE_PRECISION_KM)
devRedo!("surface", surfaceParams, ASAMA_CACHE_DIR, "surface")
surfaceResult = myProduceOrLoad(surfaceParams, ASAMA_CACHE_DIR, "surface") do c
    sx = collect(-surfaceHalf:SURFACE_STEP:surfaceHalf)
    corners = [toGeo(x, y, 0.0) for x in (sx[1], sx[end]), y in (sx[1], sx[end])]
    lonMin, lonMax = extrema(p.lon for p in corners) .+ (-0.02, 0.02)
    latMin, latMax = extrema(p.lat for p in corners) .+ (-0.02, 0.02)
    dem = demGrid(lonMin, lonMax, latMin, latMax, SURFACE_PRECISION_KM)
    H = zeros(length(sx), length(sx))
    Threads.@threads for j in eachindex(sx)
        for i in eachindex(sx)
            g = toGeo(sx[i], sx[j], 0.0)
            h = dem.itp(g.lon, g.lat) - g.alt
            g2 = toGeo(sx[i], sx[j], h)           # one correction at the surface point itself
            H[i, j] = h + (dem.itp(g2.lon, g2.lat) - g2.alt)
        end
    end
    Dict{String,Any}("x" => sx, "h" => H, "demPrecision" => dem.precision)
end
surfX = surfaceResult["x"]
surfH = surfaceResult["h"]
"Surface height h(x, y) in the box frame (m), bilinear, held outside the sampled square."
function surfaceAt(x, y)
    s = surfX[2] - surfX[1]; n = length(surfX)
    fx = clamp((x - surfX[1]) / s + 1, 1, n - 1e-9); fy = clamp((y - surfX[1]) / s + 1, 1, n - 1e-9)
    i, j = floor(Int, fx), floor(Int, fy)
    a, b = fx - i, fy - j
    (1 - a) * (1 - b) * surfH[i, j] + a * (1 - b) * surfH[i+1, j] + (1 - a) * b * surfH[i, j+1] + a * b * surfH[i+1, j+1]
end
@printf("surface (%s): %d × %d samples every %.0f m over ±%.0f km; h = %.0f … %.0f m (summit %.0f m in the box frame)\n",
    surfaceResult["demPrecision"], length(surfX), length(surfX), SURFACE_STEP, surfaceHalf / 1e3,
    extrema(surfH)..., surfaceAt(0.0, 0.0))
maximum(surfH) + VOID_CAP_CELLS * dx <= zBox[end] + 1 || error("box top too low for the topography")
