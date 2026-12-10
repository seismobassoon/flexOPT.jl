# dev/asama_dec2026/stages/box.jl -- STEP 1a: the local Cartesian box
#
# GeoPoints.constructLocalBox(p0, dx, dy, dz, xmin, xmax, ymin, ymax, zmin, zmax; axis_angle_deg)
# builds a TRUE Cartesian frame tangent to the Earth at p0 (here: sea level under the summit):
#   x = east (axis_angle_deg = 90), y = north, z = the geocentric radial direction at p0.
# Every node carries its GeoPoint (lat, lon, alt above the WGS84 ellipsoid) and its
# "effective radius" (to read a 1-D model by radius). Far from p0, sea level drops below
# the tangent plane (d²/2R: 50 m at 25 km), so the bottom is lowered by that much.

p0 = GeoPoint(ASAMA.lat, ASAMA.lon)
earthRadius = planet1D.my1DDSMmodel.averagedPlanetRadiusInKilometer * 1e3
cornerDistance = sqrt(2) * BOX_HALF_WIDTH
cornerDrop = earthRadius - sqrt(earthRadius^2 - cornerDistance^2)
altMin = -ceil((DEPTH_BELOW_SEA_LEVEL + cornerDrop) / dx) * dx
altMax = ceil((TOPO_MAX + VOID_CAP_CELLS * dx) / dx) * dx

box = constructLocalBox(p0, dx, dx, dx,
    -BOX_HALF_WIDTH, BOX_HALF_WIDTH, -BOX_HALF_WIDTH, BOX_HALF_WIDTH, altMin, altMax;
    axis_angle_deg=BOX_AXIS_AZIMUTH)
geoBox = box.allGridsInGeoPoints
Nx, Ny, Nz = size(geoBox)
xBox = [p.xyz[1] for p in box.allGridsInCartesian[:, 1, 1]]
yBox = [p.xyz[2] for p in box.allGridsInCartesian[1, :, 1]]
zBox = [p.xyz[3] for p in box.allGridsInCartesian[1, 1, :]]
altBox = [p.alt for p in geoBox]
@assert isapprox(xBox[2] - xBox[1], dx) && isapprox(zBox[2] - zBox[1], dx)
ic, jc = argmin(abs.(xBox)), argmin(abs.(yBox))
@assert geoBox[end, jc, Nz].lon > geoBox[1, jc, Nz].lon "x should point east"
@assert geoBox[ic, end, Nz].lat > geoBox[ic, 1, Nz].lat "y should point north"
boxR = box.rotationMatrix            # columns = x, y, z axes in ECEF
boxOrigin = box.pOriginECEF

"ECEF -> box coordinates (m)."
toBox(ecef) = boxR' * (ecef - boxOrigin)
"box coordinates (m) -> GeoPoint."
toGeo(x, y, z) = GeoPoint(boxOrigin + boxR * SVector(x, y, z))

@printf("box: %d × %d × %d nodes (%.2f M), dx = %.0f m; x, y in ±%.0f km, z %.1f … %.1f km\n",
    Nx, Ny, Nz, Nx * Ny * Nz / 1e6, dx, BOX_HALF_WIDTH / 1e3, zBox[1] / 1e3, zBox[end] / 1e3)
for (name, (i, j)) in (("SW", (1, 1)), ("NE", (Nx, Ny)))
    p = geoBox[i, j, Nz]
    @printf("     %s corner %.4f°N %.4f°E\n", name, p.lat, p.lon)
end
