# dev/matrixFree3D/hetero/surface/ellip.jl  (Claude, 23 Dec 2026)
# Hydrostatic ellipsoid as a lateral variation of the flattened box. Every radius r0 of PREM (surface or seafloor, Moho, 410, 660, CMB, velocities, Q) sits at r = r0 (1 - (2/3) eps(r0) P2(cos theta)), theta geocentric colatitude,
# eps(r0) from ellipTable.jl. Geocentric r and angles stay the coordinates: the SH flattening z = R ln(r/R) is exact for a sphere; the ellipticity enters only as material and boundaries that vary slowly along x, y.
# Kept: first order in eps for the radii (eps^2 r = 0.07 km left out). Left out: slope of the surfaces (up to 2/3 eps * 3/2 = 0.003 rad) in the free-surface and interface conditions, and the SH / P-SV coupling it makes.
# The two ends of the box, the free surfaces, are cut cells: the top and bottom gaps have the height s h, 0.6 <= s <= 1.4 required.
const ELT = deserialize(joinpath(@__DIR__, "outputs", "ellipticity_PREM.jls"))
epsOf(r) = (x = 2r; i = clamp(floor(Int, x), 0, length(ELT.eps) - 2); ELT.eps[i+1] + (x - i) * (ELT.eps[i+2] - ELT.eps[i+1])); P2(lat) = (3sind(lat)^2 - 1) / 2     # lat geocentric
rEll(r0, p2) = r0 * (1 - 2 / 3 * epsOf(r0) * p2); r0Of(r, p2) = (x = r; for _ in 1:4; x = r / (1 - 2 / 3 * epsOf(x) * p2); end; x)
"geocentric latitude and longitude at the distance x along the great circle from (lat, lon), azimuth az, then y to its left (angles in degrees)"
function onPath(lat, lon, az, x, y)
    n(la, lo) = [cosd(la) * cosd(lo), cosd(la) * sind(lo), sind(la)]; a = n(lat, lon); t = cosd(az) .* [-sind(lat) * cosd(lon), -sind(lat) * sind(lon), cosd(lat)] .+ sind(az) .* [-sind(lon), cosd(lon), 0.0]
    b = cross(a, t); v = cosd(y) .* (cosd(x) .* a .+ sind(x) .* t) .+ sind(y) .* b; (asind(clamp(v[3], -1, 1)), atand(v[2], v[1]))
end
