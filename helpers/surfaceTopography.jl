# helpers/surfaceTopography.jl -- Claude-authored, December 2026 (src/ is not modified)
#
# Height of the real topography in the frame of a local box, for helpers/ghostFreeSurface.jl.
# `getParamsAndTopo` only leaves the stair-step mask (air / water / rock at each node); the cut cells need the
# height itself, z = h(x) or h(x, y). It is read from the same GMT grid, with the same call, so the file
# cached in data/topoViaGMT is reused.
#
# Needs GeoPoints and commonBatchs loaded.

"""
    boxSurfaceHeight(points, z, elevation) -> h

Height, in the coordinate `z` of the last axis of the grid, where the altitude of the nodes crosses the
ground elevation `elevation(lon, lat)`: a vector for a 2-D grid, a matrix for a 3-D one. `points` are the
`GeoPoint`s of the box (`boxGrids.allGridsInGeoPoints`), so the curvature of the Earth and the tilt of the
vertical are included. Linear between two nodes. At sea, h is the sea floor: water counts as void.
"""
function boxSurfaceHeight(points::AbstractArray, z::AbstractVector, elevation)
    N = ndims(points)
    size(points, N) == length(z) || throw(DimensionMismatch("z must be the last axis of the box"))
    above(p) = p.alt - elevation(p.lon, p.lat)
    map(CartesianIndices(size(points)[1:N-1])) do I
        k = length(z); top = above(points[I, k])
        top > 0 || error("the ground reaches the top of the box in column $(Tuple(I)): increase altMax")
        while k > 1
            below = above(points[I, k-1])
            below <= 0 && return Float64(z[k-1] + (z[k] - z[k-1]) * below / (below - top))
            top = below; k -= 1
        end
        error("no ground in column $(Tuple(I)): decrease altMin")
    end
end

"""
    boxSurfaceHeight(boxGrids; precisionInKm=0.1) -> h

Same, with the GMT earth_relief grid that `getParamsAndTopo(points, radii, precisionInKm)` used for this box.
Take the same `precisionInKm`.
"""
function boxSurfaceHeight(boxGrids::NamedTuple; precisionInKm=0.1)
    points = boxGrids.allGridsInGeoPoints
    axis = boxGrids.allGridsInCartesian[ntuple(_ -> 1, ndims(points) - 1)..., :]
    z = ndims(points) == 2 ? [p.xz[2] for p in axis] : [p.xyz[3] for p in axis]
    # region and registration: as in getParamsAndTopo (src/GeoPoints/getSeismicParamTopo.jl)
    widen(a, b) = a === b ? (a > 1.0 ? (a - 0.5, b) : (a, b + 0.5)) : (a, b)
    lat_min, lat_max = widen(extrema(p.lat for p in points)...)
    lon_min, lon_max = widen(extrema(p.lon for p in points)...)
    precision = GeoPoints.GMTprecision(Float64(precisionInKm))
    region = [lon_min, lon_max, lat_min, lat_max]
    topo = myProduceOrLoad(GeoPoints.getTopoViaGMT, Dict("precision" => precision, "region" => region),
        "topoViaGMT")["topo"]
    centres(v) = (v[1:end-1] .+ v[2:end]) ./ 2
    lon, lat = length(topo.x) == size(topo.z, 2) ? (topo.x, topo.y) : (centres(topo.x), centres(topo.y))
    ground = GeoPoints.LinearInterpolation((Float64.(lon), Float64.(lat)), permutedims(Float64.(topo.z));
        extrapolation_bc=GeoPoints.Interpolations.Flat())
    boxSurfaceHeight(points, z, (lo, la) -> ground(lo, la))
end
