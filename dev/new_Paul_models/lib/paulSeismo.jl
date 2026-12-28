# dev/new_Paul_models/lib/paulSeismo.jl
#
# Whole-Earth 2-D P-SV synthetics through Paul's StagYY models.
#
#   * grid, PREM on the disk (crust + ocean replaced by the LID);
#   * heterogeneous models: PREM × (1 + δlnVp, δlnVs, δlnρ), the lateral
#     anomalies of Paul's Pvel, Svel, rho (field / radial mean − 1, so the unit
#     of the files does not matter), mantle only, read with batchStagYY
#     getCartesianField (polar sampling, CMB→surface radial mapping);
#   * source: in-plane moment tensor (moment per unit out-of-plane length, N m / m);
#   * receivers every `receiverStepDeg` all around the disk, u_vertical = u·e_r
#     (up) and u_horizontal = u·e_φ (φ increasing, i.e. clockwise from the
#     north pole when x points right and z up).
#
# Station angle φ: 0° = north pole, 90° = +x, 180° = south pole, 270° = −x.

"Regular Cartesian disk centred on the planet."
function seismoDisk(dx, planetRadius, cmbRadius)
    halfCells = ceil(Int, planetRadius / dx) + 3
    xs = collect((-halfCells:halfCells) .* dx)
    X = [x for x in xs, z in xs]
    Z = [z for x in xs, z in xs]
    radius = hypot.(X, Z)
    material = radius .<= planetRadius
    mantle = material .& (radius .>= cmbRadius)
    return (; xs, zs = xs, X, Z, radius, material, mantle)
end

"PREM (planet1D) on the disk; above `mohoRadius` the LID values (no crust, no ocean)."
function premOnDisk(disk, planetRadius, mohoRadius)
    radialTableKm = collect(0.0:1.0:planetRadius / 1e3)
    tableRadii, tableParams = planet1D.compute1DseismicParamtersFromPolynomialCoefficientsWithGivenRadiiArray(
        planet1D.my1DDSMmodel, radialTableKm, "below")
    itp(v) = LinearInterpolation(tableRadii .* 1e3, v; extrapolation_bc = Flat())
    ρI, vpI, vsI = itp(tableParams.ρ), itp(tableParams.Vpv), itp(tableParams.Vsv)
    r = min.(disk.radius, mohoRadius - 1.0)
    m = disk.material
    return (ρ = ifelse.(m, ρI.(r), 0.0), vp = ifelse.(m, vpI.(r), 0.0),
        vs = ifelse.(m, vsI.(r), 0.0))   # g cm⁻³, km s⁻¹
end

"""
    stagyyLateralAnomaly(file, disk, planetRadius, cmbRadius; clip, seamBlendDeg)

field/⟨field⟩_r − 1 of a StagYY scalar file on the disk, zero outside the
mantle, clipped to ±clip. Returns (δ, raw extrema before clipping).
"""
function stagyyLateralAnomaly(file, disk, planetRadius, cmbRadius; clip = 0.10, seamBlendDeg = 0.0)
    s = getCartesianField(file, disk.X, disk.Z;
        interpolation_method = :polar, target_cmb_radius = cmbRadius,
        target_surface_radius = planetRadius, clamp_to_surface = true,
        seam_blend_angle = deg2rad(seamBlendDeg))
    δ = s.field ./ s.avField .- 1
    δ = ifelse.(disk.mantle, δ, 0.0)
    rawExtrema = extrema(δ[disk.mantle])
    return clamp.(δ, -clip, clip), rawExtrema
end

"""
    momentTensorLocal(M0, dip, slip) -> (Mrr, Mtt, Mrt)

In-plane dip-slip on a fault striking out of the plane, dip in degrees,
slip = :thrust or :normal: Mrr = s M0 sin2δ, Mtt = −Mrr, Mrt = −s M0 cos2δ.
"""
function momentTensorLocal(M0, dip, slip)
    s = slip === :thrust ? 1.0 : slip === :normal ? -1.0 :
        throw(ArgumentError("slip must be :thrust or :normal"))
    Mrr = s * M0 * sind(2dip)
    return (Mrr = Mrr, Mtt = -Mrr, Mrt = -s * M0 * cosd(2dip))
end

"Local (e_r, e_t) moment tensor -> Cartesian (Mxx, Mzz, Mxz)."
function momentTensorCartesian(Mloc, er, et)
    M = Mloc.Mrr .* (er * er') .+ Mloc.Mtt .* (et * et') .+ Mloc.Mrt .* (er * et' .+ et * er')
    return (Mxx = M[1, 1], Mzz = M[2, 2], Mxz = M[1, 2])
end

"""
Source at station angle `SEISMO_SOURCE_ANGLES[pole]` (°; 0 north, 90 east = +x,
180 south, 270 west), `depth` below the surface. Local frame: e_r outward,
e_t = e_φ (direction of increasing φ), so every source is the north one rotated
by its angle: differences between sources come from the structure only.
"""
function poleSource(disk, pole, depth, planetRadius, Mloc)
    φs = sourceAngle(pole)
    r = planetRadius - depth
    I = CartesianIndex(argmin(abs.(disk.xs .- r * sind(φs))), argmin(abs.(disk.zs .- r * cosd(φs))))
    disk.mantle[I] || error("source node not in the mantle")
    er = [sind(φs), cosd(φs)]
    et = [cosd(φs), -sind(φs)]
    return (index = I, pole = pole, angle = φs, M = momentTensorCartesian(Mloc, er, et), Mloc = Mloc,
        position = (disk.xs[I[1]], disk.zs[I[2]]))
end

"Receivers every `stepDeg` of φ, nearest material node at radius R − depth (or deeper)."
function ringReceivers(disk, planetRadius, stepDeg, depth, dx)
    φs = collect(0.0:stepDeg:360.0-stepDeg)
    idx = map(φs) do φ
        r = planetRadius - depth
        while true
            I = CartesianIndex(argmin(abs.(disk.xs .- r * sind(φ))), argmin(abs.(disk.zs .- r * cosd(φ))))
            disk.material[I] && return I
            r -= dx / 2
        end
    end
    er = [(disk.xs[I[1]], disk.zs[I[2]]) ./ hypot(disk.xs[I[1]], disk.zs[I[2]]) for I in idx]
    eφ = [(e[2], -e[1]) for e in er]
    return (; φ = φs, index = idx, er, eφ)
end

"Station angle (°) of a source; SEISMO_SOURCE_ANGLES from stages/config.jl."
sourceAngle(pole) = Float64(SEISMO_SOURCE_ANGLES[pole])

"Epicentral distance (°, 0–180) between station angle φ and the source."
epicentralDistance(φ, pole) = (d = mod(φ - sourceAngle(pole), 360); min(d, 360 - d))

# The FD3 engine (closed-surface stepper, nodal moment-tensor couples, runSeismoFD3) was removed on 20 Dec 2026:
# the synthetics are OPT5 (lib/paulOPT5.jl, lib/paulOPT5UChi.jl). Its last copy: git history of this file.
