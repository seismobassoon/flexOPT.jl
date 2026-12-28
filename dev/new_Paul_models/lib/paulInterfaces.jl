# dev/new_Paul_models/lib/paulInterfaces.jl
#
# Discontinuities of a StagYY annulus as exact curves, with true normals, stored ONLY on the nodes next to them
# (Nobu, 19 Dec 2026: "modifier la lecture de StagYY pour avoir des vrais normals et stocker (seulement sur des
# discontinuités)"). Nothing is inferred from void cells of a resampled grid: the surface and the CMB are
#   r = R_top + h_top(φ),   r = R_cmb + h_cmb(φ)
# with R from the target model (PREM radii, as the anomaly resampling uses) and h the dynamic topography that
# StagYY writes in its `cs` file (row 1 = CMB, row 2 = surface, metres, zero mean; ±a few km). With h = 0 they
# are the circles used so far (paulOPT5UChi), to round-off.
#
#   stagyyTopography(csFile)                -> (φ, cmb, top)       StagYY angles (atan(Z, X) of the disk), metres
#   RadialInterface(R, φ, h)                 periodic C¹ curve (cubic Hermite, Catmull–Rom slopes) r(φ) = R + h(φ)
#   interfaceFoot(iface, p)                  -> (foot, outward normal, signed distance)   (Newton projection)
#   interfaceTable(iface, axes, band)        -> Dict(node => (foot, normal, distance)) for |distance| ≤ band only
# The foot functions have the form src/cutCells ghost maps take (ghostMapElastic / ghostMapScalar: p ↦ (xb, n, d)).

"StagYY `cs` file -> (φ, cmb, top): CMB and surface topography (m) at the cell-centre angles."
function stagyyTopography(csFile::AbstractString)
    raw = readStagYYRaw(csFile)
    raw.nz == 2 || error("not a two-row surface file (nz = $(raw.nz)): $csFile")
    φ = collect(((1:raw.ny) .- (raw.ny + 1)) .* raw.dy .+ 0.5raw.dy)
    return (φ = φ, cmb = vec(raw.data[1, 1, :, 1, 1]), top = vec(raw.data[1, 1, :, 2, 1]))
end

struct RadialInterface
    R::Float64
    φ0::Float64            # first sample angle
    dφ::Float64            # uniform spacing, period n dφ = 2π
    h::Vector{Float64}
    dh::Vector{Float64}    # Catmull–Rom slopes dh/dφ at the samples
end

function RadialInterface(R, φ::AbstractVector, h::AbstractVector)
    n = length(h); dφ = φ[2] - φ[1]
    abs(n * dφ - 2π) < 1e-6 || error("samples must cover the full circle uniformly")
    dh = [(h[mod1(i + 1, n)] - h[mod1(i - 1, n)]) / (2dφ) for i in 1:n]
    return RadialInterface(Float64(R), Float64(φ[1]), Float64(dφ), Float64.(h), dh)
end
RadialInterface(R) = RadialInterface(Float64(R), 0.0, 2π, [0.0], [0.0])       # circle

"r(φ) and dr/dφ (periodic cubic Hermite)"
function radiusAt(c::RadialInterface, φ)
    n = length(c.h); n == 1 && return (c.R, 0.0)
    u = mod(φ - c.φ0, 2π) / c.dφ; i = floor(Int, u); t = u - i
    i0, i1 = mod1(i + 1, n), mod1(i + 2, n)
    h00, h10, h01, h11 = 2t^3 - 3t^2 + 1, t^3 - 2t^2 + t, -2t^3 + 3t^2, t^3 - t^2
    r = c.R + h00 * c.h[i0] + h10 * c.dφ * c.dh[i0] + h01 * c.h[i1] + h11 * c.dφ * c.dh[i1]
    d00, d10, d01, d11 = 6t^2 - 6t, 3t^2 - 4t + 1, -6t^2 + 6t, 3t^2 - 2t
    dr = (d00 * c.h[i0] + d10 * c.dφ * c.dh[i0] + d01 * c.h[i1] + d11 * c.dφ * c.dh[i1]) / c.dφ
    return (r, dr)
end

"curve point, tangent (d/dφ) and outward normal at angle φ"
function curvePoint(c::RadialInterface, φ)
    r, dr = radiusAt(c, φ)
    P = (r * cos(φ), r * sin(φ))
    T = (dr * cos(φ) - r * sin(φ), dr * sin(φ) + r * cos(φ))
    nT = hypot(T...); n = (T[2] / nT, -T[1] / nT)              # T rotated by −90°: outward for a star-shaped curve
    return P, T, n
end

"""
    interfaceFoot(c, p) -> ((xb, zb), (nx, nz), d)

Closest point of the curve to p (Newton on the angle, from atan(p)), outward unit normal there, signed distance
(> 0 outside). Same units as p and c.R.
"""
function interfaceFoot(c::RadialInterface, p)
    φ = atan(p[2], p[1])
    for _ in 1:8
        P, T, _ = curvePoint(c, φ)
        e = (p[1] - P[1], p[2] - P[2])
        g = -(e[1] * T[1] + e[2] * T[2])                        # d/dφ of |p − P|²/2
        ε = 1e-6
        _, T2, _ = curvePoint(c, φ + ε)
        P2, _, _ = curvePoint(c, φ + ε)
        g2 = -((p[1] - P2[1]) * T2[1] + (p[2] - P2[2]) * T2[2])
        H = (g2 - g) / ε
        step = abs(H) > 0 ? g / H : 0.0
        φ -= clamp(step, -0.05, 0.05)
        abs(step) < 1e-13 && break
    end
    P, _, n = curvePoint(c, φ)
    d = (p[1] - P[1]) * n[1] + (p[2] - P[2]) * n[2]
    return (P, n, d)
end

"""
    interfaceTable(c, axes, band; scale = 1.0) -> Dict{CartesianIndex{2}, Tuple}

Foot point, normal and signed distance of every grid node within `band` (same units as axes) of the curve, and
of no other node. `scale` converts the curve's units to the axes' (e.g. 1/dx for axes in cells).
"""
function interfaceTable(c::RadialInterface, axes, band; scale = 1.0)
    cs = RadialInterface(c.R * scale, c.φ0, c.dφ, c.h .* scale, c.dh .* scale)
    table = Dict{CartesianIndex{2},Tuple{NTuple{2,Float64},NTuple{2,Float64},Float64}}()
    rlo, rhi = cs.R + minimum(cs.h) - band, cs.R + maximum(cs.h) + band
    for I in CartesianIndices((length(axes[1]), length(axes[2])))
        p = (axes[1][I[1]], axes[2][I[2]]); r = hypot(p...)
        (r < rlo || r > rhi) && continue
        f = interfaceFoot(cs, p)
        abs(f[3]) <= band && (table[I] = f)
    end
    return table
end
