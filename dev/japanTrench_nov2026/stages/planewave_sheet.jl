# dev/japanTrench_nov2026/stages/planewave_sheet.jl
# Plane-wave "sheet" source, shared by the time-domain (step2_march.jl) and the
# frequency-domain (f_solve.jl) runs so that both inject the same field.
#
# Moment density m(x, t) = M w(x, y) G(z) r(t - t0 - τ(x, y)),  τ = p (s_h - s_ref),
# s_h = x·e_h (horizontal distance along the propagation azimuth), s_ref = the
# smallest s_h of the PHYSICAL box (so both runs share the time origin, even when
# the frequency grid is padded with a sponge). Per node the function stores
# w G, ∂x(w) G, ∂y(w) G, w ∂z(G) and τ; the force is then
#   P : f = -∇m,  SV/SH : f = ∇m × a   with ∇m = M[(w_x G, w_y G, w G_z) r - w G (p_x, p_y, 0) r'].

"Tukey window value and derivative at s: 1 for |s| ≤ inner, cosine to 0 at |s| = outer."
function tukeyWindow(s, inner, outer)
    a = abs(s)
    a <= inner && return (1.0, 0.0)
    a >= outer && return (0.0, 0.0)
    L = outer - inner
    return (0.5 * (1 + cos(π * (a - inner) / L)),
            -0.5 * π / L * sin(π * (a - inner) / L) * sign(s))
end

"""
    planeWaveSheet(xs, ys, zs, solid, vModelKmS, pw; inner, outer, dx, halfWidth)

Sheet nodes on the grid with coordinates xs, ys, zs (m), on solid nodes only.
`vModelKmS` (km/s) gives the reference velocity of the sheet layer (used when
`pw.slowness === nothing`, and reported). `inner`/`outer`: lateral Tukey taper.
`halfWidth`: half-width of the physical box (fixes s_ref).
"""
function planeWaveSheet(xs, ys, zs, solid, vModelKmS, pw; inner, outer, dx, halfWidth)
    pw.type in (:P, :SV, :SH) || error("PLANE_WAVE.type must be :P, :SV or :SH")
    k0 = argmin(abs.(zs .+ pw.depth))
    z0 = zs[k0]
    σz = pw.sigmaCells * dx
    layer = solid[:, :, k0]
    count(layer) > 0.9 * length(layer) || error("the sheet layer must be in rock")
    vRef = 1e3 * median(vModelKmS[:, :, k0][layer])                      # m/s
    p = isnothing(pw.slowness) ? sind(pw.incidence) / vRef : pw.slowness / 1e3   # s/m
    p * vRef < 1 || error("slowness $(p * 1e3) s/km is evanescent in the sheet layer (V = $(vRef / 1e3) km/s)")
    eh = (sind(pw.azimuth), cosd(pw.azimuth))                            # (east = x, north = y)
    sRef = minimum(sx * eh[1] + sy * eh[2] for sx in (-halfWidth, halfWidth), sy in (-halfWidth, halfWidth))
    idx = CartesianIndex{3}[]
    W = Float64[]; Wx = Float64[]; Wy = Float64[]; Wz = Float64[]; Tau = Float64[]
    for k in eachindex(zs)
        ζ = (zs[k] - z0) / σz
        abs(ζ) <= 3 || continue
        G = exp(-ζ^2)
        Gz = -2ζ / σz * G
        for j in eachindex(ys), i in eachindex(xs)
            solid[i, j, k] || continue
            tx, dtx = tukeyWindow(xs[i], inner, outer)
            ty, dty = tukeyWindow(ys[j], inner, outer)
            (tx > 0 && ty > 0) || continue
            push!(idx, CartesianIndex(i, j, k))
            push!(W, tx * ty * G)
            push!(Wx, dtx * ty * G)
            push!(Wy, tx * dty * G)
            push!(Wz, tx * ty * Gz)
            push!(Tau, p * (xs[i] * eh[1] + ys[j] * eh[2] - sRef))
        end
    end
    polar = pw.type === :SV ? (eh[2], -eh[1], 0.0) : (0.0, 0.0, 1.0)     # a in f = ∇m × a
    return (idx=idx, W=W, Wx=Wx, Wy=Wy, Wz=Wz, Tau=Tau, p=p, px=p * eh[1], py=p * eh[2],
            z0=z0, sigma=σz, vRef=vRef, eh=eh, polar=polar, isP=pw.type === :P,
            t0=1.5 * pw.period, fPeak=1 / pw.period, sRef=sRef,
            incidence=asind(p * vRef))
end

"one-line description of the plane wave for figure titles"
planeWaveLabel(pw, sheet) = @sprintf("%s plane wave, p = %.3f s/km (%.0f° at %.0f km), towards azimuth %g° (back azimuth %g°), Ricker %g s",
    pw.type, sheet.p * 1e3, sheet.incidence, -sheet.z0 / 1e3, pw.azimuth, mod(pw.azimuth + 180, 360), pw.period)
