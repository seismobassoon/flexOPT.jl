# application/SensitivityKernels/lib/model.jl   (Claude-authored)
# PREM without ocean, isotropic or with its anisotropy, optionally with a moved, smoothed or reduced 410 and 660, and with optional layer
# perturbations (for the exact checks). Every zone holds cubic polynomials: 1-D models of dev/spherical1Delastic (layeredPSVModel).
const RE = 6371.0
# r1, r2, Vp, Vs, ρ (coefficients in r/R), Qμ
const PREM0 = [
 (0.0, 1221.5, [11.2622,0,-6.3640,0], [3.6678,0,-4.4475,0], [13.0885,0,-8.8381,0], 84.6),
 (1221.5, 3480.0, [11.0487,-4.0362,4.8023,-13.5732], zeros(4), [12.5815,-1.2638,-3.6426,-5.5281], 0.0),
 (3480.0, 3630.0, [15.3891,-5.3181,5.5242,-2.5514], [6.9254,1.4672,-2.0834,0.9783], [7.9565,-6.4761,5.5283,-3.0807], 312.0),
 (3630.0, 5600.0, [24.9520,-40.4673,51.4832,-26.6419], [11.1671,-13.7818,17.4575,-9.2777], [7.9565,-6.4761,5.5283,-3.0807], 312.0),
 (5600.0, 5701.0, [29.2766,-23.6027,5.5242,-2.5514], [22.3459,-17.2473,-2.0834,0.9783], [7.9565,-6.4761,5.5283,-3.0807], 312.0),
 (5701.0, 5771.0, [19.0957,-9.8672,0,0], [9.9839,-4.9324,0,0], [5.3197,-1.4836,0,0], 143.0),
 (5771.0, 5971.0, [39.7027,-32.6166,0,0], [22.3512,-18.5856,0,0], [11.2494,-8.0298,0,0], 143.0),
 (5971.0, 6151.0, [20.3926,-12.2569,0,0], [8.9496,-4.4597,0,0], [7.1089,-3.8045,0,0], 143.0),
 (6151.0, 6291.0, [4.1875,3.9382,0,0], [2.1519,2.3481,0,0], [2.6910,0.6924,0,0], 80.0),
 (6291.0, 6346.6, [4.1875,3.9382,0,0], [2.1519,2.3481,0,0], [2.6910,0.6924,0,0], 600.0),
 (6346.6, 6356.0, [6.8,0,0,0], [3.9,0,0,0], [2.9,0,0,0], 600.0), (6356.0, 6371.0, [5.8,0,0,0], [3.2,0,0,0], [2.6,0,0,0], 600.0)]
p3(c, r) = (x = r / RE; c[1] + x * (c[2] + x * (c[3] + x * c[4])))
zoneAt(r) = findlast(z -> z[1] <= r, PREM0)
# `interfaces`: nothing (PREM) or (d4, w4, s4, d6, w6, s6): depth (km), width of the ramp (km) and jump relative to PREM of the 410 and of the 660
"(Vp, Vs, ρ) at r inside the interval centred at rm, with the modified 410 and 660 (`I`, nothing: PREM)."
function properties(r, rm, I)
    z = RE - r; zm = RE - rm
    (I === nothing || zm < 225 || zm > 765) && (q = PREM0[zoneAt(rm)]; return [p3(q[i], r) for i in 3:5])
    a, b, c = PREM0[8], PREM0[7], (zm > 771 ? PREM0[4] : PREM0[5]); A, B, C = ([p3(q[i], r) for i in 3:5] for q in (a, b, c))
    B = rm >= 5771 ? B : [p3(PREM0[6][i], r) for i in 3:5]
    ramp(d, w) = clamp((z - d + w / 2) / w, 0, 1); u, v = ramp(I.d4, I.w4), ramp(I.d6, I.w6); y = A .* (1 - u) .+ u .* (B .* (1 - v) .+ v .* C)
    jump(q1, q2, d) = [p3(q2[i], RE - d) - p3(q1[i], RE - d) for i in 3:5]
    for (d, w, s, q1, q2) in ((I.d4, I.w4, I.s4, PREM0[8], PREM0[7]), (I.d6, I.w6, I.s6, PREM0[6], PREM0[5]))
        y .+= (s - 1) .* jump(q1, q2, d) .* clamp(1 - abs(z - d) / 100, 0, 1) .* (ramp(d, w) - 0.5)
    end
    return y
end
"""
    premModel(; interfaces=nothing, perturb=[(z1, z2, (vp=0, vsv=0, vsh=0, ρ=0, q=0)), ...])
`vti`: anisotropy of PREM (24.4 to 220 km); `bulkQ`: Qκ of PREM. Depths in km, relative perturbations (q: absolute change of 1/Qμ).
"""
function premModel(; interfaces=nothing, perturb=(), vti=false, bulkQ=false)
    e = Float64[q[1] for q in PREM0]; push!(e, RE)
    if interfaces !== nothing
        I = interfaces; e = filter(x -> !(x in (5971.0, 5701.0)), e)
        for (d, w) in ((I.d4, I.w4), (I.d6, I.w6)), x in (d - 100, d - w / 2, d, d + w / 2, d + 100); push!(e, RE - x); end
    end
    for p in perturb; push!(e, RE - p[1], RE - p[2]); end
    e = sort(e); keep = [e[1]]; for x in e[2:end]; x - keep[end] > 0.2 && push!(keep, x); end; keep[end] = RE; e = keep
    n = length(e) - 1; vp = Vector{Vector{Float64}}(undef, n); vs = similar(vp); vh = similar(vp); ρ = similar(vp); qμ = zeros(n)
    for i in 1:n
        a, b = e[i], e[i+1]; rm = (a + b) / 2; x = (rm .+ (b - a) / 2 .* cos.(π .* (0.5:7.5) ./ 8)); V = [((r - rm) / RE)^k for r in x, k in 0:3]; Y = reduce(vcat, [properties(r, rm, interfaces)' for r in x]); c = V \ Y
        x0 = rm / RE; shift(d) = [d[1] - x0 * d[2] + x0^2 * d[3] - x0^3 * d[4], d[2] - 2x0 * d[3] + 3x0^2 * d[4], d[3] - 3x0 * d[4], d[4]]
        g = (vp=1.0, vsv=1.0, vsh=1.0, ρ=1.0); dq = 0.0
        for (z1, z2, d) in perturb
            z1 < RE - rm < z2 || continue
            g = (vp=g.vp * (1 + get(d, :vp, 0)), vsv=g.vsv * (1 + get(d, :vsv, 0)), vsh=g.vsh * (1 + get(d, :vsh, 0)), ρ=g.ρ * (1 + get(d, :ρ, 0))); dq += get(d, :q, 0)
        end
        fl = PREM0[zoneAt(rm)][6] == 0; vp[i] = g.vp .* shift(c[:, 1]); vs[i] = fl ? zeros(4) : g.vsv .* shift(c[:, 2]); vh[i] = fl ? zeros(4) : g.vsh .* shift(c[:, 2]); ρ[i] = g.ρ .* shift(c[:, 3])
        q0 = PREM0[zoneAt(rm)][6]; interfaces !== nothing && 225 < RE - rm < 765 && (q0 = RE - rm < interfaces.d6 ? 143.0 : 312.0); qμ[i] = q0 > 0 ? 1 / (1 / q0 + dq) : 0.0
    end
    ph = copy.(vp); η = [[1.0, 0, 0, 0] for _ in 1:n]; qκ = zeros(n)
    for i in 1:n
        rm = (e[i] + e[i+1]) / 2; bulkQ && (qκ[i] = rm < 1221.5 ? 1327.7 : 57823.0); (vti && 6151 < rm < 6346.6) || continue
        a, b = p3(PREM0[zoneAt(rm)][3], rm), p3(PREM0[zoneAt(rm)][4], rm); gp, gv, gh = p3(vp[i], rm) / a, p3(vs[i], rm) / b, p3(vh[i], rm) / b      # factors of the perturbations
        vp[i] = gp .* [0.8317, 7.2180, 0, 0]; ph[i] = gp .* [3.5908, 4.6172, 0, 0]; vs[i] = gv .* [5.8582, -1.4678, 0, 0]; vh[i] = gh .* [-1.0839, 5.7176, 0, 0]; η[i] = [3.3687, -2.4778, 0, 0]
    end
    return layeredPSVModel(; R=RE, radii=e, ρ=ρ, Vp=vp, Vs=vs, Vph=ph, Vsh=vh, η=η, Qμ=qμ, Qκ=qκ)
end
