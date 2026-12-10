# dev/asama_dec2026/stages/crust1.jl -- CRUST1.0 (Laske, Masters, Ma & Pasyanos 2013)
#
# 1° × 1° cells, 8 layers + mantle: 1 water, 2 ice, 3-5 sediments, 6-8 crystalline crust,
# 9 = Pn/Sn/ρ below the Moho. Files crust1.bnds (tops of the 9 layers, km, + up),
# crust1.vp, .vs, .rho: one line per cell, longitudes fastest, from 89.5°N / 179.5°W.
# Downloaded once (≈ 1 MB) into data/crust1.0 (git-ignored).
#
# Values are given at cell CENTRES: here the boundaries and the layer properties are
# interpolated bilinearly between the four surrounding centres (a layer that is absent
# in a neighbour does not enter its average), so a 50 km box does not show 1° steps.

function crust1Download(dir=CRUST1_DIR)
    isfile(joinpath(dir, "crust1.bnds")) && return dir
    mkpath(dir)
    tgz = joinpath(dir, "crust1.0.tar.gz")
    println("downloading CRUST1.0 from ", CRUST1_URL)
    Downloads.download(CRUST1_URL, tgz)
    run(`tar xzf $tgz -C $dir`)
    isfile(joinpath(dir, "crust1.bnds")) || error("CRUST1.0 archive did not contain crust1.bnds")
    return dir
end

"(9, 180, 360) arrays: layer, latitude row (89.5°N first), longitude column (179.5°W first)."
function crust1Read(dir=crust1Download())
    read9(name) = begin
        a = readdlm(joinpath(dir, name), Float64)          # 64800 × 9
        size(a) == (64800, 9) || error("$name: unexpected size $(size(a))")
        permutedims(reshape(a, 360, 180, 9), (3, 2, 1))    # (layer, lat, lon)
    end
    (bnds=read9("crust1.bnds"), vp=read9("crust1.vp"), vs=read9("crust1.vs"), rho=read9("crust1.rho"))
end

using Downloads
if !@isdefined(CRUST1)
    CRUST1 = crust1Read()
end

"The 4 cell centres around (lat, lon) with bilinear weights: [(ilat, ilon, w)]."
function crust1Neighbours(lat, lon)
    lon = mod(lon + 180, 360) - 180
    fr = clamp(89.5 - lat, 0, 179)              # row coordinate (0-based), centre of row 1 at 89.5
    fc = mod(lon + 179.5, 360)                  # column coordinate (0-based, periodic)
    r0, c0 = floor(Int, fr), floor(Int, fc)
    a, b = fr - r0, fc - c0
    r1 = min(r0 + 1, 179)
    c1 = mod(c0 + 1, 360)
    [(r0 + 1, c0 + 1, (1 - a) * (1 - b)), (r1 + 1, c0 + 1, a * (1 - b)),
     (r0 + 1, c1 + 1, (1 - a) * b), (r1 + 1, c1 + 1, a * b)]
end

"""
    crust1Profile(lat, lon) -> (tops, vp, vs, rho)

Interpolated 1-D profile: `tops[l]` = top of layer l (km above sea level, l = 1…9; tops[9]
= Moho), and the layer properties (NaN where the layer is absent in all four neighbours).
"""
function crust1Profile(lat, lon)
    nb = crust1Neighbours(lat, lon)
    tops = [sum(w * CRUST1.bnds[l, i, j] for (i, j, w) in nb) for l in 1:9]
    props = map((CRUST1.vp, CRUST1.vs, CRUST1.rho)) do P
        [begin
            num = 0.0; den = 0.0
            for (i, j, w) in nb
                thick = l == 9 ? 1.0 : CRUST1.bnds[l, i, j] - CRUST1.bnds[l+1, i, j]
                (thick > 1e-3 && P[l, i, j] > 0) || continue
                num += w * P[l, i, j]; den += w
            end
            den > 0 ? num / den : NaN
        end for l in 1:9]
    end
    return (tops=tops, vp=props[1], vs=props[2], rho=props[3])
end

"""
    crust1Sample(profile, altKm) -> (vp, vs, rho, layer) or nothing

Crustal properties at altitude `altKm` (km, + up) of a SOLID point: the solid layer
(3…8) containing it; above CRUST1.0's own top (real topography higher than the
1° average) or inside its water/ice layers: the first solid layer. Below the Moho:
`nothing` (the 1-D model stays).
"""
function crust1Sample(pr, altKm)
    altKm <= pr.tops[9] && return nothing
    solid = [l for l in 3:8 if pr.tops[l] - pr.tops[l+1] > 1e-3 && pr.vs[l] > 0]
    isempty(solid) && return nothing
    for l in solid
        if altKm > pr.tops[l+1]
            return (vp=pr.vp[l], vs=pr.vs[l], rho=pr.rho[l], layer=l)
        end
    end
    l = last(solid)
    return (vp=pr.vp[l], vs=pr.vs[l], rho=pr.rho[l], layer=l)
end
let pr = crust1Profile(ASAMA.lat, ASAMA.lon)
    @printf("CRUST1.0 at Asama: top %.2f km, Moho %.1f km below sea level; layers (top km, Vp, Vs, ρ):\n",
        pr.tops[1], -pr.tops[9])
    for l in 3:8
        pr.tops[l] - pr.tops[l+1] > 1e-3 && @printf("   %d  %6.2f  %.2f  %.2f  %.2f\n", l, pr.tops[l], pr.vp[l], pr.vs[l], pr.rho[l])
    end
end
