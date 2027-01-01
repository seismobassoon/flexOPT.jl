# Stability (all horizontal wavenumbers) and accuracy of the layered OPT3 rows: testLayers.jl
include("layers.jl"); BLAS.set_num_threads(1); W = W3()
# physical units: km, s; h grid step; moduli (dt/h)^2 / rho0. CFL 0.3 on the fastest layer
mat(rho, vp, vs) = (rho / 3.3, rho / 3.3 * (vp^2 - 2vs^2), rho / 3.3 * vs^2)
sc(m, s) = (m[1], m[2] * s, m[3] * s)
crust, lid, tz, lm = mat(2.75, 6.2, 3.5), mat(3.38, 8.1, 4.5), mat(3.75, 9.3, 5.05), mat(4.4, 10.9, 6.05)
gr(r, n; kw...) = (b = scan(r, n; ks=range(0, π, 9), kw...); @sprintf("2 corr. %.1e, 4 corr. %.1e, implicit %.1e", b[2][1], b[4][1], b[:implicit][1]))
# a plate (free above and below) of n planes, layers from the bottom with interfaces at fractions of a gap
function plate(n, mats, zi; s=1.0, load=0.0)                     # zi: heights in h, plane 1 at 0; a node on an interface takes the material above, the gap below it is all lower
    edges = [-1.0; zi; 1e9]; at(z) = mats[findfirst(z .< edges[2:end])]
    node = [sc(at(k - 1.0), s) for k in 1:n]; gap = Dict{Int,NTuple{3,Float64}}(1 => sc(at(0.5), s)); special = Set((1, n))
    an = Dict{Int,NTuple{12,Float64}}(); gap[1] = node[1]; gap[n-1] = node[n]
    for (i, z) in enumerate(zi); k = ceil(Int, z); f = z - (k - 1); gap[k], an[k] = backus([(j - 0.5) / 1000 < f ? sc(mats[i], s) : sc(mats[i+1], s) for j in 1:1000]); push!(special, k, k + 1); end
    layerRows(W, node, gap, special; load, aniso=an), n
end
s0(vp) = (0.3 / vp)^2
println("== stability, max|G|-1 per step over 44 wavenumbers")
for (nm, m) in (("Poisson", lid), ("lam = 3 mu", mat(3.3, 8.0, 8.0 / sqrt(5))), ("lam = 0", mat(3.3, 8.0, 8 / sqrt(2)))); r, n = plate(16, [m], Float64[]; s=s0(8.1)); println("  free plate, $nm: ", gr(r, n)); end
for f in (0.0, 0.1, 0.5, 0.9); r, n = plate(18, [lm, tz, lid, crust], [4 + f, 9 + f, 14 + f]; s=s0(10.9)); println("  660, 410, Moho at fraction $f: ", gr(r, n)); end
for L in (0.1, 0.5, 2.0); r, n = plate(16, [lid], Float64[]; s=s0(8.1), load=L); println("  mass load $L rho h: ", gr(r, n)); end
println("== accuracy: relative frequency error of the modes (k = 2 march) against fine finite elements, one interface at fraction f")
for (name, mats) in (("Moho", [lid, crust]), ("410", [mat(3.54, 8.9, 4.77), mat(3.72, 9.13, 4.93)] |> reverse), ("660", [lm, mat(3.99, 10.27, 5.57)]))
    for f in (0.0, 0.25, 0.5, 0.75)
        s = s0(10.9); r, n = plate(21, mats, [14 + f]; s); lay = [(14 + f, sc(mats[1], s)), (6 - f, sc(mats[2], s))]; e = String[]
        for (sh, kx) in ((true, 0.3), (false, 0.3), (true, 0.42), (false, 0.42)), wl in (kx > 0.4 ? (15.0,) : (15.0, 10.0))
            vs = sqrt(mats[2][3] * s / mats[2][1]); wt = 2π * vs / wl; ref = refModes(lay, kx, 1.5wt; sh, ne=12); w = ref[argmin(abs.(ref .- wt))]
            A = schemeModes(r, n, kx); push!(e, @sprintf("%s %2.0f nodes/wl %+.2f %%", sh ? "SH" : "P-SV", wl, 100(A[argmin(abs.(A .- w))] / w - 1)))
        end
        println("  $name f = $f: ", join(e, " | "))
    end
end
