# dev/new_Paul_models/interfaces_check.jl -- check lib/paulInterfaces.jl on one StagYY snapshot:
# (1) with h = 0 the feet/normals are those of the circles of paulOPT5UChi (round-off);
# (2) with the StagYY topography: normals are unit, orthogonal to the curve, foot + d n = p; how far the true
#     normals tilt from radial, and how many nodes (of the dx = 20 km disk) carry a stored entry.
P = @__DIR__
include(joinpath(P, "..", "common", "devBootstrap.jl"))
include(joinpath(P, "stages", "env.jl")); include(joinpath(P, "lib", "paulStagYY.jl")); include(joinpath(P, "lib", "paulInterfaces.jl"))
using Printf
D = get(ENV, "PAUL_MODELS_DIR", "/Users/nobuaki/IPGP Dropbox/nobuaki fuji/PhysChemSelfConsistantModels_for_neutrino_and_seismic")
model, snap = get(ENV, "PAUL_IFACE_MODEL", "G1m20_sb11"), get(ENV, "PAUL_IFACE_SNAP", "03140")
topo = stagyyTopography(listStagYYSnapshots(joinpath(D, model, "Output"))[snap]["cs"])
R, Rcmb, dx = 6371e3, 3480e3, 20e3
ax = (collect(-(R + 3dx):dx:(R + 3dx)), collect(-(R + 3dx):dx:(R + 3dx)))
c0 = RadialInterface(R, topo.φ, zero(topo.top))
err0 = maximum(let f = interfaceFoot(c0, p), r = hypot(p...)
        max(abs(f[3] - (r - R)), hypot(f[2][1] - p[1] / r, f[2][2] - p[2] / r) * R)
    end for p in ((R + 7e3) .* (cos(a), sin(a)) for a in range(0, 2π; length = 3001)))
@printf("h = 0: max |d − (r − R)|, R·|n − r̂| over 3001 points: %.2e m\n", err0)
for (name, R0, h) in (("surface", R, topo.top), ("CMB", Rcmb, topo.cmb))
    c = RadialInterface(R0, topo.φ, h)
    tab = interfaceTable(c, ax, 1.5dx)
    tilt = 0.0; worst = 0.0
    for (I, (xb, n, d)) in tab
        p = (ax[1][I[1]], ax[2][I[2]])
        worst = max(worst, hypot(xb[1] + d * n[1] - p[1], xb[2] + d * n[2] - p[2]), abs(hypot(n...) - 1) * R0)
        _, T, _ = curvePoint(c, atan(xb[2], xb[1]))
        worst = max(worst, abs(n[1] * T[1] + n[2] * T[2]) / hypot(T...) * R0)
        r = hypot(xb...); tilt = max(tilt, acosd(clamp((n[1] * xb[1] + n[2] * xb[2]) / r, -1, 1)))
    end
    @printf("%-7s topography %+.1f … %+.1f km: %d nodes stored (of %d), max tilt from radial %.3f°, consistency %.1e m\n",
        name, minimum(h) / 1e3, maximum(h) / 1e3, length(tab), length(ax[1])^2, tilt, worst)
end
