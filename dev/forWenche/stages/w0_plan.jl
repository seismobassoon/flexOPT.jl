# W0: what will be computed, how big it is; builds and caches the solver matrices.
weEv = weEvents(CFG, weR)
weDisks = vcat([(:force, weR)], [(:moment, r) for r in sort(unique(e.S.r for e in weEv); rev=true)])
weω = weFrequencies(CFG); nθ = length(0:CFG.θstep:180); nrad = length(weVox.radii); nd = sum(length(e.data) for e in weEv)
GB(np) = length(weω) * np * nrad * nθ * 8 / 1e9
tEnd = maximum(d.t2 for e in weEv for d in e.data) + CFG.ramp
tEnd < CFG.tlen || error("the last window ends at $tEnd s, after tlen = $(CFG.tlen) s")
fc = CFG.filter.kind in (:bandpass, :lowpass) ? CFG.filter.fmax : chooseFmax(CFG)
@printf("SGT frequencies: 0 to %.4f Hz (%.1f s), %d values (corner of the filter: %.4f Hz)\n", chooseFmax(CFG), 1 / chooseFmax(CFG), length(weω), fc)
@printf("disk: %d radii x %d angles\n", nrad, nθ)
@printf("SGT storage: receiver %.2f GB + %d source depths x %.2f GB = %.1f GB\n", GB(10), length(weDisks) - 1, GB(20), GB(10) + (length(weDisks) - 1) * GB(20))
@printf("memory needed by w2: about %.1f GB\n", GB(30) + 2)
@printf("voxels: %d in %d layers, unknowns N = %d (dlnVp + dlnVs)\n", weVox.n, weVox.nlay, 2weVox.n)
@printf("data: %d in %d events; A: %.3f GB%s\n", nd, length(weEv), nd * 2weVox.n * 4 / 1e9 * (CFG.amplitude ? 2 : 1), CFG.amplitude ? " (traveltime + amplitude)" : "")
for (r, dl) in ((CFG.layers[1], weVox.dlat[1]), (CFG.layers[end] - 1, weVox.dlat[end]))
    m = elasticMaterials(weModel, _zoneOfRadius(weModel, r), r / weR); λ = sqrt(m.L / m.ρ) / fc
    @printf("at r = %.0f km: S wavelength at the corner %.0f km; voxel %.0f km, its points at most %.0f km apart; θ step %.0f km\n",
            r, λ, deg2rad(dl) * r, CFG.quadKm, deg2rad(CFG.θstep) * r)
end
println("disks for w1 (--job=n):"); for (i, (f, r)) in enumerate(weDisks); println("  ", i, "  ", f === :force ? "receiver (surface)" : @sprintf("source, depth %.1f km", weR - r)); end
println("events for w2 (--job=n):"); for (i, e) in enumerate(weEv); println("  ", i, "  ", e.id, "  ", length(e.data), " data"); end
weSystems(CFG, weModel); println("solver matrices ready")
