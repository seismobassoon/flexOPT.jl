# (Claude, 31 Dec 2026)  Size of the ellipticity correction for our traces:  julia --project=. -t N dev/cmbSGT/inv/ellipticityTest.jl YEAR_DIR ...
include(joinpath(@__DIR__, "..", "env.jl")); include(joinpath(@__DIR__, "scatterKernels.jl")); include(joinpath(@__DIR__, "ellipticity.jl")); using DelimitedFiles
m = planet1D.getSet1Dmodel!(:PREM); r, e = ellipticityProfile(m); println("1/ε at the surface, CMB, ICB: ", [round(1 / e[round(Int, x)]; digits=1) for x in (6371, 3480, 1221)], "  (Kennett & Gudmundsson style values: 298.3, about 390, about 415)")
pk = ellipticityLeg(m, 6371.0, :pkikp); P1 = ellipticityLeg(m, 3520.0, :down); K1 = ellipticityLeg(m, 3520.0, :core); d1(x) = round(Int, x * 10) + 1
println("times on the sphere: PKIKP 135 deg ", round(pk.T[d1(135)]; digits=1), " s; P to 3520 km at 20 deg ", round(P1.T[d1(20)]; digits=1), " s; core leg at 115 deg ", round(K1.T[d1(115)]; digits=1), " s")
for (la, az, s) in ((90.0, 0.0, "pole"), (0.0, 0.0, "equator, northwards"), (0.0, π / 2, "equator, eastwards")); println("PKIKP 135 deg from ", s, ": ", round(ellipticityTime(pk, la, deg2rad(135), az); digits=2), " s"); end
# reciprocity: the two ends of a surface to surface ray
a = distAz(-20.0, -70.0, 40.0, 100.0); b = distAz(40.0, 100.0, -20.0, -70.0); println("both directions: ", ellipticityTime(pk, -20.0, a...), " ", ellipticityTime(pk, 40.0, b...))
q(x) = (s = sort(x); n = length(s); round.(s[[1, max(1, n ÷ 20), (n + 1) ÷ 2, max(1, 19n ÷ 20), n]]; digits=2))
for O in ARGS
    ev, _ = readdlm(joinpath(O, "moment_tensors.csv"), ','; header=true); id = string.(ev[:, 1]); tr, hd = readdlm(joinpath(O, "data", "waves.csv"), ','; header=true); col(n) = tr[:, findfirst(==(n), vec(hd))]; ab = Float64[]; di = Float64[]; med = Float64[]
    for n in 1:size(tr, 1)
        k = findfirst(==(string(col("event")[n])), id); (k === nothing || col("dist")[n] > 139) && continue; la, lo = geocentric(ev[k, 2]), Float64(ev[k, 3]); sl, so = geocentric(col("stlat")[n]), Float64(col("stlon")[n]); Δ, az = distAz(la, lo, sl, so); t0 = ellipticityTime(pk, la, Δ, az); push!(ab, t0)
        for (a1, o1, a2, o2) in ((la, lo, sl, so), (sl, so, la, lo)), x in (12.0, 20.0, 30.0), off in (-20.0, 0.0, 20.0)                                         # scatterers near the source, near the station
            _, z = distAz(a1, o1, a2, o2); z += deg2rad(off); c = asind(clamp(sind(a1) * cosd(x) + cosd(a1) * sind(x) * cos(z), -1, 1)); o = o1 + atand(sin(z) * sind(x) * cosd(a1), cosd(x) - sind(a1) * sind(c))
            D2 = distAz(a2, o2, c, o); isfinite(K1.T[clamp(round(Int, rad2deg(D2[1]) * 10) + 1, 1, 1801)]) || continue
            push!(di, ellipticityTime(P1, a1, deg2rad(x), z) + ellipticityTime(K1, a2, D2...) - t0)
        end
    end
    println(basename(O), ": ", length(ab), " traces; PKIKP itself (absorbed by the alignment on its peak), min 5 % median 95 % max: ", q(ab), " s; scattered path minus PKIKP (not absorbed): ", q(di), " s, ", length(di), " points")
end
