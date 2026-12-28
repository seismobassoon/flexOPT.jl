# dev/spherical25D_dec2026/source_parts.jl -- which moment component of the 2.5-D point source loses S amplitude? (21 Dec 2026)
# 2.5-D time viscoelastic (dx 25 km, τ 30 s) against flexOPT 1-D, one Cartesian part at a time, PREM phase windows.
# Mzz alone is marched; Mxx = Myy, Mxz and Mxx = −Myy follow by linearity from the thrust runs of figure A
# (M/1e18: Mzz 0.8660, Mxx −0.8660, Myy 0, Mxz −0.5). ref1D_mt.jl with SPH25_MT=parts gives the references.
src = read(joinpath(@__DIR__, "compare3_mt.jl"), String)
include_string(Main, src[1:prevind(src, first(findfirst("tr = Dict{String", src)))], joinpath(@__DIR__, "compare3_mt.jl"))
include(joinpath(flexopt_root, "dev", "raytheory", "lib", "rayTheory.jl"))
prem = readDSMModel(joinpath(flexopt_root, "dataInput", "model", "earth", "PREM.psv.model"))
refs = JLD2.load(joinpath(dir, "ref1D_mt_d590_parts_OPT5_Q_f0.05_dth5.0_phi30.0.jld2"))
fz = only(filter(f -> occursin(r"^visco_time_mt\d+_m0_dx25\.0_Gpt_B5\.0_L5_tau30\.0_T2500\.0\.jld2$", f) && !occursin("mt536898_", f), readdir(dir)))
Z = JLD2.load(joinpath(dir, fz)); println("Mzz run: ", fz)
bw = digitalfilter(Bandpass(f1, f2), Butterworth(4); fs = 1 / Δt); flt(X) = hcat([filt(bw, X[:, j]) for j in 1:size(X, 2)]...)
V(R, c) = flt(vel(R["ts"], R[keysU[c]], R["dt"]))
s60 = sqrt(3) / 2; th = [[V(T[m+1], c) for c in 1:3] for m in 0:2]; zz = [V(Z, c) for c in 1:3]
parts = Dict("Mzz" => (0, zz), "Mh" => (0, [(s60 .* zz[c] .- th[1][c]) ./ (s60 / 2) for c in 1:3]),
             "Mxz" => (1, [th[2][c] ./ -0.5 for c in 1:3]), "Md" => (2, [th[3][c] ./ (-s60 / 2) for c in 1:3]))
arr(ph, Δ) = (a = try taupArrivals(prem, ph, 590.0, Δ) catch; [] end; isempty(a) ? NaN : minimum(x.time for x in a))
O = Dict(k => [ang(m, c) .* U[c] for c in 1:3] for (k, (m, U)) in parts)
Rf = Dict(k => [flt(series(refs[k], getfield(refs[k], Symbol(keysU[c])), ts)) for c in 1:3] for k in keys(parts))
for D in (O, Rf); D["explosion"] = [D["Mzz"][c] .+ D["Mh"][c] for c in 1:3]; D["CLVD"] = [D["Mzz"][c] .- 0.5 .* D["Mh"][c] for c in 1:3]; end
for (lo, hi) in ((30, 90), (30, 60))
    println("stations $(lo)–$(hi)°: L2 / amplitude ratio (2.5-D / 1-D), window T − 45 … T + 100 s; max: 1-D amplitude in the window")
    for k in ("Mzz", "Mh", "explosion", "CLVD", "Mxz", "Md")
        @printf("  %-10s", k)
        for (ph, c) in (("P", 1), ("S", 1), ("S", 2), ("S", 3), ("ScS", 2))
            n2 = d2 = xr = mx = 0.0
            for (j, Δ) in enumerate(θd)
                lo <= Δ <= hi || continue; t = arr(ph, Δ); isnan(t) && continue
                w = (ts .>= t + t0 - 45) .& (ts .<= t + t0 + 100); x = O[k][c][w, j]; r = Rf[k][c][w, j]
                n2 += sum(abs2, x .- r); d2 += sum(abs2, r); xr += dot(x, r); mx = max(mx, maximum(abs, r))
            end
            d2 < 1e-60 ? @printf(" | %-3s %s %-22s", ph, comps[c], "-") : @printf(" | %-3s %s %.3f %+.3f %.1e", ph, comps[c], sqrt(n2 / d2), xr / d2, mx)
        end
        println()
    end
end
