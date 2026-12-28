# dev/spherical25D_dec2026/compare3_mt.jl -- figure A (N. Fuji 20 Dec 2026): four methods, three components, velocity.
# flexOPT 1-D spherical (OPT5, frequency, Q), 2.5-D frequency (a(ω) of DSM at the complex ω), 2.5-D time viscoelastic
# (memory variables, SLS), DSM (Tokyo code, grey control); 30° thrust at 590 km (point source, Γ_M), orders m = 0, 1, 2
# summed on φ = 30°: u_r, u_θ = Σ U_m cos mφ, u_φ = Σ U_m sin mφ. Velocity (frequency side × i sin(ω_cΔt)/Δt, time side
# central difference), Butterworth causal 2–20 mHz order 4 for all; raw traces, one scale per component (exaggerated).
using JLD2, Printf, CairoMakie, LinearAlgebra, DSP
flexopt_root = normpath(joinpath(@__DIR__, "..", "..")); dir = joinpath(flexopt_root, "data", "dev", "spherical25D_dec2026")
τs = parse(Float64, get(ENV, "SPH25_TAU", "30")); t0 = parse(Float64, get(ENV, "SPH25_T0", "90")); Tmax = 2500.0
φ = deg2rad(parse(Float64, get(ENV, "SPH25_PHI", "30"))); dxk = 25.0; f1, f2 = 2e-3, 20e-3; gainDeg = parse(Float64, get(ENV, "SPH25_GAIN", "3.2"))
G(ω) = τs * sqrt(π) * exp(-(ω * τs / 2)^2 - im * ω * t0)
refFile(k) = joinpath(dir, "ref1D_mt_d590_thrust30_$(k)_Q_f0.05_dth5.0_phi30.0.jld2")
r1 = JLD2.load(refFile("OPT5"))["thrust30"]; rD = JLD2.load(refFile("DSMconv_ref"))["thrust30"]
θd = r1.θdeg
# SPH25_ATAG: source / coupling tag of the runs (Gpt = old Dirac, Gregbm = regular source + Nitsche, 22 Dec 2026)
aTag = get(ENV, "SPH25_ATAG", "Gpt")
# SPH25_FTAG: tag of the frequency runs if different (22 Dec 2026: freq with the hat CMB/ICB coupling, 3-5x cheaper LU)
fTag = get(ENV, "SPH25_FTAG", aTag)
files(mode) = [filter(f -> occursin("visco_$(mode)_mt536898_", f) && occursin("_m$(m)_dx25.0_$(mode == "time" ? aTag : fTag)_", f) && !occursin("series", f), readdir(dir)) for m in 0:2]
T = [JLD2.load(joinpath(dir, only(f))) for f in files("time")]
haveF = all(!isempty, files("freqDSM")); F = haveF ? [JLD2.load(joinpath(dir, only(f))) for f in files("freqDSM")] : nothing
# sample spacing of the stored traces (22 Dec 2026: the march may store every n-th step, so not T["dt"])
ts = T[1]["ts"]; Δt = ts[2] - ts[1]
D(ωc) = im * sin(ωc * Δt) / Δt
function series(ref, U, tt; taper = 0.0)   # no spectral window (N. Fuji 20 Dec: identical processing; G(f_max) ≈ 1e-10)
    nω = length(ref.ω); w = ones(nω); k0 = floor(Int, (1 - taper) * (nω - 1))
    for k in k0:nω-1; w[k+1] = 0.5 * (1 + cos(π * (k - k0) / max(1, nω - 1 - k0))); end
    V = U .* [(ωc = ω - im * ref.ωI; D(ωc) * G(ωc)) for ω in ref.ω]; Δω = 2π / ref.tlen
    [(0.5 * real(w[1] * V[1, ir]) + sum(real(w[k] * V[k, ir] * cis(ref.ω[k] * t)) for k in 2:nω)) * Δω / π * exp(ref.ωI * t) for t in tt, ir in 1:size(V, 2)]
end
interpRows(t2, U, t) = reduce(vcat, permutedims.([begin k = clamp(searchsortedlast(t2, τ), 1, length(t2) - 1); a = (τ - t2[k]) / (t2[k+1] - t2[k]);
    (1 - a) .* U[k, :] .+ a .* U[k+1, :] end for τ in t]))
vel(t2, U, dt2) = (V = zeros(size(U)); V[2:end-1, :] .= (U[3:end, :] .- U[1:end-2, :]) ./ (t2[3:end] .- t2[1:end-2]); interpRows(t2, V, ts))
comps = ("v_r", "v_θ", "v_φ"); keysU = ("ur", "uθ", "uφ"); ang(m, c) = c == 3 ? sin(m * φ) : cos(m * φ)
tr = Dict{String,Vector{Matrix{Float64}}}()
tr["flexOPT 1-D spherical"] = [series(r1, getfield(r1, Symbol(k)), ts) for k in keysU]
tr["DSM (Tokyo)"] = [series(rD, getfield(rD, Symbol(k)), ts) for k in keysU]
haveF && (tr["2.5-D freq"] = [sum(ang(m, c) .* series(r1, F[m+1][keysU[c]], ts) for m in 0:2) for c in 1:3])
tr["2.5-D time visco"] = [sum(ang(m, c) .* vel(T[m+1]["ts"], T[m+1][keysU[c]], T[m+1]["dt"]) for m in 0:2) for c in 1:3]
bw = digitalfilter(Bandpass(f1, f2), Butterworth(4); fs = 1 / Δt)
for k in keys(tr); tr[k] = [hcat([filt(bw, X[:, j]) for j in 1:size(X, 2)]...) for X in tr[k]]; end
# reference: flexOPT 1-D spherical (frequency); every L2 is ‖method − ref‖/‖ref‖ (N. Fuji, 21 Dec 2026)
refN = "flexOPT 1-D spherical"; others = [k for k in ("2.5-D freq", "2.5-D time visco", "DSM (Tokyo)") if haskey(tr, k)]
pmax(c) = [max(maximum(abs, tr[refN][c][sel0, j]), 1e-300) for j in 1:length(θd)]
sel0 = ts .<= Tmax
for (lab, win, cols) in (("t ≤ 1500 s, all stations", ts .<= 1500, θd .> 0), ("t ≤ $(Tmax) s, all stations", ts .<= Tmax, θd .> 0), ("t ≤ $(Tmax) s, θ ≥ 20°", ts .<= Tmax, θd .>= 20))
    println("relative L2 against flexOPT 1-D spherical, ", lab, "  [raw traces | each station divided by the max of flexOPT 1-D]")
    @printf("%-20s", ""); for c in 1:3; @printf("%16s", comps[c] * " raw"); end; for c in 1:3; @printf("%16s", comps[c] * " norm"); end; println()
    for a in others
        @printf("%-20s", a)
        for c in 1:3; @printf("%16.3f", norm(tr[a][c][win, cols] .- tr[refN][c][win, cols]) / norm(tr[refN][c][win, cols])); end
        for c in 1:3
            w = pmax(c)[cols]'; @printf("%16.3f", norm((tr[a][c][win, cols] .- tr[refN][c][win, cols]) ./ w) / norm(tr[refN][c][win, cols] ./ w))
        end
        println()
    end
end
sel = ts .<= Tmax
fig = Figure(size = (2100, 1500))
Label(fig[0, 1:3], "PREM + Q, 30° thrust at 590 km (point source), φ = 30°, velocity, Butterworth 2–20 mHz causal\nflexOPT 1-D spherical, frequency, reference (black), 2.5-D freq (blue), 2.5-D time viscoelastic (red dashed), DSM Tokyo (grey); dx $(dxk) km\neach station and component normalised by the max of flexOPT 1-D (same factor for the four traces)", fontsize = 16)
for c in 1:3
    ax = Axis(fig[1, c], xlabel = "time (s)", ylabel = c == 1 ? "epicentral distance (°)" : "", title = comps[c])
    pm = pmax(c)
    for (j, th) in enumerate(θd)
        gn = gainDeg / pm[j]   # per-trace normalisation by the flexOPT 1-D max (N. Fuji, 21 Dec 2026)
        lines!(ax, ts[sel], th .+ gn .* tr["DSM (Tokyo)"][c][sel, j], color = (:grey, 0.8), linewidth = 2.0)
        lines!(ax, ts[sel], th .+ gn .* tr["flexOPT 1-D spherical"][c][sel, j], color = :black, linewidth = 1.0)
        haveF && lines!(ax, ts[sel], th .+ gn .* tr["2.5-D freq"][c][sel, j], color = :blue, linewidth = 1.2)
        lines!(ax, ts[sel], th .+ gn .* tr["2.5-D time visco"][c][sel, j], color = :red, linewidth = 1.3, linestyle = :dash)
    end
end
out = get(ENV, "SPH25_OUT", joinpath(@__DIR__, "outputs")); mkpath(out)
fn = joinpath(out, "compare4_mt_thrust30_phi30_dx25_vel$(aTag == "Gpt" ? "" : "_" * aTag)$(haveF ? "" : "_noFreq").png"); save(fn, fig, px_per_unit = 2); println("figure -> ", fn)
if get(ENV, "SPH25_PERSTA", "0") == "1"
    # per-station diagnosis (N. Fuji 21 Dec: core phases / interfaces?): L2 and least-squares amplitude ratio of 2.5-D freq vs
    # flexOPT 1-D, early window (t < 0.55 θ + 330 s: P, S and surface-reflected phases before ScS/PcP at short range) and full
    a = "2.5-D freq"
    @printf("%6s %s\n", "θ (°)", join([@sprintf("%-34s", comps[c] * ": L2 early/full, ratio early/full") for c in 1:3]))
    for (j, th) in enumerate(θd)
        th % 10 == 5 || th > 60 && th % 20 != 0 && continue
        @printf("%6.0f ", th)
        for c in 1:3
            r = tr[refN][c][:, j]; x = tr[a][c][:, j]
            e = sel0 .& (ts .< 330 .+ 5.5 * th); f = sel0
            l2(w) = norm(x[w] .- r[w]) / norm(r[w]); rt(w) = dot(x[w], r[w]) / dot(r[w], r[w])
            @printf("%-34s", @sprintf("%.3f/%.3f  %.3f/%.3f", l2(e), l2(f), rt(e), rt(f)))
        end
        println()
    end
end
