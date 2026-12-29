# dev/spherical25D_dec2026/compareB_prem.jl -- figure B, PREM branch (29 Dec 2026): flexOPT 1-D spherical (OPT5 h 2.5 km,
# frequency, PREM + Q, reference, black) against the 2.5-D time viscoelastic march (dx 8.3 km, regular source + Nitsche,
# SLS to 0.15 Hz, red dashed); 30° thrust at 200 km, φ = 30°, velocity, Butterworth causal 2–80 mHz order 4 for both,
# three components; per-station normalisation by the max of flexOPT 1-D (N. Fuji, 21 Dec 2026, as figure A).
# Orders summed: SPH25_MLIST (default "0 1 2"). A draft with "0 1" says in its title that m = 2 is missing.
using JLD2, Printf, CairoMakie, LinearAlgebra, DSP
flexopt_root = normpath(joinpath(@__DIR__, "..", "..")); dir = joinpath(flexopt_root, "data", "dev", "spherical25D_dec2026")
τs = parse(Float64, get(ENV, "SPH25_TAU", "7.5")); t0 = parse(Float64, get(ENV, "SPH25_T0", "30")); Tmax = 2500.0
φ = deg2rad(parse(Float64, get(ENV, "SPH25_PHI", "30"))); f1, f2 = 2e-3, 80e-3; gainDeg = parse(Float64, get(ENV, "SPH25_GAIN", "3.2"))
ms = parse.(Int, split(get(ENV, "SPH25_MLIST", "0 1 2"))); missingM = setdiff(0:2, ms)
G(ω) = τs * sqrt(π) * exp(-(ω * τs / 2)^2 - im * ω * t0)
r1 = JLD2.load(joinpath(dir, get(ENV, "SPH25_REFFILE", "ref1D_mt_d200_thrust30_OPT5h2.5_Q_f0.15_dth5.0_phi30.0.jld2")))["thrust30"]
θd = r1.θdeg
tFile(m) = joinpath(dir, "visco_time_mt989711_m$(m)_dx8.3_Gregbm_B5.0_L5_sf0.15_f0.15_tau7.5_T2500.0.jld2")
T = Dict(m => JLD2.load(tFile(m)) for m in ms)
ts = T[ms[1]]["ts"]; Δt = ts[2] - ts[1]
D(ωc) = im * sin(ωc * Δt) / Δt
function series(ref, U, tt)
    V = U .* [(ωc = ω - im * ref.ωI; D(ωc) * G(ωc)) for ω in ref.ω]; Δω = 2π / ref.tlen; nω = length(ref.ω)
    [(0.5 * real(V[1, ir]) + sum(real(V[k, ir] * cis(ref.ω[k] * t)) for k in 2:nω)) * Δω / π * exp(ref.ωI * t) for t in tt, ir in 1:size(V, 2)]
end
interpRows(t2, U, t) = reduce(vcat, permutedims.([begin k = clamp(searchsortedlast(t2, τ), 1, length(t2) - 1); a = (τ - t2[k]) / (t2[k+1] - t2[k]);
    (1 - a) .* U[k, :] .+ a .* U[k+1, :] end for τ in t]))
vel(t2, U) = (V = zeros(size(U)); V[2:end-1, :] .= (U[3:end, :] .- U[1:end-2, :]) ./ (t2[3:end] .- t2[1:end-2]); interpRows(t2, V, ts))
comps = ("v_r", "v_θ", "v_φ"); keysU = ("ur", "uθ", "uφ"); ang(m, c) = c == 3 ? sin(m * φ) : cos(m * φ)
ref = [series(r1, getfield(r1, Symbol(k)), ts) for k in keysU]
tim = [sum(ang(m, c) .* vel(T[m]["ts"], T[m][keysU[c]]) for m in ms) for c in 1:3]
bw = digitalfilter(Bandpass(f1, f2), Butterworth(4); fs = 1 / Δt)
filtAll(X) = hcat([filt(bw, X[:, j]) for j in 1:size(X, 2)]...)
ref = filtAll.(ref); tim = filtAll.(tim)
sel = ts .<= Tmax; pmax(c) = [max(maximum(abs, ref[c][sel, j]), 1e-300) for j in 1:length(θd)]
println("relative L2 of the 2.5-D time march (m = ", join(ms, " + "), ") against flexOPT 1-D, t ≤ $(Tmax) s  [raw | per-station normalised]")
for c in 1:3
    w = pmax(c)'
    @printf("%-5s %8.3f %8.3f\n", comps[c], norm(tim[c][sel, :] .- ref[c][sel, :]) / norm(ref[c][sel, :]),
            norm((tim[c][sel, :] .- ref[c][sel, :]) ./ w) / norm(ref[c][sel, :] ./ w))
end
draft = isempty(missingM) ? "" : "DRAFT — order(s) m = $(join(missingM, ", ")) MISSING from the 2.5-D sum (m = $(join(ms, " + ")) only)\n"
fig = Figure(size = (2100, 1500))
Label(fig[0, 1:3], draft * "PREM + Q, 30° thrust at 200 km, φ = 30°, velocity, Butterworth 2–80 mHz causal\n" *
      "flexOPT 1-D spherical OPT5, frequency, reference (black), 2.5-D time viscoelastic dx 8.3 km (red dashed); each station scaled by the flexOPT 1-D max",
      fontsize = 22, color = isempty(missingM) ? :black : :darkred)
for c in 1:3
    ax = Axis(fig[1, c], xlabel = "time (s)", ylabel = c == 1 ? "epicentral distance (°)" : "", title = comps[c])
    pm = pmax(c)
    for (j, th) in enumerate(θd)
        gn = gainDeg / pm[j]
        lines!(ax, ts[sel], th .+ gn .* ref[c][sel, j], color = :black, linewidth = 1.0)
        lines!(ax, ts[sel], th .+ gn .* tim[c][sel, j], color = :red, linewidth = 1.2, linestyle = :dash)
    end
end
out = get(ENV, "SPH25_OUT", joinpath(@__DIR__, "outputs")); mkpath(out)
fn = joinpath(out, isempty(missingM) ? "compareB_PREM.png" : "compareB_PREM_draft_m$(join(ms)).png")
save(fn, fig, px_per_unit = 2); println("figure -> ", fn)
