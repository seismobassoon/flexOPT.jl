# dev/spherical25D_dec2026/compareB_sb11.jl -- PREM against Paul's sb11 in 2.5-D (30 Dec 2026, N. Fuji's card
# "dx 12,5 km, isotrope"): runB_sb11.sh marches (Voigt-isotropic PREM + Q, and the same × (1 + δ) of G1m20_sb11_03140
# turned about the source axis), 30° thrust at 200 km, m = 0 and 1, dx 12.5 km. One row per order, three components,
# order trace × cos mφ (sin mφ for v_φ), φ = 30°; velocity, causal Butterworth 2–20 mHz order 4; PREM (black),
# sb11 (red dashed), sb11 − PREM (blue); each station divided by the PREM max of that panel and station.
using JLD2, Printf, CairoMakie, LinearAlgebra, DSP
flexopt_root = normpath(joinpath(@__DIR__, "..", "..")); dir = joinpath(flexopt_root, "data", "dev", "spherical25D_dec2026")
φ = deg2rad(30.0); f1, f2 = 2e-3, 0.02; Tmax = 2500.0; gainDeg = parse(Float64, get(ENV, "SPH25_GAIN", "3.2"))
anom = get(ENV, "SB11_NAME", "G1m20_sb11_03140"); ms = (0, 1)
base(m) = "visco_time_mt989711_m$(m)_dx12.5_Gregbm_B5.0_L5_sf0.05_f0.15_tau7.5_T2500.0_iso"
P = Dict(m => JLD2.load(joinpath(dir, base(m) * ".jld2")) for m in ms)
S = Dict(m => JLD2.load(joinpath(dir, base(m) * "_" * anom * ".jld2")) for m in ms)
θd = collect(5.0:5.0:180.0)
ts = P[0]["ts"]; Δt = ts[2] - ts[1]; sel = ts .<= Tmax
vel(t2, U) = (V = zeros(size(U)); V[2:end-1, :] .= (U[3:end, :] .- U[1:end-2, :]) ./ (t2[3:end] .- t2[1:end-2]); V)
comps = ("v_r", "v_θ", "v_φ"); keysU = ("ur", "uθ", "uφ"); ang(m, c) = c == 3 ? sin(m * φ) : cos(m * φ)
bw = digitalfilter(Bandpass(f1, f2), Butterworth(4); fs = 1 / Δt)
filtAll(X) = hcat([filt(bw, X[:, j]) for j in 1:size(X, 2)]...)
for m in ms; @assert S[m]["ts"] == P[m]["ts"] "time axes differ (m = $m)"; end
fig = Figure(size = (2100, 1500 * length(ms)))
Label(fig[0, 1:3], "2.5-D time viscoelastic, dx 12.5 km, Voigt-isotropic PREM + Q (black) and Paul's $(anom) (red dashed), " *
      "difference sb11 − PREM (blue)\n30° thrust at 200 km by azimuthal order, φ = 30°, velocity, Butterworth 2–20 mHz causal; " *
      "each station scaled by the PREM max", fontsize = 22)
println("relative difference ‖sb11 − PREM‖ / ‖PREM‖, t ≤ $(Tmax) s, 2–20 mHz  [all stations | per-station normalised]")
for (row, m) in enumerate(ms), c in 1:3
    ax = Axis(fig[row, c], xlabel = "time (s)", ylabel = c == 1 ? "m = $m: epicentral distance (°)" : "", title = "m = $m, " * comps[c])
    a = ang(m, c); abs(a) < 1e-12 && continue
    Xp = filtAll(a .* vel(ts, P[m][keysU[c]])); Xs = filtAll(a .* vel(ts, S[m][keysU[c]])); D = Xs .- Xp
    pm = [max(maximum(abs, Xp[sel, j]), 1e-300) for j in 1:length(θd)]
    @printf("m = %d %-5s %8.3f %8.3f\n", m, comps[c], norm(D[sel, :]) / norm(Xp[sel, :]), norm(D[sel, :] ./ pm') / norm(Xp[sel, :] ./ pm'))
    for (j, th) in enumerate(θd)
        gn = gainDeg / pm[j]
        lines!(ax, ts[sel], th .+ gn .* Xp[sel, j], color = :black, linewidth = 1.0)
        lines!(ax, ts[sel], th .+ gn .* Xs[sel, j], color = :red, linewidth = 1.2, linestyle = :dash)
        lines!(ax, ts[sel], th .+ gn .* D[sel, j], color = :blue, linewidth = 0.9)
    end
end
out = get(ENV, "SPH25_OUT", joinpath(@__DIR__, "outputs")); mkpath(out)
fn = joinpath(out, "compareB_PREM_vs_sb11.png"); save(fn, fig, px_per_unit = 2); println("figure -> ", fn)
