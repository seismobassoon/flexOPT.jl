# dev/spherical25D_dec2026/compareB_prem.jl -- figure B, PREM branch (29 Dec 2026): flexOPT 1-D spherical (OPT5 h 2.5 km,
# frequency, PREM + Q, reference, black) against the 2.5-D time viscoelastic march (dx 8.3 km, regular source + Nitsche,
# SLS to 0.15 Hz, red dashed); 30° thrust at 200 km, φ = 30°, velocity, Butterworth causal 2–80 mHz order 4 for both,
# three components; per-station normalisation by the max of flexOPT 1-D (N. Fuji, 21 Dec 2026, as figure A).
# Orders summed: SPH25_MLIST (default "0 1 2"). A draft with "0 1" says in its title that m = 2 is missing.
# SPH25_PERM=1 (29 Dec 2026): one row per order, flexOPT 1-D with the source restricted to that order
# (ref1D_mt_d200_orders_*, ref1D_fine.jl with SPH25_MT=orders) against the 2.5-D order × cos mφ (sin mφ for v_φ).
# SPH25_F2: upper corner of the Butterworth (default 0.08 Hz; 0.04 to look at grid dispersion).
using JLD2, Printf, CairoMakie, LinearAlgebra, DSP
flexopt_root = normpath(joinpath(@__DIR__, "..", "..")); dir = joinpath(flexopt_root, "data", "dev", "spherical25D_dec2026")
τs = parse(Float64, get(ENV, "SPH25_TAU", "7.5")); t0 = parse(Float64, get(ENV, "SPH25_T0", "30")); Tmax = 2500.0
φ = deg2rad(parse(Float64, get(ENV, "SPH25_PHI", "30"))); f1 = 2e-3; f2 = parse(Float64, get(ENV, "SPH25_F2", "0.08")); gainDeg = parse(Float64, get(ENV, "SPH25_GAIN", "3.2"))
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
bw = digitalfilter(Bandpass(f1, f2), Butterworth(4); fs = 1 / Δt)
filtAll(X) = hcat([filt(bw, X[:, j]) for j in 1:size(X, 2)]...)
sel = ts .<= Tmax; fl = @sprintf("%g", 1e3 * f2)
if get(ENV, "SPH25_PERM", "0") == "1"
    # SPH25_REFWI (29 Dec): reference with another ω_I·T (file suffix _wi<value>, ref1D_fine.jl SPH25_OMEGAI); with ln 10⁴ the
# 1-D synthesis grows a late artefact (×exp(ω_I t), ≈ 2× the P/S peak at θ = 25°, t > 2300 s, 2–20 mHz), ln 100 does not.
wiTag = haskey(ENV, "SPH25_REFWI") ? "_wi" * ENV["SPH25_REFWI"] : ""
rO = JLD2.load(joinpath(dir, "ref1D_mt_d200_orders_OPT5h2.5_Q_f0.15_dth5.0_phi30.0$(wiTag).jld2"))
    fig = Figure(size = (2100, 1500 * length(ms)))
    Label(fig[0, 1:3], "PREM + Q, 30° thrust at 200 km split by azimuthal order, φ = 30°, velocity, Butterworth 2–$(fl) mHz causal\n" *
          "flexOPT 1-D spherical OPT5, frequency$(isempty(wiTag) ? "" : ", ω_I T = ln(1/" * ENV["SPH25_REFWI"] * ")"), source restricted to order m (black), 2.5-D time viscoelastic dx 8.3 km, order m (red dashed); each station scaled by the flexOPT 1-D max", fontsize = 22)
    println("relative L2, 2.5-D time order m against flexOPT 1-D restricted to m, t ≤ $(Tmax) s, 2–$(fl) mHz  [raw | per-station normalised]")
    for (row, m) in enumerate(ms)
        rm = rO["m$m"]
        R = [filtAll(series(rm, getfield(rm, Symbol(k)), ts)) for k in keysU]
        X = [filtAll(ang(m, c) .* vel(T[m]["ts"], T[m][keysU[c]])) for c in 1:3]
        for c in 1:3
            nr = norm(R[c][sel, :]); big = nr > 1e-6 * maximum(norm(R[k][sel, :]) for k in 1:3)
            pm = [max(maximum(abs, R[c][sel, j]), 1e-300) for j in 1:length(θd)]
            big ? @printf("m = %d %-5s %8.3f %8.3f\n", m, comps[c], norm(X[c][sel, :] .- R[c][sel, :]) / nr,
                          norm((X[c][sel, :] .- R[c][sel, :]) ./ pm') / norm(R[c][sel, :] ./ pm')) :
                  @printf("m = %d %-5s  (zero for this order: 1-D %.1e, 2.5-D %.1e)\n", m, comps[c], nr, norm(X[c][sel, :]))
            ax = Axis(fig[row, c], xlabel = "time (s)", ylabel = c == 1 ? "m = $m: epicentral distance (°)" : "", title = "m = $m, " * comps[c])
            big || continue
            for (j, th) in enumerate(θd)
                gn = gainDeg / pm[j]
                lines!(ax, ts[sel], th .+ gn .* R[c][sel, j], color = :black, linewidth = 1.0)
                lines!(ax, ts[sel], th .+ gn .* X[c][sel, j], color = :red, linewidth = 1.2, linestyle = :dash)
            end
        end
    end
    out = get(ENV, "SPH25_OUT", joinpath(@__DIR__, "outputs")); mkpath(out)
    fn = joinpath(out, "compareB_PREM_m$(join(ms))_perm$(f2 == 0.08 ? "" : "_f" * fl)$(wiTag).png"); save(fn, fig, px_per_unit = 2); println("figure -> ", fn)
    exit()
end
# 30 Dec 2026: with SPH25_REFWI the full reference is the whole thrust of the per-order file (thrust30_upper, = the 23 Dec
# reference exactly, made there with ω_I·T = ln(1/REFWI)), so the m = 0 + 1 + 2 sum is compared with ω_I·T = ln 100 too
wiTag = haskey(ENV, "SPH25_REFWI") ? "_wi" * ENV["SPH25_REFWI"] : ""
isempty(wiTag) || (r1 = JLD2.load(joinpath(dir, "ref1D_mt_d200_orders_OPT5h2.5_Q_f0.15_dth5.0_phi30.0$(wiTag).jld2"))["thrust30_upper"])
ref = [series(r1, getfield(r1, Symbol(k)), ts) for k in keysU]
tim = [sum(ang(m, c) .* vel(T[m]["ts"], T[m][keysU[c]]) for m in ms) for c in 1:3]
ref = filtAll.(ref); tim = filtAll.(tim)
pmax(c) = [max(maximum(abs, ref[c][sel, j]), 1e-300) for j in 1:length(θd)]
println("relative L2 of the 2.5-D time march (m = ", join(ms, " + "), ") against flexOPT 1-D, t ≤ $(Tmax) s  [raw | per-station normalised]")
for c in 1:3
    w = pmax(c)'
    @printf("%-5s %8.3f %8.3f\n", comps[c], norm(tim[c][sel, :] .- ref[c][sel, :]) / norm(ref[c][sel, :]),
            norm((tim[c][sel, :] .- ref[c][sel, :]) ./ w) / norm(ref[c][sel, :] ./ w))
end
draft = isempty(missingM) ? "" : "DRAFT — order(s) m = $(join(missingM, ", ")) MISSING from the 2.5-D sum (m = $(join(ms, " + ")) only)\n"
fig = Figure(size = (2100, 1500))
Label(fig[0, 1:3], draft * "PREM + Q, 30° thrust at 200 km, φ = 30°, velocity, Butterworth 2–$(fl) mHz causal\n" *
      "flexOPT 1-D spherical OPT5, frequency$(isempty(wiTag) ? "" : ", ω_I T = ln(1/" * ENV["SPH25_REFWI"] * ")"), reference (black), 2.5-D time viscoelastic dx 8.3 km (red dashed); each station scaled by the flexOPT 1-D max",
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
fn = joinpath(out, (isempty(missingM) ? "compareB_PREM_m$(join(ms))" : "compareB_PREM_draft_m$(join(ms))") * (f2 == 0.08 ? "" : "_f" * fl) * wiTag * ".png")
save(fn, fig, px_per_unit = 2); println("figure -> ", fn)
