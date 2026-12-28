# dev/spherical25D_dec2026/compare3_visco_vel.jl -- compare3_visco.jl in VELOCITY, Butterworth band-pass (N. Fuji,
# decision card 20 Dec 2026 18:52Z: causal, one pass, 2–20 mHz, the same for the four traces).
#   frequency side: V = i sin(ω_c Δt)/Δt · U · G(ω_c), ω_c = ω − iω_I (the central difference of the march, exactly);
#   time side: v^n = (u^{n+1} − u^{n−1}) / 2Δt from the saved march (saved every step).
# Raw traces, one scale; relative L2 recomputed. Reads the files of visco_vs_1D.jl / ref1D_fzQ.jl only.
using JLD2, Printf, CairoMakie, LinearAlgebra, DSP
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
dir = joinpath(flexopt_root, "data", "dev", "spherical25D_dec2026")
dxk = parse(Float64, get(ENV, "SPH25_DX", "25")); σg = parse(Float64, get(ENV, "SPH25_GAUSS", "1"))
band = parse(Float64, get(ENV, "SPH25_BAND", "5")); nsls = parse(Int, get(ENV, "SPH25_NSLS", "5"))
τs = parse(Float64, get(ENV, "SPH25_TAU", "30")); t0 = parse(Float64, get(ENV, "SPH25_T0", "90"))
Tmax = parse(Float64, get(ENV, "SPH25_TMAX", "2500"))
f1 = parse(Float64, get(ENV, "SPH25_BW_F1", "2e-3")); f2 = parse(Float64, get(ENV, "SPH25_BW_F2", "20e-3")); ordBW = 4   # 12.5 s run: F2 = 80e-3
G(ω) = τs * sqrt(π) * exp(-(ω * τs / 2)^2 - im * ω * t0)
fmaxRef = parse(Float64, get(ENV, "SPH25_REF_FMAX", "0.05")); fsuf = fmaxRef == 0.05 ? "" : "_f$(fmaxRef)"
slsF = parse(Float64, get(ENV, "SPH25_SLS_FMAX", "0.06"))
base = "m0_dx$(dxk)_G$(σg)_B$(band)_L$(nsls)" * (slsF == 0.06 ? "" : "_sf$(slsF)") * fsuf
refD = JLD2.load(joinpath(dir, "ref1D_fz_Q$(fsuf).jld2"))["anelastic"]
ref1 = JLD2.load(joinpath(dir, "ref1D_fz_Q_OPT5$(fsuf).jld2"))["anelastic"]
dT = JLD2.load(joinpath(dir, "visco_time_$(base)_tau$(τs)_T$(Tmax).jld2")); ts = dT["ts"]; uT = dT["ur"]; Δt = dT["dt"]
maximum(abs, diff(ts) .- Δt) < 1e-9 || error("time series not saved every step")
D(ωc) = im * sin(ωc * Δt) / Δt
function series(ref, U, tt; taper = 0.0)   # no spectral window (N. Fuji 20 Dec: identical processing; G(f_max) ≈ 1e-10)
    nω = length(ref.ω); w = ones(nω); k0 = floor(Int, (1 - taper) * (nω - 1))
    for k in k0:nω-1; w[k+1] = 0.5 * (1 + cos(π * (k - k0) / max(1, nω - 1 - k0))); end
    Gs = [(ωc = ω - im * ref.ωI; D(ωc) * G(ωc)) for ω in ref.ω]; V = U .* Gs; Δω = 2π / ref.tlen
    return [(0.5 * real(w[1] * V[1, ir]) + sum(real(w[k] * V[k, ir] * cis(ref.ω[k] * t)) for k in 2:nω)) * Δω / π * exp(ref.ωI * t)
            for t in tt, ir in 1:size(V, 2)]
end
vT = zeros(size(uT)); vT[2:end-1, :] .= (uT[3:end, :] .- uT[1:end-2, :]) ./ (2Δt)
tr = Dict{String,Matrix{Float64}}()
tr["flexOPT 1-D spherical"] = series(ref1, ref1.ur, ts)
tr["DSM (Tokyo)"] = series(refD, refD.ur, ts)
for m in ("freqDSM", "freqSLS")
    f = joinpath(dir, "visco_$(m)_$(base).jld2"); isfile(f) && (tr["2.5-D freq " * m[5:end]] = series(refD, JLD2.load(f)["ur"], ts))
end
tr["2.5-D time visco"] = vT
bw = digitalfilter(Bandpass(f1, f2), Butterworth(ordBW); fs = 1 / Δt)
for k in keys(tr); tr[k] = hcat([filt(bw, tr[k][:, j]) for j in 1:size(tr[k], 2)]...); end   # causal, one pass
θ = refD.θdeg; names = sort(collect(keys(tr)))
for (lab, win) in (("t ≤ $(Tmax) s", ts .<= Tmax), ("t ≤ 1500 s", ts .<= 1500))
    println("velocity, Butterworth $(1e3f1)–$(1e3f2) mHz order $ordBW causal; relative L2 ‖row − column‖/‖column‖, ", lab)
    @printf("%-20s", ""); for b in names; @printf("%20s", b); end; println()
    for a in names
        @printf("%-20s", a); for b in names; @printf("%20.3f", norm(tr[a][win, :] .- tr[b][win, :]) / norm(tr[b][win, :])); end; println()
    end
end
sel = ts .<= Tmax
fig = Figure(size = (1000, 1150))
ax = Axis(fig[1, 1], xlabel = "time (s)", ylabel = "epicentral distance (°)",
    title = "v_r, f_z 590 km, PREM TI, same Q(r), Butterworth $(1e3f1)–$(1e3f2) mHz causal: flexOPT 1-D spherical, freq (black), 2.5-D freq (blue), 2.5-D time visco (red), DSM, Tokyo code, control (grey); dx $(dxk) km, raw, one scale",
    titlesize = 11)
gn = 8.0 / maximum(abs, tr["flexOPT 1-D spherical"][sel, :])
k25 = haskey(tr, "2.5-D freq DSM") ? "2.5-D freq DSM" : nothing
for (j, th) in enumerate(θ)
    lines!(ax, ts[sel], th .+ gn .* tr["DSM (Tokyo)"][sel, j], color = (:grey, 0.8), linewidth = 2.0)
    lines!(ax, ts[sel], th .+ gn .* tr["flexOPT 1-D spherical"][sel, j], color = :black, linewidth = 1.2)
    k25 === nothing || lines!(ax, ts[sel], th .+ gn .* tr[k25][sel, j], color = :blue, linewidth = 1.0)
    lines!(ax, ts[sel], th .+ gn .* tr["2.5-D time visco"][sel, j], color = :red, linewidth = 0.8, linestyle = :dash)
end
out = joinpath(@__DIR__, "outputs"); mkpath(out)
fn = joinpath(out, "compare3_visco_vel_$(base)_tau$(τs).png"); save(fn, fig, px_per_unit = 2); println("figure -> ", fn)
