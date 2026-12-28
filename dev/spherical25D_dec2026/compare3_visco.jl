# dev/spherical25D_dec2026/compare3_visco.jl -- PREM at low frequency, the same Q(r) for every method:
#   1-D flexOPT (OPT5, frequency, LU, anelastic complex moduli; ref1D_fzQ.jl with SPH25_1DKEY=OPT5)
#   2.5-D frequency (OPT5, complex moduli: constant Q as DSM = freqDSM; the SLS modulus = freqSLS)
#   2.5-D time (OPT5, viscoelastic, memory variables of the same SLS)
# plus DSM (the Tokyo code, h 5 km, with Q) as grey control only. Same source time function g(t) and inverse transform;
# raw u_r wiggles, one scale; relative L2 for every pair. Runs after visco_vs_1D.jl (modes time, freqDSM, freqSLS).
#   SPH25_DX (25), SPH25_GAUSS (1), SPH25_BAND (5), SPH25_NSLS (5), SPH25_TAU (15), SPH25_T0 (60), SPH25_TMAX (2500)
using JLD2, Printf, CairoMakie, LinearAlgebra
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
dir = joinpath(flexopt_root, "data", "dev", "spherical25D_dec2026")
dxk = parse(Float64, get(ENV, "SPH25_DX", "25")); σg = parse(Float64, get(ENV, "SPH25_GAUSS", "1"))
band = parse(Float64, get(ENV, "SPH25_BAND", "5")); nsls = parse(Int, get(ENV, "SPH25_NSLS", "5"))
τs = parse(Float64, get(ENV, "SPH25_TAU", "15")); t0 = parse(Float64, get(ENV, "SPH25_T0", "60"))
Tmax = parse(Float64, get(ENV, "SPH25_TMAX", "2500"))
G(ω) = τs * sqrt(π) * exp(-(ω * τs / 2)^2 - im * ω * t0)
fmaxRef = parse(Float64, get(ENV, "SPH25_REF_FMAX", "0.05")); fsuf = fmaxRef == 0.05 ? "" : "_f$(fmaxRef)"
slsF = parse(Float64, get(ENV, "SPH25_SLS_FMAX", "0.06"))
base = "m0_dx$(dxk)_G$(σg)_B$(band)_L$(nsls)" * (slsF == 0.06 ? "" : "_sf$(slsF)") * fsuf
refD = JLD2.load(joinpath(dir, "ref1D_fz_Q$(fsuf).jld2"))["anelastic"]
ref1 = JLD2.load(joinpath(dir, "ref1D_fz_Q_OPT5$(fsuf).jld2"))["anelastic"]
dT = JLD2.load(joinpath(dir, "visco_time_$(base)_tau$(τs)_T$(Tmax).jld2")); ts = dT["ts"]; uT = dT["ur"]
function series(ref, U, tt; taper = 0.2)
    nω = length(ref.ω); w = ones(nω); k0 = floor(Int, (1 - taper) * (nω - 1))
    for k in k0:nω-1; w[k+1] = 0.5 * (1 + cos(π * (k - k0) / max(1, nω - 1 - k0))); end
    Gs = [G(ω - im * ref.ωI) for ω in ref.ω]; V = U .* Gs; Δω = 2π / ref.tlen
    return [(0.5 * real(w[1] * V[1, ir]) + sum(real(w[k] * V[k, ir] * cis(ref.ω[k] * t)) for k in 2:nω)) * Δω / π * exp(ref.ωI * t)
            for t in tt, ir in 1:size(V, 2)]
end
tr = Dict{String,Matrix{Float64}}()
tr["flexOPT 1-D spherical"] = series(ref1, ref1.ur, ts)
tr["DSM (Tokyo)"] = series(refD, refD.ur, ts)
for m in ("freqDSM", "freqSLS")
    f = joinpath(dir, "visco_$(m)_$(base)$(haskey(ENV, "SPH25_KMAX") ? "_k" * ENV["SPH25_KMAX"] : "").jld2"); isfile(f) && (tr["2.5-D freq " * m[5:end]] = series(refD, JLD2.load(f)["ur"], ts))
end
tr["2.5-D time visco"] = uT
θ = refD.θdeg; sel = ts .<= Tmax
rel(a, b) = norm(a[sel, :] .- b[sel, :]) / norm(b[sel, :])
names = sort(collect(keys(tr)))
println("relative L2 ‖row − column‖/‖column‖, t ≤ $(Tmax) s, all stations:")
@printf("%-20s", ""); for b in names; @printf("%20s", b); end; println()
for a in names
    @printf("%-20s", a); for b in names; @printf("%20.3f", rel(tr[a], tr[b])); end; println()
end
win = ts .<= 1500
relw(a, b) = norm(a[win, :] .- b[win, :]) / norm(b[win, :])
println("same, t ≤ 1500 s (before the late long-period drift):")
@printf("%-20s", ""); for b in names; @printf("%20s", b); end; println()
for a in names
    @printf("%-20s", a); for b in names; @printf("%20.3f", relw(tr[a], tr[b])); end; println()
end
fig = Figure(size = (1000, 1150))
ax = Axis(fig[1, 1], xlabel = "time (s)", ylabel = "epicentral distance (°)",
    title = "u_r, f_z at 590 km, PREM TI, same Q(r): flexOPT 1-D spherical, freq (black), 2.5-D freq (blue), 2.5-D time viscoelastic (red), DSM, Tokyo code, control (grey); dx $(dxk) km, raw, one scale")
gn = 8.0 / maximum(abs, tr["flexOPT 1-D spherical"][sel, :])
k25 = haskey(tr, "2.5-D freq DSM") ? "2.5-D freq DSM" : nothing
for (j, th) in enumerate(θ)
    lines!(ax, ts[sel], th .+ gn .* tr["DSM (Tokyo)"][sel, j], color = (:grey, 0.8), linewidth = 2.0)
    lines!(ax, ts[sel], th .+ gn .* tr["flexOPT 1-D spherical"][sel, j], color = :black, linewidth = 1.2)
    k25 === nothing || lines!(ax, ts[sel], th .+ gn .* tr[k25][sel, j], color = :blue, linewidth = 1.0)
    lines!(ax, ts[sel], th .+ gn .* tr["2.5-D time visco"][sel, j], color = :red, linewidth = 0.8, linestyle = :dash)
end
out = joinpath(@__DIR__, "outputs"); mkpath(out)
ftag = "compare3_visco_$(base)_tau$(τs)"
save(joinpath(out, ftag * ".png"), fig); println("figure -> ", joinpath(out, ftag * ".png"))
