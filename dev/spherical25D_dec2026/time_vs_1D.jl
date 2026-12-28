# dev/spherical25D_dec2026/time_vs_1D.jl -- 2.5-D m = 0 in the TIME domain with the same OPT5 operators as the
# frequency runs (A(ω) = K − ω̃² M, u–χ coupled): in scaled time t̃ = t v0/dx,
#     [MS  −CE; 0  MF] ẍ + [KS  0; CF  KF] x = b g(t),
# central differences with the mass factorised once (sparse LU), dt from the largest eigenvalue of M⁻¹K (power
# iteration). Source: the same vertical force (Gaussian of physical width, SPH25_GAUSS cells) with the time function
# g(t) = exp(−((t − t0)/τ)²); reference: the 1-D DSMconv spectra (dev/spherical1Delastic, all 164 frequencies up to
# 0.05 Hz) multiplied by G(ω) = ∫ g e^{−iωt} dt at the same complex frequency, through the same inverse transform.
# Raw u_r wiggles, one scale, no normalisation.
#   SPH25_DX (25), SPH25_GAUSS (σ in cells, 1), SPH25_BAND (5), SPH25_TAU (s, 15), SPH25_T0 (s, 60), SPH25_TMAX (2500)
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(flexopt_root, "dev", "cutCells", "env.jl"))
!@isdefined(planet1D) && include(joinpath(flexopt_root, "src", "planet1D.jl")); planet1D.configure_input!()
include(joinpath(@__DIR__, "lib", "spherical25DEquations.jl"))
include(joinpath(@__DIR__, "lib", "spherical25DSystem.jl"))
using JLD2, Printf, CairoMakie, LinearAlgebra, SparseArrays
ref = JLD2.load("/Users/nobuaki/Documents/Github/flexOPT/data/dev/spherical1Delastic/p5_spectra_e6df8252.jld2")["DSMconv_ref"]["fz"]
dx = 1e3 * parse(Float64, get(ENV, "SPH25_DX", "25")); σg = parse(Float64, get(ENV, "SPH25_GAUSS", "1"))
band = parse(Float64, get(ENV, "SPH25_BAND", "5")); τs = parse(Float64, get(ENV, "SPH25_TAU", "15"))
t0 = parse(Float64, get(ENV, "SPH25_T0", "60")); Tmax = parse(Float64, get(ENV, "SPH25_TMAX", "2500"))
R = planet1D.my1DDSMmodel.averagedPlanetRadiusInKilometer * 1e3
g(t) = exp(-((t - t0) / τs)^2)
G(ω) = τs * sqrt(π) * exp(-(ω * τs / 2)^2 - im * ω * t0)          # ∫ g e^{−iωt} dt (ω may be complex)

dir = joinpath(flexopt_root, "data", "dev", "spherical25D_dec2026"); mkpath(dir)
tag = "time_m0_dx$(dx / 1e3)_G$(σg)_B$(band)_tau$(τs)_T$(Tmax)"
file = joinpath(dir, tag * ".jld2")
function marchTime()
    sys = build25D(0; dx = dx, pts = 5, aniso = true, fit = flexOPT.GhostFit(band = band))
    b = real.(forceRHS25DGauss(sys, 1e15, R - 590e3; σ = σg))
    hasproperty(sys, :KSχ) && nnz(sys.KSχ) + nnz(sys.KFu) > 0 && error("trueBC blocks not handled in the time march")
    Ns3 = 3sys.Ns; Nf = sys.Nf
    Mt = [sys.MS -sys.CE; spzeros(Nf, Ns3) sys.MF]
    Kt = [sys.KS spzeros(Ns3, Nf); sys.CF sys.KF]
    Mf = lu(Mt)
    # largest eigenvalue of M⁻¹K (power iteration)
    v = randn(size(Kt, 1)); λ = 0.0
    for it in 1:200
        w = Mf \ (Kt * v); λn = norm(w) / norm(v); v = w / norm(w)
        abs(λn - λ) < 1e-4 * λn && (λ = λn; break); λ = λn
    end
    dtt = 0.9 * 2 / sqrt(λ)                                     # scaled time step (central differences: 2/√λmax)
    scale = sys.dx / sys.v0                                     # seconds per scaled unit
    dt = dtt * scale; nst = ceil(Int, Tmax / dt)
    @printf("  λmax(M⁻¹K) = %.3e → dt = %.3f s (%.3f scaled), %d steps\n", λ, dt, dtt, nst)
    every = max(1, round(Int, 1.0 / dt)); ts = Float64[]; ur = Matrix{Float64}(undef, 0, length(ref.θdeg))
    x0 = zeros(size(Kt, 1)); x1 = zeros(size(Kt, 1)); tw = time()
    rows = Vector{Vector{Float64}}()
    for n in 1:nst
        t = (n - 1) * dt
        acc = Mf \ (b .* g(t) .- Kt * x1)
        x2 = 2 .* x1 .- x0 .+ dtt^2 .* acc
        x0, x1 = x1, x2
        if n % every == 0
            push!(ts, n * dt); push!(rows, real.(surfaceU25D(sys, complex.(x1), ref.θdeg)[1]) ./ 1e3)
        end
        n % 1000 == 0 && (@printf("   step %d/%d, t = %.0f s, max|x| %.2e (%.0f s)\n", n, nst, t, maximum(abs, x1), time() - tw); flush(stdout))
    end
    ur = reduce(vcat, permutedims.(rows))
    jldsave(file; ts, ur, dt)
    return ts, ur
end
ts, ur = isfile(file) ? (d = JLD2.load(file); (d["ts"], d["ur"])) : marchTime()
# reference: 1-D spectra × G at the same complex frequency, same inverse transform as freq_sweep (taper on the last 20 %)
function series(ω, ωI, tlen, U, tt; taper = 0.2)
    nω = length(ω); w = ones(nω); k0 = floor(Int, (1 - taper) * (nω - 1))
    for k in k0:nω-1; w[k+1] = 0.5 * (1 + cos(π * (k - k0) / max(1, nω - 1 - k0))); end
    Δω = 2π / tlen
    return [(0.5 * real(w[1] * U[1, ir]) + sum(real(w[k] * U[k, ir] * cis(ω[k] * t)) for k in 2:nω)) * Δω / π * exp(ref.ωI * t)
            for t in tt, ir in 1:size(U, 2)]
end
Gs = [G(ω - im * ref.ωI) for ω in ref.ω]
a = series(ref.ω, ref.ωI, ref.tlen, ref.ur .* Gs, ts)
sel = ts .<= Tmax
@printf("time domain vs 1-D: relative L2 (all stations) %.3f; per station: %s\n", norm(ur[sel, :] .- a[sel, :]) / norm(a[sel, :]),
    join([@sprintf("%d°:%.2f", θ, norm(ur[sel, j] .- a[sel, j]) / norm(a[sel, j])) for (j, θ) in enumerate(ref.θdeg)], " "))
fig = Figure(size = (1000, 1100))
ax = Axis(fig[1, 1], xlabel = "time (s)", ylabel = "epicentral distance (°)",
    title = @sprintf("u_r, vertical force at 590 km, g(t) = exp(−((t−%.0f)/%.0f)²), PREM TI: 1-D DSM (black) vs 2.5-D OPT5 time domain, dx %.1f km (red); raw, one scale", t0, τs, dx / 1e3))
gn = 8.0 / maximum(abs, a[sel, :])
for (j, θ) in enumerate(ref.θdeg)
    lines!(ax, ts[sel], θ .+ gn .* a[sel, j], color = :black, linewidth = 1.2)
    lines!(ax, ts[sel], θ .+ gn .* ur[sel, j], color = :red, linewidth = 0.9)
end
out = joinpath(@__DIR__, "outputs"); mkpath(out)
save(joinpath(out, tag * ".png"), fig); println("figure -> ", joinpath(out, tag * ".png"))
