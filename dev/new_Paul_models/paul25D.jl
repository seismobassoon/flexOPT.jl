# dev/new_Paul_models/paul25D.jl -- Paul's models in 2.5-D with a time march (Nobu, 20 Dec 2026), replacing the
# 2-D Cartesian disk: the right half (x ≥ 0) of each StagYY section (paul25D_anomaly.jl) turned about the source
# axis (north pole), one run per model (PREM, sb11, sb21). Operators: dev/spherical25D_dec2026 (OPT5, m = 0, surface,
# CMB and ICB cut on their circles with ghosts — band 5 —, outer core in u–χ); PREM as the 2-D runs (Vpv, Vsv,
# LID above the Moho, no crust, no ocean) × (1 + δ).
# Source: the axisymmetric (m = 0) part of the 2-D 45° thrust (Mrr = M0, Mθθ = −M0 in the plane): Mrr = M0,
# Mθθ = Mφφ = −M0/2 (azimuthal average), a Gaussian of σ cells, at SEISMO.sourceDepth; moment function as the 2-D
# runs (erf, T = SEISMO.period, t0 = 1.5 T). Stations: surface, θ = 0 … 180° every 2°, u_r and u_θ.
#   PAUL25_DX (km, 25), PAUL25_MODELS (PREM,G1m20_sb11_03140,G1m20_sb21_03240), PAUL25_SIG (cells, 1),
#   PAUL25_DURATION (s, 2400), PAUL25_STAGYY_IFACE (0; 1 = not yet: the circles are kept)
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(flexopt_root, "dev", "cutCells", "env.jl"))
!@isdefined(planet1D) && include(joinpath(flexopt_root, "src", "planet1D.jl")); planet1D.configure_input!()
include(joinpath(flexopt_root, "dev", "spherical25D_dec2026", "lib", "spherical25DEquations.jl"))
include(joinpath(flexopt_root, "dev", "spherical25D_dec2026", "lib", "spherical25DSystem.jl"))
using JLD2, Printf, CairoMakie, LinearAlgebra, SparseArrays, Interpolations
dx = 1e3 * parse(Float64, get(ENV, "PAUL25_DX", "25")); σg = parse(Float64, get(ENV, "PAUL25_SIG", "1"))
models = split(get(ENV, "PAUL25_MODELS", "PREM,G1m20_sb11_03140,G1m20_sb21_03240"), ",")
duration = parse(Float64, get(ENV, "PAUL25_DURATION", "2400")); period = 30.0; srcDepth = 50e3; M0 = 1e18
mohoRadius = 6346.6e3
R = planet1D.my1DDSMmodel.averagedPlanetRadiusInKilometer * 1e3
dataDir = joinpath(flexopt_root, "data", "dev", "new_Paul_models")
outDir = joinpath(@__DIR__, "outputs", "paul25D"); mkpath(outDir)

"PREM as the 2-D Paul runs: Vpv, Vsv, LID values above the Moho (no crust, no ocean), (ρ, κ, μ) SI at r (m)"
function premPaul()
    rKm = collect(0.0:0.5:R / 1e3)
    rr, p = planet1D.compute1DseismicParamtersFromPolynomialCoefficientsWithGivenRadiiArray(planet1D.my1DDSMmodel, rKm, "below")
    ρ = 1e3 .* p.ρ; vp = 1e3 .* p.Vpv; vs = 1e3 .* p.Vsv
    μ = ρ .* vs .^ 2; κ = ρ .* vp .^ 2 .- 4μ ./ 3
    itp(v) = (f = LinearInterpolation(1e3 .* rr, v; extrapolation_bc = Flat()); r -> f(min(r, mohoRadius - 1.0)))
    return (ρ = itp(ρ), κ = itp(κ), μ = itp(μ))
end
erfAS(x) = (s = sign(x); x = abs(x); t = 1 / (1 + 0.3275911x);
    s * (1 - (((((1.061405429t - 1.453152027)t) + 1.421413741)t - 0.284496736)t + 0.254829592)t * exp(-x^2)))
momentFunction(t) = 0.5 * (1 + erfAS((t - 1.5period) / (period / π)))

function anomalyOf(name)
    name == "PREM" && return nothing
    d = JLD2.load(joinpath(dataDir, "paul25D_anomaly_$(name).jld2"))
    it(A) = extrapolate(interpolate((d["r"], d["θ"]), A, Gridded(Linear())), 0.0)
    a, b, c = it(d["δvp"]), it(d["δvs"]), it(d["δρ"])
    rmin, rmax = first(d["r"]), last(d["r"])
    return (r, θ) -> (rmin <= r <= rmax ? (a(r, θ), b(r, θ), c(r, θ)) : (0.0, 0.0, 0.0))
end

θst = collect(0.0:2.0:180.0)
function run25D(name, m)
    file = joinpath(dataDir, "paul25D_$(name)_dx$(dx / 1e3)_s$(σg)_T$(duration)_m$(m).jld2")
    isfile(file) && return JLD2.load(file)
    sys = build25D(m; dx = dx, pts = 5, prem = premPaul(), anomaly = anomalyOf(name), fit = flexOPT.GhostFit(band = 5))
    b = momentRHS25D(sys, (-M0, 0.0, M0, 0.0, 0.0, 0.0), R - srcDepth; σ = σg)   # 45° thrust at the pole (lib: m = 0 / 2 parts)
    n3 = 3sys.Ns; Nf = sys.Nf
    Mt = [sys.MS -sys.CE; spzeros(Nf, n3) sys.MF]; Kt = [sys.KS spzeros(n3, Nf); sys.CF sys.KF]
    Mf = lu(Mt)
    v = randn(size(Kt, 1)); λ = 0.0
    for it in 1:200
        w = Mf \ (Kt * v); λn = norm(w) / norm(v); v = w / norm(w)
        abs(λn - λ) < 1e-4 * λn && (λ = λn; break); λ = λn
    end
    dtt = 0.9 * 2 / sqrt(λ); scale = sys.dx / sys.v0; dt = dtt * scale; nst = ceil(Int, duration / dt)
    @printf("  %s m = %d: dt = %.3f s, %d steps\n", name, m, dt, nst); flush(stdout)
    N = size(Kt, 1); x0 = zeros(N); x1 = zeros(N); ts = Float64[]; ur = Vector{Vector{Float64}}(); uθ = similar(ur)
    every = max(1, round(Int, 1.0 / dt)); tw = time()
    for n in 1:nst
        x2 = 2 .* x1 .- x0 .+ dtt^2 .* (Mf \ (b .* momentFunction((n - 1) * dt) .- Kt * x1))
        x0, x1 = x1, x2
        if n % every == 0
            r_, t_ = surfaceU25D(sys, complex.(x1), θst); push!(ts, n * dt); push!(ur, real.(r_)); push!(uθ, real.(t_))
        end
        n % 1000 == 0 && (@printf("   step %d/%d (%.0f s)\n", n, nst, time() - tw); flush(stdout))
    end
    d = Dict("ts" => ts, "ur" => reduce(vcat, permutedims.(ur)), "uθ" => reduce(vcat, permutedims.(uθ)), "dt" => dt)
    jldsave(file; ts = d["ts"], ur = d["ur"], uθ = d["uθ"], dt = d["dt"])
    return d
end
# full 45° thrust of the 2-D runs (Mzz = M0, Mxx = −M0 at the pole, x = θ̂ on the meridian φ = 0): m = 0 + m = 2
# (no m = 1 part), summed on φ = 0 (cos 2φ = 1). 
"linear interpolation of the rows of U (times t2) at times t"
interpRows(t2, U, t) = reduce(vcat, permutedims.([begin k = clamp(searchsortedlast(t2, τ), 1, length(t2) - 1); a = (τ - t2[k]) / (t2[k+1] - t2[k]);
    (1 - a) .* U[k, :] .+ a .* U[k+1, :] end for τ in t]))
res = Dict{String,Any}()
for name in models
    d0, d2 = run25D(name, 0), run25D(name, 2)
    t = d0["ts"]; t2 = d2["ts"]                          # m = 2 has its own (smaller) time step: interpolated
    res[name] = Dict("ts" => t, "ur" => d0["ur"] .+ interpRows(t2, d2["ur"], t), "uθ" => d0["uθ"] .+ interpRows(t2, d2["uθ"], t))
end
# record sections: raw traces, one gain per component (set on PREM beyond 20°), all models overlaid
cols = Dict("PREM" => :black, "G1m20_sb11_03140" => :red, "G1m20_sb21_03240" => :blue)
for (comp, key) in (("u_r", "ur"), ("u_θ", "uθ"))
    fig = Figure(size = (1000, 1300))
    ax = Axis(fig[1, 1], xlabel = "time (s)", ylabel = "epicentral distance (°)",
        title = "$(comp), 2.5-D OPT5 time domain, dx $(dx / 1e3) km, source on the axis at $(srcDepth / 1e3) km (45° thrust, m = 0 + 2), T = $(period) s: " *
                join(["$(n) ($(cols[n]))" for n in models], ", ") * "; raw, one scale")
    ref = res[first(models)]; far = θst .>= 20
    gn = 3.0 / maximum(abs, ref[key][:, far])
    for name in models, (j, θ) in enumerate(θst)
        (j % 2 == 1 && θ >= 10) || continue                 # every 4° from 12° (near-source static offset left out)
        lines!(ax, res[name]["ts"], θ .+ gn .* res[name][key][:, j], color = cols[name], linewidth = 0.7)
    end
    save(joinpath(outDir, "paul25D_$(key)_dx$(dx / 1e3).png"), fig); println("figure -> ", joinpath(outDir, "paul25D_$(key)_dx$(dx / 1e3).png"))
end
