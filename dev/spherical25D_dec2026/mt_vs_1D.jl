# dev/spherical25D_dec2026/mt_vs_1D.jl -- 2.5-D moment tensor in the time domain (OPT5, PREM TI, elastic) against the
# 1-D DSM (ref1D_mt.jl): the 45° thrust at the pole, Mzz = M0, Mxx = −M0 (x = θ̂ on φ = 0): m = 0 part
# (Mss = Mφφ = −M0/2, Mzz = M0) + m = 2 part (D = (Mxx − Myy)/2 = −M0/2, cos 2φ), summed on φ = 0.
# Source g(t) = exp(−((t − t0)/τ)²) (same as time_vs_1D.jl); raw u_r and u_θ wiggles.
#   SPH25_DX (25), SPH25_GAUSS (1), SPH25_TAU (15), SPH25_T0 (60), SPH25_TMAX (2500), SPH25_SRCDEPTH (590 km)
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(flexopt_root, "dev", "cutCells", "env.jl"))
!@isdefined(planet1D) && include(joinpath(flexopt_root, "src", "planet1D.jl")); planet1D.configure_input!()
include(joinpath(@__DIR__, "lib", "spherical25DEquations.jl"))
include(joinpath(@__DIR__, "lib", "spherical25DSystem.jl"))
using JLD2, Printf, CairoMakie, LinearAlgebra, SparseArrays
dx = 1e3 * parse(Float64, get(ENV, "SPH25_DX", "25")); σg = parse(Float64, get(ENV, "SPH25_GAUSS", "1"))
τs = parse(Float64, get(ENV, "SPH25_TAU", "15")); t0 = parse(Float64, get(ENV, "SPH25_T0", "60"))
Tmax = parse(Float64, get(ENV, "SPH25_TMAX", "2500")); dep = get(ENV, "SPH25_SRCDEPTH", "590")
srcKind = get(ENV, "SPH25_SRC", "gauss")      # gauss (σ cells, old) | point (Dirac through Γ_M, 20 Dec 2026)
gtag = srcKind == "point" ? "Gpt" : "G$(σg)"
R = planet1D.my1DDSMmodel.averagedPlanetRadiusInKilometer * 1e3
dir = joinpath(flexopt_root, "data", "dev", "spherical25D_dec2026")
ref = JLD2.load(joinpath(dir, "ref1D_mt_d$(dep).jld2"))
gsrc(t) = exp(-((t - t0) / τs)^2)
G(ω) = τs * sqrt(π) * exp(-(ω * τs / 2)^2 - im * ω * t0)
M0 = 1e18; Mcart = (-M0, 0.0, M0, 0.0, 0.0, 0.0)            # (Mxx, Myy, Mzz, Mxz, Myz, Mxy)
θd = ref["thrust"].θdeg

"elastic time march of order m; returns (ts, u_r, u_θ) on φ = 0 in km (DSM units: moment 1 = 1e18 N m)"
function march(m)
    file = joinpath(dir, "mt_time_m$(m)_dx$(dx / 1e3)_$(gtag)_d$(dep)_tau$(τs)_T$(Tmax).jld2")
    isfile(file) && (d = JLD2.load(file); return d["ts"], d["ur"], d["uθ"])
    sys = build25D(m; dx = dx, pts = 5, aniso = true, fit = flexOPT.GhostFit(band = 5), momentOp = srcKind == "point")
    b = srcKind == "point" ? momentRHS25DPoint(sys, Mcart, R - parse(Float64, dep) * 1e3) : momentRHS25D(sys, Mcart, R - parse(Float64, dep) * 1e3; σ = σg)
    n3 = 3sys.Ns; Nf = sys.Nf
    Mt = [sys.MS -sys.CE; spzeros(Nf, n3) sys.MF]; Kt = [sys.KS spzeros(n3, Nf); sys.CF sys.KF]
    Mf = lu(Mt); v = randn(size(Kt, 1)); λ = 0.0
    for it in 1:200
        w = Mf \ (Kt * v); λn = norm(w) / norm(v); v = w / norm(w)
        abs(λn - λ) < 1e-4 * λn && (λ = λn; break); λ = λn
    end
    dtt = 0.9 * 2 / sqrt(λ); scale = sys.dx / sys.v0; dt = dtt * scale; nst = ceil(Int, Tmax / dt)
    @printf("  m = %d: dt = %.3f s, %d steps\n", m, dt, nst); flush(stdout)
    N = size(Kt, 1); x0 = zeros(N); x1 = zeros(N); ts = Float64[]; R_ = Vector{Vector{Float64}}(); T_ = similar(R_)
    tw = time()
    for n in 1:nst
        x2 = 2 .* x1 .- x0 .+ dtt^2 .* (Mf \ (b .* gsrc((n - 1) * dt) .- Kt * x1)); x0, x1 = x1, x2
        r_, t_ = surfaceU25D(sys, complex.(x1), θd); push!(ts, n * dt); push!(R_, real.(r_) ./ 1e3); push!(T_, real.(t_) ./ 1e3)
        n % 1000 == 0 && (@printf("   step %d/%d (%.0f s)\n", n, nst, time() - tw); flush(stdout))
    end
    ur = reduce(vcat, permutedims.(R_)); uθ = reduce(vcat, permutedims.(T_))
    jldsave(file; ts, ur, uθ); return ts, ur, uθ
end
ts, ur0, ut0 = march(0)
ts2, ur2, ut2 = march(2)
"linear interpolation of the rows of U (times t2) at times t"
interpRows(t2, U, t) = reduce(vcat, permutedims.([begin k = clamp(searchsortedlast(t2, τ), 1, length(t2) - 1); a = (τ - t2[k]) / (t2[k+1] - t2[k]);
    (1 - a) .* U[k, :] .+ a .* U[k+1, :] end for τ in t]))
ur2, ut2 = interpRows(ts2, ur2, ts), interpRows(ts2, ut2, ts)     # m = 2 has its own (smaller) time step
function series(r, U, tt; taper = 0.2)
    nω = length(r.ω); w = ones(nω); k0 = floor(Int, (1 - taper) * (nω - 1))
    for k in k0:nω-1; w[k+1] = 0.5 * (1 + cos(π * (k - k0) / max(1, nω - 1 - k0))); end
    V = U .* [G(ω - im * r.ωI) for ω in r.ω]; Δω = 2π / r.tlen
    return [(0.5 * real(w[1] * V[1, ir]) + sum(real(w[k] * V[k, ir] * cis(r.ω[k] * t)) for k in 2:nω)) * Δω / π * exp(r.ωI * t)
            for t in tt, ir in 1:size(V, 2)]
end
rT, r0 = ref["thrust"], ref["thrust_m0"]
a_r, a_t = series(rT, rT.ur, ts), series(rT, rT.uθ, ts); a0r = series(r0, r0.ur, ts)
c_r, c_t = ur0 .+ ur2, ut0 .+ ut2
for (lab, win) in (("t ≤ 1500 s", ts .<= 1500), ("t ≤ $(Tmax) s", ts .<= Tmax))
    rel(x, y) = norm(x[win, :] .- y[win, :]) / norm(y[win, :])
    @printf("%s: m = 0 alone vs 1-D m = 0 part: u_r %.3f | m = 0 + 2 vs 1-D thrust: u_r %.3f, u_θ %.3f\n", lab, rel(ur0, a0r), rel(c_r, a_r), rel(c_t, a_t))
end
fig = Figure(size = (1600, 1100))
for (k, (lab, c, a)) in enumerate((("u_r", c_r, a_r), ("u_θ", c_t, a_t)))
    ax = Axis(fig[1, k], xlabel = "time (s)", ylabel = "epicentral distance (°)",
        title = "$(lab), 45° thrust at $(dep) km on the pole (φ = 0): 1-D DSM (black) vs 2.5-D OPT5 m = 0 + 2 (red), dx $(dx / 1e3) km; raw")
    sel = ts .<= Tmax; gn = 8.0 / maximum(abs, a[sel, :])
    for (j, θ) in enumerate(θd)
        lines!(ax, ts[sel], θ .+ gn .* a[sel, j], color = :black, linewidth = 1.2)
        lines!(ax, ts[sel], θ .+ gn .* c[sel, j], color = :red, linewidth = 0.9)
    end
end
out = joinpath(@__DIR__, "outputs"); mkpath(out)
f = joinpath(out, "mt_thrust_m02_dx$(dx / 1e3)_$(gtag)_d$(dep).png"); save(f, fig); println("figure -> ", f)
