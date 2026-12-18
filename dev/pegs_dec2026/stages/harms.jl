# dev/pegs_dec2026/stages/harms.jl -- validation of the self-gravitating entry "2DsismoFreqSelfGravity" against the
# analytic gravity perturbation of a point force in an infinite homogeneous medium (the 2-D analogue of
# Harms et al. 2015, GJI 201, 1416: transient gravity perturbations, nonzero BEFORE the P wave arrives).
#
# Analytic (e^{iωt}, Cowling-like as Harms: no feedback of φ₁ on u): for a body force F0 δ(x) e_x,
#   u = ∇Φ + ∇×Ψ,  Φ = −F0/(ρω²) ∂x (L − g_α),  L = ln r / 2π,  g_α = (i/4) H0⁽²⁾(k_α r),
# and ∇²φ₁ = −4πG ∇·(ρu) = −4πGρ∇²Φ gives φ₁ = −4πGρ Φ (the decaying solution), i.e. in the entry's units
# ψ = φ₁/(4πGρ0) = F0/(ρω²) ∂x (L − g_α): the static part L is instantaneous, hence the signal ahead of P.
# Gaussian source of width s instead of δ: exactly (for r ≫ s) g_α → e^{−k_α²s²/2} g_α, L unchanged.
# Numerics: OPT3 recipe of the entry (fields u_x, u_y, ψ), complex frequency ω − iσ (causal, damped), mass
# sponge for u in a frame, u = 0 and ψ = analytic on the outer ring; the numerical run KEEPS the feedback
# κ∇ψ (κ = 4πGρ0ρ) -- its effect is ~4πGρ/|ω|² ≲ 1e-3 here, below the discretisation error.
# v1 (σ = π/T, 150 km sponge): before and through P the match was exact, but echoes of the frame (~150 s after P)
# and a 15-29 % error at 0.04 Hz independent of dx -> v2: 300 km sponge, σ = 2.5π/T, convergence at ω − 0.05i.
# v3: the real cause of the error: ∇²ψ has no material variable, so it was assembled into M1 and Mg too and got
# multiplied by (1 − ω² + iωγ); now the material-free part is subtracted (div u was right to 1-2 % all along).
# Outputs: (a) δg_x(t) numerical vs analytic at 100, 200, 300 km along the force axis, with the P and S
# arrivals marked; (b) ground acceleration at the same points; (c) convergence of ψ with dx at 0.04 Hz.
PG = (ρ=3000.0, α=6000.0, β=6000.0 / sqrt(3), G=6.674e-11, F0=1e12, Lh=400e3, Ls=300e3, Rsp=1e-3, s=8e3,
    T=400.0, fmax=0.08, t0=40.0, τ=8.0, dx=4e3, dxConv=[16e3, 8e3, 4e3, 2e3], fConv=0.04, σConv=0.05, σT=2.5, rec=[100e3, 200e3, 300e3])

# ---------------------------------------------------------------- Hankel functions H0⁽²⁾, H1⁽²⁾ (complex z)
function hankel2(n::Int, z::Complex{Float64})
    if abs(z) < 17
        setprecision(BigFloat, 256) do
            zb = Complex{BigFloat}(z); h = zb / 2; q = -h^2; γ = BigFloat(Base.MathConstants.eulergamma)
            dig(k) = -γ + (k == 0 ? BigFloat(0) : sum(BigFloat(1) / j for j in 1:k))      # ψ(k + 1)
            J = zero(zb); S = zero(zb); term = h^n / factorial(big(n))
            for k in 0:150
                J += term; S += (dig(k) + dig(n + k)) * term
                term *= q / ((k + 1) * (k + 1 + n))
            end
            Y = (2 / BigFloat(π)) * log(h) * J - S / BigFloat(π)
            n == 1 && (Y -= 1 / (BigFloat(π) * h))                            # −(z/2)^{−1}/π · 0!/0!
            Complex{Float64}(J - im * Y)
        end
    else                                                     # DLMF 10.17.6, −2π < arg z < π
        ν = n; s = zero(z); a = 1.0 + 0im
        for k in 0:14
            s += (-im)^k * a / z^k
            a *= (4ν^2 - (2k + 1)^2) / ((k + 1) * 8)
        end
        sqrt(2 / (π * z)) * exp(-im * (z - ν * π / 2 - π / 4)) * s
    end
end

"Analytic ψ and ∂xψ at (x, y) for complex ω (Gaussian source of width s)."
function psiAnalytic(x, y, ω)
    r = hypot(x, y); k = ω / PG.α; c = PG.F0 / (PG.ρ * ω^2); e = exp(-k^2 * PG.s^2 / 2)
    H0, H1 = hankel2(0, k * r), hankel2(1, k * r)
    g1 = -(im * k / 4) * H1                                   # dg/dr
    g2 = -(im * k^2 / 4) * (H0 - H1 / (k * r))                # d²g/dr²
    Lx = x / (2π * r^2); Lxx = (y^2 - x^2) / (2π * r^4)
    gx = g1 * x / r; gxx = g2 * x^2 / r^2 + g1 * (1 / r - x^2 / r^3)
    c * (Lx - e * gx), c * (Lxx - e * gxx)
end

pgRecipe = geoRecipe("2DsismoFreqSelfGravity")

"Numerical (u_x, u_y, ψ) on the grid of spacing dx at complex angular frequencies ωs; returns values at nodes `probe`."
function pgSolve(dx, ωs, probes; feedback=true)
    N = 1 + 2round(Int, (PG.Lh + PG.Ls) / dx); shape = (N, N); Np = N^2; LI = LinearIndices(shape)
    xs = ((1:N) .- (N + 1) ÷ 2) .* dx
    ρ = fill(PG.ρ, shape); λ = fill(PG.ρ * (PG.α^2 - 2PG.β^2), shape); μ = fill(PG.ρ * PG.β^2, shape)
    γ = zeros(shape); γmax = 3PG.α * log(1 / PG.Rsp) / (2PG.Ls)
    for I in CartesianIndices(shape)
        d = max(abs(xs[I[1]]), abs(xs[I[2]])) - PG.Lh
        d > 0 && (γ[I] = γmax * (d / PG.Ls)^2)
    end
    κ = feedback ? 4π * PG.G * PG.ρ * PG.ρ : 0.0
    z = zeros(shape)
    a0 = geoAssemble(pgRecipe, [z, λ ./ dx^2, μ ./ dx^2, fill(κ / dx, shape), fill(dx * 1.0, shape)]; name="pg_K")
    M1 = geoAssemble(pgRecipe, [ρ, z, z, z, z]; name="pg_M").A
    Mg = geoAssemble(pgRecipe, [ρ .* γ, z, z, z, z]; name="pg_Mg").A
    Z = geoAssemble(pgRecipe, [z, z, z, z, z]; name="pg_Z").A     # ∇²ψ carries no material variable: it is in EVERY
    M1 = M1 - Z; Mg = Mg - Z                                          # assembly, so remove it from the ω-scaled parts (v2 bug)
    pr = [3(p - 1) + f for f in 1:3 for p in 1:Np]
    K0 = a0.A[pr, :]; M1 = M1[pr, :]; Mg = Mg[pr, :]; R = a0.R[pr, :]
    F = zeros(3Np)
    for I in CartesianIndices(shape)
        F[LI[I]] = PG.F0 * exp(-(xs[I[1]]^2 + xs[I[2]]^2) / (2PG.s^2)) / (2π * PG.s^2)
    end
    bF = R * F
    ring = [LI[I] for I in CartesianIndices(shape) if I[1] in (1, N) || I[2] in (1, N)]
    brows = [p + (f - 1) * Np for f in 1:3 for p in ring]
    keep = trues(3Np); keep[brows] .= false
    solver = UPSolver(); out = Vector{Any}()
    for ω in ωs
        A = K0 .- ω^2 .* M1 .+ (im * ω) .* Mg
        x0 = zeros(ComplexF64, 3Np)
        for p in ring
            I = CartesianIndices(shape)[p]; x0[p+2Np] = psiAnalytic(xs[I[1]], xs[I[2]], ω)[1]
        end
        b = bF .- A * x0; b[brows] .= 0
        A = Diagonal(keep) * A + sparse(brows, brows, ones(length(brows)), 3Np, 3Np)
        y = upSolve!(solver, dropzeros!(A), b); x = x0 .+ y
        push!(out, [(x[LI[i, j]], x[LI[i, j]+Np], x[LI[i, j]+2Np], (x[LI[i+1, j]+2Np] - x[LI[i-1, j]+2Np]) / (2dx)) for (i, j) in
            [((N + 1) ÷ 2 + round(Int, px / dx), (N + 1) ÷ 2 + round(Int, py / dx)) for (px, py) in probes]])
    end
    out, N
end

pgParams = Dict{String,Any}("stage" => "harms", "codeVersion" => CODE_VERSION["harms"], "pg" => PG)
devRedo!("harms", pgParams, GEO_CACHE_DIR, "harms")
pgResult = myProduceOrLoad(pgParams, GEO_CACHE_DIR, "harms") do cfg
    out = Dict{String,Any}()
    # Hankel check: series vs asymptotic across the switch
    for zz in (16.9 - 0.3im, 17.1 - 0.3im)
        @printf("  H1⁽²⁾(%s) = %s\n", zz, hankel2(1, zz))
    end
    # (c) convergence at one frequency
    σ = PG.σT * π / PG.T; ωc = 2π * PG.fConv - im * PG.σConv   # strong damping: boundary echoes < 1e-3
    probes = [(r, 0.0) for r in PG.rec]
    conv = Dict{String,Any}()
    for dx in PG.dxConv
        t = @elapsed (res, N) = pgSolve(dx, [ωc], probes)
        errs = [abs(res[1][q][3] - psiAnalytic(p[1], p[2], ωc)[1]) / abs(psiAnalytic(p[1], p[2], ωc)[1]) for (q, p) in enumerate(probes)]
        errg = [abs(res[1][q][4] - psiAnalytic(p[1], p[2], ωc)[2]) / abs(psiAnalytic(p[1], p[2], ωc)[2]) for (q, p) in enumerate(probes)]
        @printf("  dx %4.0f km (%d² nodes): ψ rel. error %s; ∂xψ %s (%.0f s)\n", dx / 1e3, N, join([@sprintf("%.2e", e) for e in errs], " "),
            join([@sprintf("%.2e", e) for e in errg], " "), t)
        conv[string(dx)] = Dict("errPsi" => errs, "errDg" => errg)
    end
    out["conv"] = conv
    # feedback effect
    r1, _ = pgSolve(PG.dx, [ωc], probes; feedback=false); r2, _ = pgSolve(PG.dx, [ωc], probes; feedback=true)
    fb = [abs(r2[1][q][3] - r1[1][q][3]) / abs(r1[1][q][3]) for q in eachindex(probes)]
    @printf("  feedback κ∇ψ changes ψ by %s (relative)\n", join([@sprintf("%.1e", e) for e in fb], " "))
    out["feedback"] = fb
    # (a, b) time domain at dx
    df = 1 / PG.T; fs = collect(0:df:PG.fmax); ωs = 2π .* fs .- im * σ
    t = @elapsed (res, N) = pgSolve(PG.dx, ωs, probes)
    @printf("  time-domain run: dx %.0f km, %d frequencies, %.0f s\n", PG.dx / 1e3, length(fs), t)
    out["fs"] = fs; out["σ"] = σ
    out["num"] = [[res[j][q] for j in eachindex(fs)] for q in eachindex(probes)]
    out["ana"] = [[psiAnalytic(p[1], p[2], ω) for ω in ωs] for p in probes]
    out
end

let R = pgResult, fs = R["fs"], σ = R["σ"], c = 4π * PG.G * PG.ρ
    nt = 1600; tt = range(0, PG.T * 0.75, length=nt)
    src(ω) = PG.τ * sqrt(2π) * exp(-ω^2 * PG.τ^2 / 2) * exp(-im * ω * PG.t0)
    function tseries(X)                      # X[j] at ω_j = 2π f_j − iσ, real signal
        ωs = 2π .* fs .- im * σ
        [exp(σ * t) / PG.T * real(X[1] * src(ωs[1]) + 2sum(X[j] * src(ωs[j]) * cis(2π * fs[j] * t) for j in 2:length(fs))) for t in tt]
    end
    fig = Figure(size=(1300, 900), fontsize=13)
    ax1 = Axis(fig[1, 1], xlabel="time (s)", ylabel="δg_x (nm/s², offset)", title="(a) gravity change along the force axis: OPT3 (black) vs analytic (red dashed)")
    ax2 = Axis(fig[1, 2], xlabel="time (s)", ylabel="ü_x (offset)", title="(b) ground acceleration at the same points")
    for (q, r) in enumerate(PG.rec)
        dgN = -c .* tseries([R["num"][q][j][4] for j in eachindex(fs)]) .* 1e9
        dgA = -c .* tseries([R["ana"][q][j][2] for j in eachindex(fs)]) .* 1e9
        acc = tseries([-(2π * fs[j] - im * σ)^2 * R["num"][q][j][1] for j in eachindex(fs)])
        sc = maximum(abs, dgA); off = 2.5(q - 1)
        lines!(ax1, tt, off .+ dgN ./ sc, color=:black); lines!(ax1, tt, off .+ dgA ./ sc, color=:red, linestyle=:dash)
        text!(ax1, 5, off + 0.6, text=@sprintf("%.0f km (max %.2g nm/s²)", r / 1e3, sc), fontsize=11)
        sa = maximum(abs, acc); lines!(ax2, tt, off .+ acc ./ sa, color=:black)
        for (ax, v, col) in ((ax1, PG.α, :blue), (ax1, PG.β, :green), (ax2, PG.α, :blue), (ax2, PG.β, :green))
            lines!(ax, fill(PG.t0 + r / v, 2), [off - 1, off + 1], color=col, linewidth=1)
        end
    end
    ax3 = Axis(fig[2, 1:2], xscale=log10, yscale=log10, xlabel="dx (km)", ylabel="relative error at 0.04 Hz",
        title="(c) convergence: ψ (circles) and ∂xψ (squares) at 100, 200, 300 km; dotted: slope 2")
    dxs = PG.dxConv
    for (q, r) in enumerate(PG.rec), (key, mk) in (("errPsi", :circle), ("errDg", :rect))
        e = [R["conv"][string(d)][key][q] for d in dxs]
        scatterlines!(ax3, dxs ./ 1e3, e, marker=mk, label=(key == "errPsi" ? @sprintf("ψ, %.0f km", r / 1e3) : @sprintf("∂xψ, %.0f km", r / 1e3)))
    end
    e0 = R["conv"][string(dxs[1])]["errPsi"][1]; lines!(ax3, dxs ./ 1e3, e0 .* (dxs ./ dxs[1]) .^ 2, color=:gray, linestyle=:dot)
    axislegend(ax3, position=:rb, nbanks=2, framevisible=false, labelsize=10)
    Label(fig[0, 1:2], "Self-gravitating P-SV entry 2DsismoFreqSelfGravity (OPT3): point force in an infinite medium, gravity perturbation ahead of the P wave (blue: P, green: S arrivals)", fontsize=12)
    geoSave(fig, "pegs_harms")
end
