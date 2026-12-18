# dev/pegs_dec2026/stages/halfspace.jl -- prompt elasto-gravity signals (PEGS) in a 2-D half-space with a free surface,
# with the self-gravitating entry "2DsismoFreqSelfGravity" (OPT3). Air above the surface (ρ = 0): ψ is solved there
# too, u is not (identity rows). Free surface: σxz = σzz = 0 on the top solid row (one-sided ∂z, second order).
# v1 (M0 1e21, σ_t 20 s): source far too long, its P wave started before the 'P arrival' marked at the centroid
# time -> v2: σ_t = 4 s, onset = centroid − 2.5σ_t, realistic 2-D moment per length (1e17 N m/m), fmax 0.12 Hz.
# Source: 45° thrust, moment tensor M0 [[-1,0],[0,1]] in (x, z), Gaussian of width s at depth zs, moment = smooth
# step of rise time τ (moment-rate Gaussian). Stations on the surface at x = 100..400 km.
# Observables at the surface (z up):
#   δg_z = −∂zφ₁ = −4πGρ0 ∂zψ (Eulerian, at the station position)
#   free-air term: the station moves by u_z in g0(z) = g0 (1 − 2z/R): δg_FA = +2 g0 u_z / R (up component)
#   gravimeter-like signal δg_z + δg_FA; accelerometer (inertial sensor) a_z = ü_z − (δg_z + δg_FA)
# Two runs: feedback κ∇ψ ON (self-gravitating motion: the gravity perturbation moves the ground) and OFF.
# Not included: the background-gravity (g₀) terms of the momentum equation (buoyancy / initial stress advection);
# Juhel et al. show they change the PEGS amplitude by tens of percent at long periods -> next step.
PH = (ρ=3300.0, α=8000.0, β=8000.0 / sqrt(3), G=6.674e-11, g0=9.81, R=6371e3, M0=1e17, zs=-30e3, s=6e3, τ=4.0, t0=20.0,
    Lh=450e3, Ls=300e3, Hair=300e3, Rsp=1e-3, T=480.0, σT=2.5, fmax=0.12, dx=5e3, st=[100e3, 200e3, 300e3, 400e3])

# source time function used when synthesising the time series (not part of the cached frequency solutions; PH.τ,
# PH.t0 are kept only so that the cache key stays the same). σ_t 4 s rang at fmax (Gibbs, period 1/fmax) and
# drowned the pre-P window: 8 s makes the moment-rate spectrum e^{-18} at 0.12 Hz.
PP = (τ=8.0, t0=60.0, pre=4.5)   # P 'onset' = centroid − pre·σ_t + travel time: the Gaussian tail of the P wave is
                                  # e^{-pre²/2} ≈ 4e-5 there, below the PEGS (P is ~1e3 × larger)

phRecipe = geoRecipe("2DsismoFreqSelfGravity")

function phSolve(ωs; feedback=true, dx=PH.dx)
    nx = 1 + 2round(Int, (PH.Lh + PH.Ls) / dx); nb = round(Int, (PH.Lh + PH.Ls) / dx); na = round(Int, PH.Hair / dx)
    nz = nb + 1 + na; ks = nb + 1; shape = (nx, nz); Np = nx * nz; LI = LinearIndices(shape)
    xs = ((1:nx) .- (nx + 1) ÷ 2) .* dx; zs = ((1:nz) .- ks) .* dx
    solid = [zs[k] <= 0 for i in 1:nx, k in 1:nz]
    ρ = PH.ρ .* solid; λ = (PH.ρ * (PH.α^2 - 2PH.β^2)) .* solid; μ = (PH.ρ * PH.β^2) .* solid
    γ = zeros(shape); γmax = 3PH.α * log(1 / PH.Rsp) / (2PH.Ls)
    for I in CartesianIndices(shape)
        solid[I] || continue
        d = max(abs(xs[I[1]]) - PH.Lh, -zs[I[2]] - PH.Lh)
        d > 0 && (γ[I] = γmax * (d / PH.Ls)^2)
    end
    κ = feedback ? 4π * PH.G * PH.ρ * PH.ρ : 0.0
    z = zeros(shape)
    a0 = geoAssemble(phRecipe, [z, λ ./ dx^2, μ ./ dx^2, κ / dx .* solid, dx .* solid]; name="ph_K")
    M1 = geoAssemble(phRecipe, [ρ, z, z, z, z]; name="ph_M").A
    Mg = geoAssemble(phRecipe, [ρ .* γ, z, z, z, z]; name="ph_Mg").A
    Z = geoAssemble(phRecipe, [z, z, z, z, z]; name="ph_Z").A     # material-free ∇²ψ: keep it only once (in K0)
    M1 = M1 - Z; Mg = Mg - Z
    pr = [3(p - 1) + f for f in 1:3 for p in 1:Np]
    K0 = a0.A[pr, :]; M1 = M1[pr, :]; Mg = Mg[pr, :]
    # source: f_i = −∂j M_ij G_s (Gaussian moment density), M = M0 diag(−1, 1)
    F = zeros(3Np)
    for I in CartesianIndices(shape)
        X = xs[I[1]]; Z = zs[I[2]] - PH.zs; G = exp(-(X^2 + Z^2) / (2PH.s^2)) / (2π * PH.s^2)
        F[LI[I]] = PH.M0 * (-X / PH.s^2) * G             # −∂x(−M0 G)
        F[LI[I]+Np] = -PH.M0 * (-Z / PH.s^2) * G         # −∂z(M0 G)
    end
    bF = (a0.R[pr, :] * F)
    # special rows: outer ring (u = 0, ψ = 0), air u (identity), free surface (top solid row, inside the frame)
    I_ = Int[]; J_ = Int[]; V_ = Float64[]; special = Int[]
    add!(r, c, v) = (push!(I_, r); push!(J_, c); push!(V_, v))
    col(i, k, f) = LI[i, k] + (f - 1) * Np
    for k in 1:nz, i in 1:nx
        p = LI[i, k]; ring = i in (1, nx) || k in (1, nz)
        if ring || !solid[i, k]
            for f in (ring ? (1:3) : (1:2))
                push!(special, col(i, k, f)); add!(col(i, k, f), col(i, k, f), 1.0)
            end
        elseif k == ks
            lt, mt = λ[i, k], μ[i, k]
            rx, rz = col(i, k, 1), col(i, k, 2); push!(special, rx, rz)
            for (r, f, w) in ((rx, 1, mt), (rz, 2, lt + 2mt))
                add!(r, col(i, k, f), 1.5w); add!(r, col(i, k - 1, f), -2.0w); add!(r, col(i, k - 2, f), 0.5w)
            end
            add!(rx, col(i + 1, k, 2), 0.5mt); add!(rx, col(i - 1, k, 2), -0.5mt)
            add!(rz, col(i + 1, k, 1), 0.5lt); add!(rz, col(i - 1, k, 1), -0.5lt)
        end
    end
    keep = trues(3Np); keep[special] .= false
    S = sparse(I_, J_, V_, 3Np, 3Np)
    bF[special] .= 0
    solver = UPSolver(); out = Vector{Any}()
    stn = [((nx + 1) ÷ 2 + round(Int, x / dx), ks) for x in PH.st]
    for ω in ωs
        A = dropzeros!(Diagonal(keep) * (K0 .- ω^2 .* M1 .+ (im * ω) .* Mg)) + S
        x = upSolve!(solver, A, ComplexF64.(bF))
        push!(out, [(x[col(i, k, 2)], (x[col(i, k + 1, 3)] - x[col(i, k - 1, 3)]) / (2dx)) for (i, k) in stn])   # u_z, ∂zψ
    end
    out
end

phParams = Dict{String,Any}("stage" => "halfspace", "codeVersion" => CODE_VERSION["halfspace"], "ph" => PH)
devRedo!("halfspace", phParams, GEO_CACHE_DIR, "halfspace")
phResult = myProduceOrLoad(phParams, GEO_CACHE_DIR, "halfspace") do cfg
    σ = PH.σT * π / PH.T; fs = collect(0:1/PH.T:PH.fmax); ωs = 2π .* fs .- im * σ
    out = Dict{String,Any}("fs" => fs, "σ" => σ)
    for fb in (true, false)
        t = @elapsed res = phSolve(ωs; feedback=fb)
        @printf("  feedback %-5s: %d frequencies, %.0f s\n", fb, length(fs), t)
        out["fb_$fb"] = res
    end
    out
end

let R = phResult, fs = R["fs"], σ = R["σ"], c = 4π * PH.G * PH.ρ
    ωs = 2π .* fs .- im * σ; nt = 1800; tt = range(0, PH.T * 0.6, length=nt)
    stf(ω) = exp(-ω^2 * PP.τ^2 / 2) * exp(-im * ω * PP.t0) / (im * ω)   # moment step of unit size, Gaussian rate (σ_t = τ, centroid t0)
    tser(X) = [exp(σ * t) / PH.T * real(X[1] * stf(ωs[1]) + 2sum(X[j] * stf(ωs[j]) * cis(2π * fs[j] * t) for j in 2:length(fs))) for t in tt]
    sig = Dict{String,Any}()
    for fb in (true, false), q in eachindex(PH.st)
        uz = [R["fb_$fb"][j][q][1] for j in eachindex(fs)]; dzψ = [R["fb_$fb"][j][q][2] for j in eachindex(fs)]
        dg = tser(-c .* dzψ .+ 2PH.g0 / PH.R .* uz); acc = tser(-(ωs .^ 2) .* uz)
        sig["$fb$q"] = (dg=dg .* 1e9, acc=acc .* 1e9, a=(acc .- dg) .* 1e9)
    end
    # the elastic (no-feedback) run is zero before P in the continuum; numerically it carries the Gaussian tail of the
    # P wave and dispersion leakage (~1e3 × the PEGS before 4.5σ_t). The motion INDUCED by gravity is the difference
    # of the two runs (the problem is linear and the feedback is a small perturbation), so the PEGS accelerometer signal is
    #     a_z = (ü_z[on] − ü_z[off]) − δg_z
    fig = Figure(size=(1300, 950), fontsize=13)
    ax1 = Axis(fig[1, 1], xlabel="time (s)", ylabel="normalised per station", title="(a) gravity change δg_z + free-air term at the surface")
    ax2 = Axis(fig[1, 2], xlabel="time (s)", ylabel="normalised per station", title="(b) before P: −δg_z (red dashed) and accelerometer a_z (black)")
    ax3 = Axis(fig[2, 1:2], xlabel="time (s)", ylabel="nm/s²", title="(c) 400 km, before P: −δg_z (red), ü_z induced by gravity (blue), accelerometer a_z (black), numerical leakage of the elastic run (grey)")
    # 100 km is not plotted: its pre-P window (< 37 s) is shorter than the source, and the wrap-around of the final
    # static offset (e^{-σT} = 4e-4 of it) is comparable to its 1 nm/s² signal
    for (q, x) in enumerate(PH.st)
        q == 1 && continue
        tp = PP.t0 - PP.pre * PP.τ + hypot(x, PH.zs) / PH.α; pre = tt .< tp
        s1, s0 = sig["true$q"], sig["false$q"]; ind = s1.acc .- s0.acc; a = ind .- s1.dg
        sc = maximum(abs, s1.dg[pre]) * 1.2; off = 2.5(q - 2)
        lines!(ax1, tt, off .+ s1.dg ./ sc, color=:black)
        text!(ax1, 3, off + 0.6, text=@sprintf("%.0f km (scale %.2g nm/s²)", x / 1e3, sc), fontsize=11)
        lines!(ax2, tt[pre], off .- s1.dg[pre] ./ sc, color=:red, linestyle=:dash); lines!(ax2, tt[pre], off .+ a[pre] ./ sc, color=:black)
        for ax in (ax1, ax2); lines!(ax, [tp, tp], [off - 1, off + 1], color=:blue); end
        @printf("  %3.0f km, before P (t < %.0f s): max|δg| %.3g nm/s², max|ü induced| %.3g, max|a_z| %.3g (a/δg %.2f), leakage of the elastic run %.3g\n",
            x / 1e3, tp, maximum(abs, s1.dg[pre]), maximum(abs, ind[pre]), maximum(abs, a[pre]), maximum(abs, a[pre]) / maximum(abs, s1.dg[pre]), maximum(abs, s0.acc[pre]))
    end
    xlims!(ax1, 0, 100); xlims!(ax2, 0, 75); ylims!(ax1, -1.5, 6.5); ylims!(ax2, -1.5, 6.5)
    q = length(PH.st); tp = PP.t0 - PP.pre * PP.τ + hypot(PH.st[q], PH.zs) / PH.α; w = tt .< tp
    s1, s0 = sig["true$q"], sig["false$q"]; ind = s1.acc .- s0.acc
    lines!(ax3, tt[w], -s1.dg[w], color=:red, label="−δg_z (with free-air)")
    lines!(ax3, tt[w], ind[w], color=:blue, label="ü_z induced by the gravity perturbation")
    lines!(ax3, tt[w], ind[w] .- s1.dg[w], color=:black, linewidth=2, label="accelerometer a_z = ü_z − δg_z")
    lines!(ax3, tt[w], s0.acc[w], color=:gray, linestyle=:dot, label="elastic run (should be 0): leakage")
    axislegend(ax3, position=:lb, framevisible=false)
    Label(fig[0, 1:2], @sprintf("PEGS in a self-gravitating 2-D half-space (OPT3, entry 2DsismoFreqSelfGravity): 45° thrust, M0 = %.0e N m/m at %.0f km, moment-rate Gaussian σ_t = %.0f s; blue: P onset", PH.M0, -PH.zs / 1e3, PP.τ), fontsize=12)
    geoSave(fig, "pegs_halfspace")
end
