# Step A -- 1-D homogeneous medium, inversion of c alone.
#
# Exact: ρ ü - (μu')' = R(t) δ(x)  ->  u = (1/2ρc) ∫ R(t - |x|/c) dt,  R = Ricker, peak frequency f0.
# Units h = 1, c0 = 1, ρ = 1, Δt = C = 0.2, f0 = 1/G (G = points per wavelength at f0). Data = exact
# formula at c0; synthetics: A u = Γ f (OPT) or Ã ũ = Γ̃ f (CONV). Raw waveforms, least squares, no scaling.
using CairoMakie

const A1_C = 0.2
const A1_SCHEMES = (:CONVbox, :CONVfd, :OPT3, :OPT3w)
a1_ricker(t, f0) = (1 - 2(π * f0 * t)^2) * exp(-(π * f0 * t)^2)
a1_int(t, f0) = t * exp(-(π * f0 * t)^2)                       # ∫ Ricker
a1_exact(x, t, c, f0, t0; ρ=1.0) = a1_int(t - t0 - x / c, f0) / (2ρ * c)

function a1_setup(G)
    f0 = 1 / G; t0 = 1.6G; T = t0 + 5G + 1.6G
    (; G, f0, t0, nt=ceil(Int, T / A1_C) + 1, L=ceil(Int, (T + 5G) / 2) + 5, rec=[2, 3, 4, 5] .* G)
end

function a1_matrices(d, c, L)
    n = 2L + 1; co = uniformCoefficients(d, "lhs", Dict("ρ" => 1.0, "μ" => c^2))
    band(τ) = spdiagm((o => fill(get(co, (o, τ), 0.0), n - abs(o)) for o in -1:1)...)
    return band(1), band(0), band(-1)
end

"Right-hand side (Γ f) at step n for a point force R(t)δ(x) at node L+1; `gamma=false`: f on the row only."
function a1_rhs!(b, Γ, s, n; gamma=true, w=1.0)
    m = (length(b) + 1) ÷ 2
    gamma || (b[m] += w * s(n); return b)
    for ((o, τ), g) in Γ; b[m-o] += w * g * s(n + τ); end         # row r sees node r+o = m
    return b
end

function a1_march(d, c, S; gamma=true, store=false)
    Ap, A0, Am = a1_matrices(d, c, S.L); F = lu(Ap); n = 2S.L + 1
    Γ = uniformCoefficients(d, "rhs", Dict())
    s(k) = a1_ricker((k - 1) * A1_C - S.t0, S.f0)
    U = zeros(n, S.nt)
    for k in 2:S.nt-1
        b = -(A0 * U[:, k]) - Am * U[:, k-1]
        U[:, k+1] = F \ a1_rhs!(b, Γ, s, k; gamma)
    end
    return store ? U : U[S.L+1 .+ S.rec, :]
end

"""
Error field at the receivers from the defect of ũ:  A ũ - Γ f.
`solver = :tilde`: Ã e = A ũ - Γ f  (first order in A - Ã);  `:opt`: A e = A ũ - Γ f  (exactly ũ - u).
"""
function a1_error(dt, d, c, S; solver=:tilde)
    U = a1_march(dt, c, S; store=true)
    P = a1_matrices(d, c, S.L); Q = solver === :tilde ? a1_matrices(dt, c, S.L) : P
    Γ = uniformCoefficients(d, "rhs", Dict())
    s(k) = a1_ricker((k - 1) * A1_C - S.t0, S.f0)
    F = lu(Q[1]); E = zero(U)
    for k in 2:S.nt-1
        b = P[1] * U[:, k+1] + P[2] * U[:, k] + P[3] * U[:, k-1]
        a1_rhs!(b, Γ, s, k; w=-1.0)
        b .-= Q[2] * E[:, k] .+ Q[3] * E[:, k-1]
        E[:, k+1] = F \ b
    end
    return E[S.L+1 .+ S.rec, :]
end

"Hand-written compact operator with exact 1/12 weights: only used to explain the numbers of OPT3."
function a1_exact12()
    M = Dict(-1 => 1 / 12, 0 => 10 / 12, 1 => 1 / 12); D = Dict(-1 => 1.0, 0 => -2.0, 1 => 1.0); e = [(o, τ) for o in -1:1 for τ in -1:1]
    Dict("lhs" => [Dict("offset" => [o, τ], "terms" => [Dict("c" => M[o] * D[τ] / A1_C^2, "m" => [["ρ", [0, 0], 1]]),
        Dict("c" => -D[o] * M[τ], "m" => [["μ", [0, 0], 1]])]) for (o, τ) in e],
        "rhs" => [Dict("offset" => [o, τ], "terms" => [Dict("c" => M[o] * M[τ], "m" => [])]) for (o, τ) in e])
end

a1_data(S, c=1.0) = [a1_exact(x, (k - 1) * A1_C, c, S.f0, S.t0) for x in S.rec, k in 1:S.nt]

"Gauss-Newton on c (raw waveforms), derivative by central differences."
function a1_invert(d, D, S; c=1.0, gamma=true)
    for it in 1:30
        J = (a1_march(d, c + 1e-5, S; gamma) - a1_march(d, c - 1e-5, S; gamma)) / 2e-5
        δ = dot(J, D - a1_march(d, c, S; gamma)) / dot(J, J)
        c += δ
        abs(δ) < 1e-11 && return c, it
    end
    error("Gauss-Newton did not converge")
end

"Phase velocity error c_num/c - 1 of the scheme at frequency f (root θ of the stencil polynomial)."
function a1_dispersion(d, f)
    co = uniformCoefficients(d, "lhs", Dict("ρ" => 1.0, "μ" => 1.0)); φ = 2π * f * A1_C
    a(o) = sum(get(co, (o, τ), 0.0) * cos(τ * φ) for τ in -1:1)
    θ = acos(complex(-a(0) / 2a(1)))
    return 2π * f / real(θ) - 1
end

"First-order bias from dispersion alone: average of -(c_num/c-1) weighted by |∂u/∂c|² ~ f²|û|²."
function a1_predictDispersion(d, f0)
    fs = range(0.01f0, 3.5f0; length=800)
    w = [f^2 * (f * exp(-(f / f0)^2))^2 for f in fs]
    return -sum(w .* a1_dispersion.(Ref(d), fs)) / sum(w)
end

function runStepA()
    out = mkpath(joinpath(EF_OUT, "stepA")); rows = NamedTuple[]
    rec = Dict{Symbol,Any}(s => efRecipe("1DsismoTime", s, (1.0, A1_C)) for s in A1_SCHEMES)
    m = Dict("ρ" => 1.0, "μ" => 1.0)
    for s in A1_SCHEMES
        h = efRecipe("1DsismoTimeHomo", s, (1.0, A1_C))
        for b in ("lhs", "rhs")
            x = uniformCoefficients(rec[s], b, m); y = uniformCoefficients(h, b, m)
            println(rpad(s, 9), b == "lhs" ? "A" : "Γ", " (rows x = -1,0,1; columns t = -1,0,1)   |1DsismoTime - 1DsismoTimeHomo| = ",
                @sprintf("%.1e", maximum(abs(get(x, k, 0.0) - get(y, k, 0.0)) for k in union(keys(x), keys(y)))))
            for i in -1:1; println("    ", join([@sprintf("%12.6f", get(x, (i, j), 0.0)) for j in -1:1])); end
        end
    end
    rec[:exact12] = a1_exact12()
    for G in (10, 20, 40), s in (A1_SCHEMES..., :exact12)
        S = a1_setup(G); D = a1_data(S); d = rec[s]; conv = s in (:CONVbox, :CONVfd)
        U = a1_march(d, 1.0, S); c, it = a1_invert(d, D, S); cn, _ = a1_invert(d, D, S; gamma=false)
        J = (a1_march(d, 1 + 1e-5, S) - a1_march(d, 1 - 1e-5, S)) / 2e-5          # J̃ at c_true
        pred(e) = -100dot(J, e) / dot(J, J)
        et = conv ? a1_error(d, rec[:OPT3w], 1.0, S; solver=:tilde) : fill(NaN, size(U))
        eo = conv ? a1_error(d, rec[:OPT3w], 1.0, S; solver=:opt) : fill(NaN, size(U))
        push!(rows, (; G, scheme=s, bias_pct=100(c - 1), bias_withoutGamma_pct=100(cn - 1),
            dispersion_f0_pct=-100a1_dispersion(d, S.f0), dispersion_band_pct=100a1_predictDispersion(d, S.f0),
            pred_e_tilde_pct=pred(et), pred_e_opt_pct=pred(eo), pred_true_error_pct=pred(U - D),
            relerr_e_tilde=norm(et - (U - D)) / norm(U - D), relerr_e_opt=norm(eo - (U - D)) / norm(U - D),
            misfit_start=norm(U - D) / norm(D), misfit_end=norm(a1_march(d, c, S) - D) / norm(D), iterations=it))
        println(join(["$k=$(v isa Float64 ? round(v; sigdigits=4) : v)" for (k, v) in pairs(rows[end])], "  "))
        if G == 10 && s !== :exact12
            fig = Figure(size=(900, 620)); t = (0:S.nt-1) .* A1_C .* S.f0; sc = 0.8 / maximum(abs, D)
            ax = Axis(fig[1, 1], xlabel="t f0", ylabel="distance / λ(f0)", title="1-D, $s, 10 points per wavelength, c = c_true (raw traces)")
            line(X, col, w, lab) = for (r, x) in enumerate(S.rec)
                lines!(ax, t, x / G .+ sc .* X[r, :], color=col, linewidth=w, label=r == 1 ? lab : nothing)
            end
            line(D, :black, 2.5, "exact"); line(U, "#D55E00", 1.5, conv ? "ũ ($s)" : "u ($s)")
            conv && (line(U - D, "#999999", 2.5, "ũ - u_ex"); line(et, "#0072B2", 1.2, "e, solved with Ã"); line(eo, "#009E73", 1.2, "e, solved with A"))
            axislegend(ax, position=:lt); save(joinpath(out, "wiggles_$(s)_G10.png"), fig)
        end
    end
    open(joinpath(out, "bias1D.csv"), "w") do io
        println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows)
    end
    return rows
end
