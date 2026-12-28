# Step B2 -- small 2-D SH FWI: bias of the model caused by the operator, against its prediction.
# Array: square of side 5 λ(f0) (10 points per wavelength on the coarse grid), 4 sources, 40 receivers,
# traces closer than 2.5 λ to the source not used. Data: OPT3w on the grid h/3 (Δt/3). Raw traces.
# Unknowns: coefficients m_k of cubic B-splines (spacing 1.2 λ), μ = 1 + Σ m_k φ_k, ρ = 1 known.
include(joinpath(@__DIR__, "stepB1.jl"))
using CairoMakie
const B2_OUT = mkpath(joinpath(EF_OUT, "stepB2"))
const B2_S = Setup(72, 72, 0.1, 12, 84, [(11.0, 31.0), (61.0, 41.0), (41.0, 11.0), (31.0, 61.0)],
    unique(vcat([[(11.0 + 5i, 11.0), (61.0, 11.0 + 5i), (61.0 - 5i, 61.0), (11.0, 61.0 - 5i)] for i in 0:9]...)))
# EF_PPW = 10 (default) or 20: points per wavelength of the inversion grid (h = 10/EF_PPW, same geometry)
const B2_Q = parse(Int, get(ENV, "EF_PPW", "10")) ÷ 10
const B2_H = 1 / B2_Q
const B2_TAG = B2_Q == 1 ? "" : "_ppw$(10B2_Q)"
const B2_RIDGE = parse(Float64, get(ENV, "EF_RIDGE", "1e-3"))     # relative to max diag J'J
b2_file(case, s, ridge=B2_RIDGE) = joinpath(B2_OUT, "fwi_$(case)_$(s)_ridge$(ridge)$(B2_TAG).jld2")
b2_basis() = Basis(B2_S, 12.0)
"True coefficients: 0 (homogeneous) or the projection of a Gaussian anomaly on the basis (so it is representable)."
function b2_true(case, Φ, D)
    case == "homog" && return zeros(size(Φ, 2))
    y = vec(gridOf(D, (x, z) -> smoothAnomaly(x, z; a=0.2, x0=36, z0=36, r=14) - 1)); M = Matrix(Φ)
    return (M'M + 1e-10I) \ (M'y)
end
b2_mu(D, Φ, m) = reshape(1 .+ Φ * m, D.g.nx, D.g.nz)
b2_mask() = [hypot((r .- p)...) >= 25 for r in B2_S.rec, p in B2_S.src]
b2_maskvec(D) = reduce(vcat, [repeat(Float64.(b2_mask()[:, is]), D.nt) for is in eachindex(B2_S.src)])

function b2_data(case)
    D1 = Disc(b_recipe(:OPT3w), B2_S, B2_H); m = b2_true(case, basisMatrix(b2_basis(), D1), D1); res = Dict{Int,Any}()
    for q in (2, 3)
        D = Disc(b_recipe(:OPT3w), B2_S, B2_H / q); T = sim(D, b2_mu(D, basisMatrix(b2_basis(), D), m))
        res[q] = reduce(vcat, perSource((is, t) -> vec(forward(D, t, B2_S, B2_S.src[is]).traces[:, 1:q:end]), T, B2_S))
        println("data $case h/$q done"); flush(stdout)
    end
    w = b2_maskvec(D1); err = norm(w .* (res[2] - res[3])) / norm(w .* res[3])
    println(@sprintf("%s: |d(h/2) - d(h/3)|/|d(h/3)| = %.3e  -> error of d(h/3) ~ %.1e (4th order: /(1.5^4-1))", case, err, err / 4.06))
    jldsave(joinpath(EF_CACHE, "data_$case$(B2_TAG).jld2"); d=res[3], m, err)
end

function b2_gradient(D, T, dat, Φ, m)
    n1 = length(B2_S.rec) * D.nt; mk = b2_mask(); rc = [node(D, r) for r in B2_S.rec]; μ = b2_mu(D, Φ, m); g = zeros(size(Φ, 2)); φ = 0.0
    parts = perSource(T, B2_S) do is, t
        F = forward(D, t, B2_S, B2_S.src[is]; store=true); r = (F.traces - reshape(dat[(is-1)*n1+1:is*n1], :, D.nt)) .* mk[:, is]
        Λ = labAdjoint(t, k -> (v = zeros(D.n); v[rc] .= r[:, k]; v))
        (0.5sum(abs2, r), Φ' * vec(labGradient(t, scaled(D, μ), F.U, Λ, ["μ"])["μ"]) ./ D.h^2)
    end
    for (a, b) in parts; φ += a; g .+= b; end
    return φ, g
end

function b2_fwi(case, s)
    data = JLD2.load(joinpath(EF_CACHE, "data_$case$(B2_TAG).jld2")); dat, mt = data["d"], data["m"]
    D = Disc(b_recipe(s), B2_S, B2_H); DA = Disc(b_recipe(:OPT3w), B2_S, B2_H); Φ = basisMatrix(b2_basis(), D); dA = derivativeMatrices(D, Φ)
    w = b2_maskvec(D); say(x) = (println(x); flush(stdout))
    # --- prediction at the true model
    Tt, TA = sim(D, b2_mu(D, Φ, mt)), sim(DA, b2_mu(D, Φ, mt)); t0 = time()
    jf = joinpath(EF_CACHE, "Jtrue_$(case)_$s$(B2_TAG).jld2")
    J = isfile(jf) ? JLD2.load(jf, "J") : (J0 = w .* jacobian(D, Tt, B2_S, dA); jldsave(jf; J=J0); J0); say("J at the true model: $(round(time() - t0)) s")
    λ = B2_RIDGE * maximum(sum(abs2, J; dims=1)); H = J'J + λ * I; ev = eigvals(Symmetric(J'J))
    say(@sprintf("ridge λ = %.3g; eigenvalues of J'J above λ: %d of %d", λ, count(>(λ), ev), length(ev)))
    u = w .* traces(D, Tt, B2_S); true_e = u - w .* dat
    ridge = -(H \ (λ * mt)); pred(e) = -(H \ (J' * e)) + ridge
    preds = Dict("true_error" => pred(true_e))
    if s !== :OPT3w
        es = Dict(k => reduce(vcat, [vec(errorField(DA, TA, T, B2_S, p, forward(D, Tt, B2_S, p; store=true).U)) for p in B2_S.src]) for (k, T) in (("e_tilde", Tt), ("e_opt", TA)))
        for (k, e) in es; preds[k] = pred(w .* e); say(@sprintf("%s vs true error of the traces: %.3f", k, norm(w .* e - true_e) / norm(true_e))); end
    end
    # --- one parameter: uniform μ (homogeneous case)
    uni = Dict{String,Float64}()
    if case == "homog"
        one1 = [sparse(ones(D.n))]; dU = derivativeMatrices(D, reduce(hcat, one1)); a = 0.0
        j1(a) = w .* jacobian(D, sim(D, fill(1 + a, D.g.nx, D.g.nz)), B2_S, dU)[:, 1]
        ju = j1(0.0); for (k, e) in (("true_error", true_e), (s === :OPT3w ? () : (("e_tilde", w .* es["e_tilde"]), ("e_opt", w .* es["e_opt"])))...); uni[k] = -dot(ju, e) / dot(ju, ju); end
        for it in 1:15
            j = j1(a); δ = -dot(j, w .* (traces(D, sim(D, fill(1 + a, D.g.nx, D.g.nz)), B2_S) - dat)) / dot(j, j); a += δ; abs(δ) < 1e-8 && break
        end
        uni["inverted"] = a; say("uniform μ: " * join(["$k $(round(100v; sigdigits=4)) %" for (k, v) in uni], ", "))
    end
    # --- FWI: exact adjoint gradient, Gauss-Newton matrix refreshed when progress slows
    m = zeros(length(mt)); T = sim(D, b2_mu(D, Φ, m)); φ, g = b2_gradient(D, T, dat, Φ, m); g .+= λ .* m; φ += λ / 2 * sum(abs2, m)
    case == "homog" || (J = w .* jacobian(D, T, B2_S, dA); H = J'J + λ * I)
    hist = [(φ, norm(g))]; g0 = norm(g); fresh = true
    for it in 1:40
        δ = -(H \ g); α = 1.0; local φn, gn, mn
        while true
            mn = m + α * δ; T = sim(D, b2_mu(D, Φ, mn)); φn, gn = b2_gradient(D, T, dat, Φ, mn); gn .+= λ .* mn; φn += λ / 2 * sum(abs2, mn)
            (φn <= φ * (1 + 1e-10) || α < 0.1) && break; α /= 2
        end
        ratio = norm(gn) / norm(g); m, φ, g = mn, φn, gn; push!(hist, (φ, norm(g)))
        say(@sprintf("it %2d  misfit %.6e  |g|/|g0| %.2e  step %.2g  max|δμ| %.1e", it, φ, norm(g) / g0, α, maximum(abs, Φ * δ) * α))
        maximum(abs, Φ * δ) * α < 2e-6 && break
        ratio > 0.4 && (J = w .* jacobian(D, T, B2_S, dA); H = J'J + λ * I)
    end
    U = w .* traces(D, T, B2_S)
    jldsave(b2_file(case, s); m, mt, preds, ridge, uni, hist, misfit_true=norm(true_e) / norm(w .* dat), misfit_end=norm(U - w .* dat) / norm(w .* dat), relerr=s === :OPT3w ? Dict() : Dict(k => norm(w .* e - true_e) / norm(true_e) for (k, e) in es))
end

function b2_plot()
    D = Disc(b_recipe(:OPT3w), B2_S, B2_H); Φ = basisMatrix(b2_basis(), D); f(m) = 100reshape(Φ * m, D.g.nx, D.g.nz)
    inside = [14 <= (i - 1) * D.h <= 58 && 14 <= (j - 1) * D.h <= 58 for i in 1:D.g.nx, j in 1:D.g.nz]; rows = NamedTuple[]
    for case in ("homog", "anomaly")
        schemes = filter(s -> isfile(b2_file(case, s)), [:CONVfd, :OPT3w, :CONVbox])
        isempty(schemes) && continue
        R = Dict(s => JLD2.load(b2_file(case, s)) for s in schemes)
        fig = Figure(size=(1250, 60 + 300length(schemes))); lim = maximum(maximum(abs, f(R[s]["m"] - R[s]["mt"])[inside]) for s in schemes)
        for (i, s) in enumerate(schemes)
            r = R[s]; b = f(r["m"] - r["mt"])
            cols = [("bias of the FWI", b), [(k, f(r["preds"][k])) for k in ("e_tilde", "e_opt", "true_error") if haskey(r["preds"], k)]...]
            for (j, (n, M)) in enumerate(cols)
                j == 1 || push!(rows, (; case, scheme=s, prediction=n, bias_centre_pct=b[36B2_Q+1, 36B2_Q+1], pred_centre_pct=M[36B2_Q+1, 36B2_Q+1], bias_mean_pct=mean(b[inside]), bias_rms_pct=sqrt(mean(abs2, b[inside])), pred_mean_pct=mean(M[inside]), pred_rms_pct=sqrt(mean(abs2, M[inside])),
                    rel_difference=norm((M-b)[inside]) / norm(b[inside]), correlation=cor(M[inside], b[inside]), misfit_true_model=r["misfit_true"], misfit_end=r["misfit_end"],
                    trace_error_of_e=get(r["relerr"], n, NaN), uniform_bias_pct=100get(r["uni"], "inverted", NaN), uniform_pred_pct=100get(r["uni"], n, NaN), ridge_rms_pct=sqrt(mean(abs2, f(r["ridge"])[inside])), iterations=length(r["hist"]) - 1, grad_reduction=r["hist"][end][2] / r["hist"][1][2]))
                label = Dict("bias of the FWI" => "inverted - true", "e_tilde" => "predicted, Ã e = A ũ - Γ f", "e_opt" => "predicted, A e = A ũ - Γ f", "true_error" => "predicted, true error")[n]
                ax = Axis(fig[i, j], aspect=1, yreversed=true, title="$s: $label", titlesize=13)
                heatmap!(ax, (0:D.g.nx-1) .* D.h, (0:D.g.nz-1) .* D.h, M, colormap=:balance, colorrange=(-lim, lim))
                scatter!(ax, B2_S.src, color=:black, marker=:star5, markersize=12); scatter!(ax, B2_S.rec, color=:black, markersize=4)
            end
        end
        Colorbar(fig[1:length(schemes), 5], colormap=:balance, colorrange=(-lim, lim), label="δμ (%)"); save(joinpath(B2_OUT, "bias_$(case)_ridge$(B2_RIDGE)$(B2_TAG).png"), fig)
        # raw wiggles at the true model, first source
        dat = JLD2.load(joinpath(EF_CACHE, "data_$case$(B2_TAG).jld2"), "d"); nr = length(B2_S.rec); fig = Figure(size=(1200, 600)); use = findall(b2_mask()[:, 1])[1:3:end]; mt = R[first(schemes)]["mt"]
        dd = reshape(dat[1:nr*D.nt], nr, D.nt); sc = 0.9 / maximum(abs, dd[use, :])
        for (i, s) in enumerate(schemes)
            Ds = Disc(b_recipe(s), B2_S, B2_H); u = forward(Ds, sim(Ds, b2_mu(Ds, Φ, mt)), B2_S, B2_S.src[1]).traces
            ax = Axis(fig[1, i], title="$s (orange) vs reference (black), true model", xlabel="t f0", ylabel="receiver"); t = (0:D.nt-1) .* D.dt .* 0.1
            for (k, r) in enumerate(use); lines!(ax, t, k .+ sc .* dd[r, :], color=:black, linewidth=2); lines!(ax, t, k .+ sc .* u[r, :], color="#D55E00", linewidth=1.2); end
        end
        save(joinpath(B2_OUT, "wiggles_$case$(B2_TAG).png"), fig)
    end
    open(joinpath(B2_OUT, "bias2D_ridge$(B2_RIDGE)$(B2_TAG).csv"), "w") do io; println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows); end
    foreach(r -> println(join(["$k=$(v isa Float64 ? round(v; sigdigits=4) : v)" for (k, v) in pairs(r)], "  ")), rows)
end

function runStepB2(a)
    a[1] == "data" ? b2_data(a[2]) : a[1] == "fwi" ? b2_fwi(a[2], Symbol(a[3])) : b2_plot()
end
