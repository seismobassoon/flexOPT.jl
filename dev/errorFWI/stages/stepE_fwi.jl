# Step E, inversion part (included by stepE.jl). Synthetics from operator X, kernel from operator Y (X = Y: usual FWI).
const E_START = 300.0                                                            # σ (m) of the smoother starting model
e_jfile(s) = joinpath(EF_CACHE, "marm_J_$(s)$(E_TAG).jld2")
e_file(X, Y, start, ridge=B2_RIDGE) = joinpath(E_OUT, "fwi_syn-$(X)_ker-$(Y)_$(start)_ridge$(ridge)$(E_TAG).jld2")
e_data(M) = JLD2.load(e_fwd(M, :OPT3w, 6), "d")

"Everything for one grid: discretisations, true model, ΦE = μ_true .* Φ."
function e_setup(schemes)
    M = medium(); Ds = Dict(s => e_disc(M, s) for s in schemes); D = first(values(Ds)); ρ, μt = e_ρ(M, D), e_μ(M, D); Φ = basisMatrix(Basis(E_S, 12.0), D)
    return (; M, Ds, D, ρ, μt, Φ, ΦE=sparse(Diagonal(vec(μt))) * Φ, w=e_w(D.nt), dat=B2_Q == 1 ? e_data(M) : Float64[])        # step F brings its own data
end
e_model_at(s, m) = s.μt .+ reshape(s.ΦE * m, size(s.μt))
e_inside(D) = [14 <= (i - 1) * D.h <= 58 && 14 <= (j - 1) * D.h <= 58 for i in 1:D.g.nx, j in 1:D.g.nz]

"J_Yᵀ (R u_X - d) and the residual."
function e_gradient(s, X, Y, m)
    DX, DY = s.Ds[X], s.Ds[Y]; μ = e_model_at(s, m); mk = e_mask(); rc = [node(DY, r) for r in E_S.rec]; n1 = length(rc) * DY.nt
    TX = X === Y ? nothing : sim(DX, μ; ρ=s.ρ)
    parts = perSource(sim(DY, μ; ρ=s.ρ), E_S) do is, t
        p = E_S.src[is]; F = forward(DY, t, E_S, p; store=true); u = X === Y ? F.traces : forward(DX, clone(TX), E_S, p).traces
        r = (u - reshape(s.dat[(is-1)*n1+1:is*n1], :, DY.nt)) .* mk[:, is]; Λ = labAdjoint(t, k -> (v = zeros(DY.n); v[rc] .= r[:, k]; v))
        (vec(r), s.ΦE' * vec(labGradient(t, scaled(DY, μ; ρ=s.ρ), F.U, Λ, ["μ"])["μ"]) ./ DY.h^2)
    end
    return sum(last, parts), reduce(vcat, first.(parts))
end
e_jac(s, Y, m) = (D = s.Ds[Y]; s.w .* jacobian(D, sim(D, e_model_at(s, m); ρ=s.ρ), E_S, derivativeMatrices(D, s.ΦE)))

"J at the true model, trace errors at the true model, and the error fields."
function e_lin(Y)
    s = e_setup((:OPT3w, Y)); t0 = time(); J = e_jac(s, Y, zeros(size(s.Φ, 2))); D = s.Ds[Y]; T = sim(D, s.μt; ρ=s.ρ); true_e = s.w .* (traces(D, T, E_S) - s.dat); es = Dict{String,Vector{Float64}}()
    if Y !== :OPT3w
        DA = s.Ds[:OPT3w]; TA = sim(DA, s.μt; ρ=s.ρ)
        for (k, S) in (("e_tilde", T), ("e_opt", TA))
            es[k] = s.w .* reduce(vcat, [vec(errorField(DA, TA, S, E_S, p, forward(D, T, E_S, p; store=true).U)) for p in E_S.src]); println("$k vs true error of the traces: ", round(norm(es[k] - true_e) / norm(true_e); digits=4))
        end
    end
    jldsave(e_jfile(Y); J, true_e, es); println("$Y: J and errors, $(round(time() - t0)) s; relative trace error $(round(norm(true_e) / norm(s.w .* s.dat); sigdigits=4))")
end

"Coefficients of the smoother starting model (Vs smoothed with σ = E_START, true ρ), projected on the basis."
function e_start(s)
    ms = marmousi(E_START); v = gridOf(s.D, (x, z) -> spl(ms.vs, ms.d, E_X0 + E_DX * x, E_Z0 + E_DX * z) / s.M.c0); P = Matrix(s.Φ)
    return (P'P + 1e-8I) \ (P' * vec(s.ρ .* v .^ 2 ./ s.μt .- 1))
end

function e_fwi(X, Y, start; ridge=B2_RIDGE)
    s = e_setup(unique((X, Y))); say(x) = (println(x); flush(stdout)); nd = norm(s.w .* s.dat); K = size(s.Φ, 2)
    λ = ridge * maximum(sum(abs2, JLD2.load(e_jfile(:OPT3w), "J"); dims=1))                       # same λ everywhere, from A
    m0 = start == "true" ? zeros(K) : e_start(s); mref = start == "smoothref" ? m0 : zeros(K)     # reference of the regularisation
    m = copy(m0); J = start == "true" ? JLD2.load(e_jfile(Y), "J") : e_jac(s, Y, m); H = J'J + λ * I
    g, r = e_gradient(s, X, Y, m); g .+= λ .* (m .- mref); φ = 0.5sum(abs2, r) + λ / 2 * sum(abs2, m .- mref); g0 = norm(g); hist = [(norm(g), 0.0, norm(r) / nd)]; conv = 0; nref = 0
    say(@sprintf("start: residual %.4f, max|δμ/μ| %.3f", norm(r) / nd, maximum(abs, s.Φ * m)))
    for it in 1:40
        δ = -(H \ g); α = min(1.0, 0.3 / maximum(abs, s.Φ * δ)); old = norm(g); local mn, gn, rn, φn
        while true
            mn = m + α * δ; gn, rn = minimum(1 .+ s.Φ * mn) > 0.1 ? e_gradient(s, X, Y, mn) : (g, fill(Inf, length(r))); gn = gn .+ λ .* (mn .- mref); φn = 0.5sum(abs2, rn) + λ / 2 * sum(abs2, mn .- mref)
            (X !== Y || φn <= φ * (1 + 1e-10) || α < 0.02) && break; α /= 2
        end
        m, g, r, φ = mn, gn, rn, φn; st = α * maximum(abs, s.Φ * δ); push!(hist, (norm(g), st, norm(r) / nd))
        say(@sprintf("it %2d  |g|/|g0| %.2e  step %.2g  max|δμ/μ| %.1e  residual %.6f", it, norm(g) / g0, α, st, norm(r) / nd))
        st < 3e-6 && (conv = it; break)
        (norm(g) > 0.4old || α < 1) && nref < 12 && (J = e_jac(s, Y, m); H = J'J + λ * I; nref += 1)
    end
    conv == 0 && say("NOT CONVERGED"); jldsave(e_file(X, Y, start, ridge); m, m0, hist, conv, λ, nref)
end

"Bias of μ for a uniform medium seen by scheme s, at local speed c (min = 1): the μ that gives the right wavenumber at each frequency."
function e_local(s, D)
    co(ρ, μ) = uniformCoefficients(b_recipe(s), "lhs", Dict("ρ" => ρ, "μ" => μ)); P1, P2 = co((0.5 / D.dt)^2, 0.0), co(0.0, 1 / D.h^2); fs = 0.01:0.01:0.35; θs = range(0, π / 4; length=10)
    wf(f) = f * (f^2 * exp(-(f / 0.1)^2))^2                                      # sensitivity² ~ k² · |G|² · |source|²
    sy(P, kx, kz, ω) = sum(v * cos(o[1] * kx * D.h) * cos(o[2] * kz * D.h) * cos(o[3] * ω * D.dt) for (o, v) in P)
    return c -> sum(wf(f) * (-sy(P1, 2π * f / c * cos(t), 2π * f / c * sin(t), 2π * f) / sy(P2, 2π * f / c * cos(t), 2π * f / c * sin(t), 2π * f) / c^2 - 1) for f in fs, t in θs) / (length(θs) * sum(wf, fs))
end

function e_compare()
    s = e_setup((:OPT3w, :CONVfd)); D = s.D; ins = e_inside(D); f(m) = 100reshape(s.Φ * m, D.g.nx, D.g.nz); rms(A) = sqrt(mean(abs2, A[ins])); nm = Dict(:OPT3w => "A", :CONVfd => "Ã"); v = e_vs(s.M, D); P = Matrix(s.Φ); rows = NamedTuple[]; maps = Dict{Any,Any}()
    L = Dict(Y => JLD2.load(e_jfile(Y)) for Y in (:OPT3w, :CONVfd)); λ1 = maximum(sum(abs2, L[:OPT3w]["J"]; dims=1))
    Dh = Disc(b_recipe(:OPT3w), B2_S, 1.0)                                       # local formula checked on the homogeneous results of step B2 (10 points)
    for Y in (:CONVfd, :OPT3w); println(@sprintf("local formula, homogeneous case of step B2, %s: %.3f %%", nm[Y], 100e_local(Y, Dh)(1.0))); end
    for ridge in (1e-4, 1e-3, 1e-2), (X, Y, st) in ((:CONVfd, :CONVfd, "true"), (:OPT3w, :OPT3w, "true"), (:OPT3w, :CONVfd, "true"), (:CONVfd, :OPT3w, "true"), (:CONVfd, :CONVfd, "smooth"), (:OPT3w, :OPT3w, "smooth"), (:CONVfd, :CONVfd, "smoothref"), (:OPT3w, :OPT3w, "smoothref"))
        fl = e_file(X, Y, st, ridge); isfile(fl) || continue
        r = JLD2.load(fl); b = f(r["m"]); maps[X, Y, st, ridge] = b; J = L[Y]["J"]; H = J'J + ridge * λ1 * I; loc = 100 .* e_local(X, D).(v)
        pr = Dict{String,Any}("local formula" => loc, "local formula, filtered" => f(H \ (J' * (J * ((P'P + 1e-8I) \ (P' * vec(loc ./ 100)))))), "true error" => f(-(H \ (J' * L[X]["true_e"]))))
        for (k, e) in L[X]["es"]; pr[k] = f(-(H \ (J' * e))); end
        maps[X, Y, st, ridge, "pred"] = pr
        base = (; geometry=E_GEO, sigma_m=E_SIG, ridge, synthetic=nm[X], kernel=nm[Y], start=st, converged=r["conv"], residual_start=r["hist"][1][3], residual_end=r["hist"][end][3], mean_pct=mean(b[ins]), rms_pct=rms(b), std_pct=std(b[ins]), min_pct=minimum(b[ins]), max_pct=maximum(b[ins]), start_rms_pct=rms(f(r["m0"])))
        push!(rows, (; base..., prediction="none", pred_mean_pct=NaN, pred_rms_pct=NaN, rel_difference=NaN, correlation=NaN))
        X === Y && st == "true" && for (k, M) in sort(collect(pr); by=first); push!(rows, (; base..., prediction=k, pred_mean_pct=mean(M[ins]), pred_rms_pct=rms(M), rel_difference=rms(M - b) / rms(b), correlation=cor(M[ins], b[ins]))); end
        X === Y && st == "smooth" && haskey(maps, (X, X, "true", ridge)) && println("$(nm[X]) ridge $ridge: smooth start vs true start, rms difference $(rms(b - maps[X, X, "true", ridge])) %")
    end
    open(joinpath(E_OUT, "kernel_effect$(E_TAG).csv"), "w") do io
        println(io, "synthetic,rms_pct,rms_other_kernel_pct,kernel_effect_mean_pct,kernel_effect_rms_pct,relative")
        for (X, Z) in ((:CONVfd, :OPT3w), (:OPT3w, :CONVfd)); haskey(maps, (X, Z, "true", 1e-3)) && haskey(maps, (X, X, "true", 1e-3)) || continue
            a, b = maps[X, X, "true", 1e-3], maps[X, Z, "true", 1e-3]; l = join((nm[X], rms(a), rms(b), mean((b-a)[ins]), rms(b - a), rms(b - a) / rms(a)), ","); println(io, l); println("kernel effect: ", l); end
    end
    open(joinpath(E_OUT, "fwi$(E_TAG).csv"), "w") do io; println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows); end
    foreach(r -> println(join(["$k=$(v isa Float64 ? round(v; sigdigits=3) : v)" for (k, v) in pairs(r) if !(v isa Float64 && isnan(v)) && !(k in (:geometry, :sigma_m))], " ")), rows)
    e_figures(s, maps, f, ins, nm)
end

function e_figures(s, maps, f, ins, nm)
    D = s.D; xk, zk = (0:72) .* 0.025 .+ E_X0 / 1e3, (0:72) .* 0.025 .+ E_Z0 / 1e3; q(p) = (p[1] * 0.025 + E_X0 / 1e3, p[2] * 0.025 + E_Z0 / 1e3); nan(A) = A
    pan(gp, A, t, lim) = (a = Axis(gp, yreversed=true, aspect=1, title=t, titlesize=13); heatmap!(a, xk, zk, A, colormap=:balance, colorrange=(-lim, lim)); scatter!(a, q.(E_S.src), color=:black, marker=:star5, markersize=11); scatter!(a, q.(E_S.rec), color=:black, markersize=4); a)
    F, O = :CONVfd, :OPT3w
    if haskey(maps, (F, F, "true", 1e-3)) && haskey(maps, (O, O, "true", 1e-3))
        fig = Figure(size=(1700, 640)); lim = maximum(maximum(abs, maps[X, X, "true", 1e-3][ins]) for X in (F, O))
        for (i, X) in enumerate((F, O))
            pr = maps[X, X, "true", 1e-3, "pred"]; pan(fig[i, 1], maps[X, X, "true", 1e-3], "$(nm[X]): inverted - true", lim)
            for (j, (k, t)) in enumerate((("e_opt", "predicted, A e = A ũ - Γ f"), ("e_tilde", "predicted, Ã e = A ũ - Γ f"), ("true error", "predicted, true error"), ("local formula", "homogeneous formula, local points per λ"))); haskey(pr, k) && pan(fig[i, j+1], pr[k], t, lim); end
        end
        Colorbar(fig[1:2, 6], colormap=:balance, colorrange=(-lim, lim), label="δμ / local μ (%)"); save(joinpath(E_OUT, "bias$(E_TAG).png"), fig)
        lim2 = maximum(abs, maps[O, O, "true", 1e-3][ins]); fig = Figure(size=(420, 380)); pan(fig[1, 1], maps[O, O, "true", 1e-3], "A: inverted - true (own scale)", lim2); Colorbar(fig[1, 2], colormap=:balance, colorrange=(-lim2, lim2), label="δμ / local μ (%)"); save(joinpath(E_OUT, "biasA_ownscale$(E_TAG).png"), fig)
        rs = [r for r in (1e-4, 1e-3, 1e-2) if haskey(maps, (F, F, "true", r)) && haskey(maps, (O, O, "true", r))]; fig = Figure(size=(1050, 640))
        for (i, X) in enumerate((F, O)), (j, r) in enumerate(rs); pan(fig[i, j], maps[X, X, "true", r], "$(nm[X]), regularisation $r", lim); end
        Colorbar(fig[1:2, 4], colormap=:balance, colorrange=(-lim, lim), label="δμ / local μ (%)"); save(joinpath(E_OUT, "ridge$(E_TAG).png"), fig)
    end
    # start from the smoother model: relative error of μ before and after
    if haskey(maps, (F, F, "smooth", 1e-3))
        b0 = f(JLD2.load(e_file(F, F, "smooth", 1e-3), "m0")); fig = Figure(size=(1400, 340)); lim = maximum(abs, b0[ins]); pan(fig[1, 1], b0, "starting model - true", lim)
        for (j, (X, st)) in enumerate(((F, "smooth"), (O, "smooth"), (F, "smoothref"), (O, "smoothref"))); haskey(maps, (X, X, st, 1e-3)) && pan(fig[1, j+1], maps[X, X, st, 1e-3], "$(nm[X]): final - true$(st == "smoothref" ? ", ref. = start" : "")", lim); end
        Colorbar(fig[1, 6], colormap=:balance, colorrange=(-lim, lim), label="δμ / local μ (%)"); save(joinpath(E_OUT, "smoothstart$(E_TAG).png"), fig)
    end
    # raw traces at the true model, first source
    nr = length(E_S.rec); use = findall(e_mask()[:, 1]); use = use[1:max(1, length(use) ÷ 11):end]; dd = reshape(s.dat[1:nr*D.nt], nr, D.nt); sc = 0.9 / maximum(abs, dd[use, :]); fig = Figure(size=(1300, 640)); t = (0:D.nt-1) .* D.dt .* E_DX ./ s.M.c0; m0 = e_start(s)
    for (i, (X, m, lab)) in enumerate(((F, zero(m0), "Ã, true model"), (O, zero(m0), "A, true model"), (O, m0, "A, smoother starting model")))
        u = forward(s.Ds[X], sim(s.Ds[X], e_model_at(s, m); ρ=s.ρ), E_S, E_S.src[1]).traces; ax = Axis(fig[1, i], title="$lab (orange), data (black)", xlabel="time (s)", ylabel="receiver"; titlesize=14)
        for (k, r) in enumerate(use); lines!(ax, t, k .+ sc .* dd[r, :], color=:black, linewidth=2); lines!(ax, t, k .+ sc .* u[r, :], color="#D55E00", linewidth=1.2); end
    end
    save(joinpath(E_OUT, "wiggles$(E_TAG).png"), fig)
end

"Time shift (in periods 1/f0) of the starting model traces against the data, from the largest normalised cross-correlation: cycle skipping if > 0.5."
function e_shift()
    s = e_setup((:OPT3w,)); D = s.D; m0 = e_start(s); u = reshape(s.w .* traces(D, sim(D, e_model_at(s, m0); ρ=s.ρ), E_S), length(E_S.rec), D.nt, :); d = reshape(s.w .* s.dat, size(u)); mx = round(Int, 10 / D.dt); sh = Float64[]; cc = Float64[]
    for k in axes(u, 3), r in axes(u, 1)
        a, b = u[r, :, k], d[r, :, k]; norm(b) == 0 && continue
        c = [dot(a[max(1, 1 + l):min(end, end + l)], b[max(1, 1 - l):min(end, end - l)]) for l in -mx:mx]; i = argmax(c); push!(sh, (i - mx - 1) * D.dt * 0.1); push!(cc, c[i] / (norm(a) * norm(b)))
    end
    println(@sprintf("starting model σ = %.0f m: rms relative error of μ %.1f %% inside; trace shifts: max %.2f period, median |shift| %.2f; lowest correlation at the best shift %.2f", E_START, 100sqrt(mean(abs2, (reshape(s.Φ * m0, D.g.nx, D.g.nz))[e_inside(D)])), maximum(abs, sh), median(abs.(sh)), minimum(cc)))
end

function runE2(a)
    a[1] == "lin" ? e_lin(Symbol(a[2])) : a[1] == "fwi" ? e_fwi(Symbol(a[2]), Symbol(a[3]), a[4]; ridge=length(a) > 4 ? parse(Float64, a[5]) : B2_RIDGE) : a[1] == "shift" ? e_shift() : a[1] == "compare" ? e_compare() : return false
    return true
end
