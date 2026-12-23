# Step C -- which error biases the model: the one of the synthetics or the one of the kernel?
#
# Synthetics from operator X, kernel (Fréchet derivative: forward AND adjoint fields) from operator Y.
# The inversion looks for the root of   g(m) = J_Y(m)ᵀ (R u_X(m) - d) + λ m,
# with the same absolute λ and the same reference model (μ = 1) in the four cases. When X ≠ Y, g is not
# the gradient of the misfit: no line search; convergence is judged on |g| and on the step, then
# C_EXTRA more iterations measure how much the model still moves.
include(joinpath(@__DIR__, "stepB2.jl"))
const C_OUT = mkpath(joinpath(EF_OUT, "stepC"))
const C_EXTRA = 8
c_file(case, X, Y) = joinpath(C_OUT, "sep_$(case)_syn-$(X)_ker-$(Y)$(B2_TAG).jld2")
c_jtrue(case, s) = JLD2.load(joinpath(EF_CACHE, "Jtrue_$(case)_$s$(B2_TAG).jld2"), "J")

"g(m) without the λ m term, and the residual R u_X - d."
function c_gradient(DX, DY, dat, Φ, m)
    μ = b2_mu(DX, Φ, m); mk = b2_mask(); rc = [node(DX, r) for r in B2_S.rec]; n1 = length(rc) * DX.nt; TX = sim(DX, μ)
    parts = perSource(sim(DY, μ), B2_S) do is, tY
        p = B2_S.src[is]; F = forward(DY, tY, B2_S, p; store=true)
        uX = DX === DY ? F.traces : forward(DX, clone(TX), B2_S, p).traces
        r = (uX - reshape(dat[(is-1)*n1+1:is*n1], :, DX.nt)) .* mk[:, is]
        Λ = labAdjoint(tY, k -> (v = zeros(DX.n); v[rc] .= r[:, k]; v))
        (vec(r), Φ' * vec(labGradient(tY, scaled(DY, μ), F.U, Λ, ["μ"])["μ"]) ./ DX.h^2)
    end
    return sum(last, parts), reduce(vcat, first.(parts))
end

function c_run(case, X, Y)
    data = JLD2.load(joinpath(EF_CACHE, "data_$case$(B2_TAG).jld2")); dat, mt = data["d"], data["m"]
    DY = Disc(b_recipe(Y), B2_S, B2_H); DX = X === Y ? DY : Disc(b_recipe(X), B2_S, B2_H)
    Φ = basisMatrix(b2_basis(), DX); w = b2_maskvec(DX); nd = norm(w .* dat); say(x) = (println(x); flush(stdout))
    λ = B2_RIDGE * maximum(sum(abs2, c_jtrue(case, :OPT3w); dims=1))           # same λ in the four cases
    J = c_jtrue("homog", Y); H = J'J + λ * I                                   # kernel at the starting model μ = 1
    m = zeros(length(mt)); g, r = c_gradient(DX, DY, dat, Φ, m); g0 = norm(g); hist = [(g0, 0.0, norm(r) / nd)]; m1 = m
    conv, mconv, refreshed = 0, m, 0
    for it in 1:60
        δ = -(H \ g); m = m + δ; it == 1 && (m1 = m); old = norm(g)
        g, r = c_gradient(DX, DY, dat, Φ, m); g .+= λ .* m; st = maximum(abs, Φ * δ)
        push!(hist, (norm(g), st, norm(r) / nd))
        say(@sprintf("it %2d  |g|/|g0| %.2e  max|δμ| %.1e  residual %.6f", it, norm(g) / g0, st, norm(r) / nd))
        st > 1 && error("diverges")
        conv == 0 && st < 2e-6 && norm(g) / g0 < 2e-6 && (conv = it; mconv = m)
        conv > 0 && it >= conv + C_EXTRA && break
        if conv == 0 && norm(g) > 0.5old && refreshed < 2                      # kernel refreshed if progress is slow
            J = w .* jacobian(DY, sim(DY, b2_mu(DY, Φ, m)), B2_S, derivativeMatrices(DY, Φ)); H = J'J + λ * I; refreshed += 1
        end
    end
    conv == 0 && say("NOT CONVERGED")
    # first-order effect of the kernel error: one step of kernel Y from the solution with kernel X
    step = zero(m); fXX = c_file(case, X, X)
    if X !== Y && isfile(fXX)
        mx = JLD2.load(fXX, "m"); gx, _ = c_gradient(DX, DY, dat, Φ, mx); step = -(H \ (gx .+ λ .* mx))
    end
    jldsave(c_file(case, X, Y); m, mconv, m1, mt, hist, conv, λ, step, refreshed)
end

function c_plot()
    D = Disc(b_recipe(:OPT3w), B2_S, B2_H); Φ = basisMatrix(b2_basis(), D); f(m) = 100reshape(Φ * m, D.g.nx, D.g.nz); c = 36B2_Q + 1
    inside = [14 <= (i - 1) * D.h <= 58 && 14 <= (j - 1) * D.h <= 58 for i in 1:D.g.nx, j in 1:D.g.nz]; rows = NamedTuple[]
    rms(M) = sqrt(mean(abs2, M[inside])); nm = Dict(:OPT3w => "A", :CONVfd => "Ã"); S2 = (:OPT3w, :CONVfd)
    for case in ("homog", "anomaly")
        all(isfile(c_file(case, X, Y)) for X in S2, Y in S2) || continue
        R = Dict((X, Y) => JLD2.load(c_file(case, X, Y)) for X in S2, Y in S2); b(X, Y) = f(R[X, Y]["m"] - R[X, Y]["mt"])
        lim = maximum(maximum(abs, b(X, Y)[inside]) for X in S2, Y in S2); fig = Figure(size=(1100, 720))
        for (i, X) in enumerate(S2)
            Z = X === :OPT3w ? :CONVfd : :OPT3w; dif = b(X, Z) - b(X, X)
            for (j, (t, Q)) in enumerate((("synthetics $(nm[X]), kernel A", b(X, :OPT3w)), ("synthetics $(nm[X]), kernel Ã", b(X, :CONVfd)), ("effect of the other kernel", dif)))
                ax = Axis(fig[i, j], aspect=1, yreversed=true, title=t, titlesize=14); heatmap!(ax, (0:D.g.nx-1) .* D.h, (0:D.g.nz-1) .* D.h, Q, colormap=:balance, colorrange=(-lim, lim))
                scatter!(ax, B2_S.src, color=:black, marker=:star5, markersize=11); scatter!(ax, B2_S.rec, color=:black, markersize=4)
            end
            for Y in S2
                r = R[X, Y]; B = b(X, Y); B1 = f(r["m1"] - r["mt"]); h = r["hist"]; same = X === Y; st = f(r["step"]); bf = joinpath(B2_OUT, "fwi_$(case)_$(X)_ridge0.001$(B2_TAG).jld2")
                push!(rows, (; case, ppw=10B2_Q, synthetic=nm[X], kernel=nm[Y], mean_pct=mean(B[inside]), centre_pct=B[c, c], rms_pct=rms(B),
                    mean_it1_pct=mean(B1[inside]), centre_it1_pct=B1[c, c], residual_start=h[1][3], residual_end=h[end][3], residual_true_or_XX=R[X, X]["hist"][end][3],
                    iterations=r["conv"], grad_end=h[end][1] / h[1][1], drift_extra_pct=maximum(abs, f(r["m"] - r["mconv"])[inside]),
                    kernel_effect_rel=same ? 0.0 : rms(B - b(X, X)) / rms(b(X, X)), kernel_effect_rms_pct=same ? 0.0 : rms(B - b(X, X)), kernel_effect_mean_pct=same ? 0.0 : mean((B-b(X, X))[inside]),
                    first_order_vs_effect=same ? NaN : rms(st - (B - b(X, X))) / rms(B - b(X, X)), diff_with_stepB2_pct=same && isfile(bf) ? maximum(abs, f(r["m"] - JLD2.load(bf, "m"))[inside]) : NaN, refreshed=r["refreshed"]))
            end
        end
        Colorbar(fig[1:2, 4], colormap=:balance, colorrange=(-lim, lim), label="δμ (%)"); save(joinpath(C_OUT, "separation_$case$(B2_TAG).png"), fig)
    end
    open(joinpath(C_OUT, "separation$(B2_TAG).csv"), "w") do io; println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows); end
    foreach(r -> println(join(["$k=$(v isa Float64 ? round(v; sigdigits=4) : v)" for (k, v) in pairs(r)], "  ")), rows)
end
runStepC(a) = a[1] == "plot" ? c_plot() : c_run(a[1], Symbol(a[2]), Symbol(a[3]))
