# Step F -- step E at h = 25 m (EF_PPW=10) and h = 12.5 m (EF_PPW=20): which error field predicts the bias of Ã?
# Same continuous model, window, array, f0, Courant number and basis (in metres). The misfit is a sum over time samples,
# so JᵀJ doubles when Δt is halved: the same regularisation is λ(h/2) = 2 λ(h), λ(h) = ridge · max diag J_AᵀJ_A at h.
# Data: Richardson extrapolation (order 2, measured in step E) of A on h/4 and h/6.
include(joinpath(@__DIR__, "stepE.jl"))
const F_OUT = mkpath(joinpath(EF_OUT, "stepF")); const F_Q = B2_Q
f_ref(q) = joinpath(EF_CACHE, "marmF_ref_q$(q)$(E_TAG).jld2")
f_lin(q=F_Q) = joinpath(EF_CACHE, "marmF_lin_q$(q)$(E_TAG).jld2")
f_fwi(s, r, ε=0.0, q=F_Q) = joinpath(EF_CACHE, "marmF_fwi_$(s)_q$(q)_r$(r)_eps$(ε)$(E_TAG).jld2")
"Traces of A on h/q (q = 4 or 6), kept at the time samples of h/2."
function f_reference(q)
    M = medium(); D = e_disc(M, :OPT3w, q); t0 = time(); T = sim(D, e_μ(M, D); ρ=e_ρ(M, D)); st = q ÷ 2
    jldsave(f_ref(q); c=perSource((is, t) -> forward(D, t, E_S, E_S.src[is]).traces[:, 1:st:end], T, E_S)); println("A h/$q $(E_GEO): $(round(time() - t0)) s")
end
function f_data(q=F_Q; order=2)
    a, b = (JLD2.load(f_ref(k), "c") for k in (4, 6)); reduce(vcat, [vec((y + (y - x) / ((6 / 4)^order - 1))[:, 1:(2÷q):end]) for (x, y) in zip(a, b)])
end
f_setup() = (s = e_setup((:OPT3w, :CONVfd)); (; s..., dat=f_data()))
f_λ() = maximum(sum(abs2, JLD2.load(e_jfile(:OPT3w), "J"); dims=1)) * F_Q

"J of Ã at the true model, its trace errors and both error fields; adjoint check of J."
function f_linear()
    s = f_setup(); t0 = time(); Y = :CONVfd; D, DA = s.Ds[Y], s.Ds[:OPT3w]; K = size(s.Φ, 2)
    J = F_Q == 1 ? JLD2.load(e_jfile(Y), "J") : e_jac(s, Y, zeros(K)); println("J: $(round(time() - t0)) s"); flush(stdout)
    T, TA = sim(D, s.μt; ρ=s.ρ), sim(DA, s.μt; ρ=s.ρ); nd = norm(s.w .* s.dat)
    ut, ua = traces(D, T, E_S), traces(DA, TA, E_S); et = s.w .* (ut - s.dat); eg = s.w .* (ut - ua)              # against the data; against A on the same grid
    U = perSource((is, t) -> forward(D, t, E_S, E_S.src[is]; store=true).U, T, E_S)
    ef(S) = s.w .* reduce(vcat, perSource((is, t) -> vec(errorField(DA, TA, t, E_S, E_S.src[is], U[is])), S, E_S)); ett, eo = ef(T), ef(TA)
    println("A e against ũ - u of A on the same grid (identity): ", norm(eo - eg) / norm(eg)); g, _ = e_gradient(s, Y, Y, zeros(K)); println("J'r against the adjoint gradient: ", norm(J' * et - g) / norm(g))
    jldsave(f_lin(); H=J'J, Jt=J' * et, Jtilde=J' * ett, Jopt=J' * eo, Jgrid=J' * eg, err=norm(et) / nd, errA=norm(s.w .* (ua - s.dat)) / nd, rel_tilde=norm(ett - et) / norm(et), rel_opt=norm(eo - et) / norm(et))
    println("lin q=$F_Q $(E_GEO): trace error Ã $(norm(et)/nd), A $(norm(s.w .* (ua - s.dat))/nd); Ã e, A e against the true error: $(norm(ett - et)/norm(et)), $(norm(eo - et)/norm(et)); $(round(time() - t0)) s")
end

"Operator Ã + ε (A - Ã), both sides: matrices and sources; ε = 1 is A on the same grid."
function f_mixed(s, ε)
    Ta, Tt = sim(s.Ds[:OPT3w], s.μt; ρ=s.ρ), sim(s.Ds[:CONVfd], s.μt; ρ=s.ρ); mix(a, b) = b + ε * (a - b); Ap = mix(Ta.Ap, Tt.Ap)
    T = TimeSim(Tt.g, Tt.entries, Tt.ndof, Ap, mix(Ta.A0, Tt.A0), mix(Ta.Am, Tt.Am), lu(Ap), Tt.nt, Tt.dt); D = s.Ds[:CONVfd]
    return reduce(vcat, perSource(T, E_S) do is, t
        W = Dict{Int,Vector{Float64}}(); for (sch, c) in ((:OPT3w, ε), (:CONVfd, 1 - ε)), (k, w) in gammaSource(s.Ds[sch], E_S, E_S.src[is]); W[k] = get(W, k, zeros(D.nt)) + c * w; end
        vec(labForward(t, collect(W); rec=[node(D, r) for r in E_S.rec]).traces)
    end)
end

"FWI from the true model. The matrix H only drives the iterations (for A: the one of A at h); the gradient is exact."
function f_run(X, ridge, ε=0.0)
    s = f_setup(); λ = ridge * f_λ(); K = size(s.Φ, 2); ε > 0 && (s = (; s..., dat=f_mixed(s, ε))); nd = norm(s.w .* s.dat)
    H = X === :CONVfd ? JLD2.load(f_lin(), "H") : (J = JLD2.load(e_jfile(X), "J"); F_Q * J'J); H = lu(H + λ * I); m = zeros(K); ok = false; its = 0; g0 = 0.0; gt = zeros(K); re = 0.0; prev = Inf
    for it in 0:40
        g, r = e_gradient(s, X, X, m); it == 0 && (gt = copy(g); g0 = norm(g)); g .+= λ .* m; re = norm(r) / nd; its = it; δ = -(H \ g); st = maximum(abs, s.Φ * δ)
        println(@sprintf("it %2d |g|/|g0| %.2e next step %.1e residual %.6f", it, norm(g) / g0, st, re)); flush(stdout); st < 2e-6 && (ok = true; break); st > 1.5prev && it > 3 && break
        it > 0 && it % 8 == 0 && st > 0.3prev && (J = e_jac(s, X, m); H = lu(J'J + λ * I); δ = -(H \ g))       # slow: matrix at the current model
        prev = st; m = m + δ
    end
    ok || println("NOT CONVERGED"); jldsave(f_fwi(X, ridge, ε); m, ok, its, gt, residual=re, λ)
end

function f_compare()
    M = medium(); D = e_disc(M, :OPT3w, 1); ins = vec(e_inside(D)); P = 100Matrix(basisMatrix(Basis(E_S, 12.0), D))[ins, :]; rms(v) = sqrt(mean(abs2, v)); λ0 = maximum(sum(abs2, JLD2.load(e_jfile(:OPT3w), "J"); dims=1)); rows = NamedTuple[]; V = Dict{Any,Any}()
    for r in (1e-3, 1e-4, 1e-2), q in (1, 2)
        isfile(f_fwi(:CONVfd, r, 0.0, q)) && isfile(f_fwi(:OPT3w, r, 0.0, q)) || continue
        L = JLD2.load(f_lin(q)); H = L["H"] + r * λ0 * q * I; Bt, Ba = JLD2.load(f_fwi(:CONVfd, r, 0.0, q)), JLD2.load(f_fwi(:OPT3w, r, 0.0, q)); (Bt["ok"] && Ba["ok"]) || println("NOT CONVERGED: ridge $r q $q")
        b, a = P * Bt["m"], P * Ba["m"]; p(k) = -P * (H \ L[k]); pt, po, pe = p("Jtilde"), p("Jopt"), p("Jt"); lin, rep = b - pe, pt - pe       # b - p̃ = lin - rep
        V[r, q] = (; b, a, pt, po, pe)
        push!(rows, (; geometry=E_GEO, ridge=r, h_m=25 / q, bias_mean=mean(b), bias_rms=rms(b), biasA_mean=mean(a), biasA_rms=rms(a), ratio=rms(b) / rms(a), err_Atilde_e=rms(pt - b), err_A_e=rms(po - b), err_true_e=rms(pe - b), rel_Atilde_e=rms(pt - b) / rms(b), rel_A_e=rms(po - b) / rms(b), rel_true_e=rms(pe - b) / rms(b),
            mean_err_Atilde_e=mean(pt - b), mean_err_A_e=mean(po - b), linearisation=rms(lin), replacement=rms(rep), corr_lin_rep=dot(lin, rep) / norm(lin) / norm(rep), trace_err_tilde=L["err"], trace_err_A=L["errA"], trace_rel_tilde=L["rel_tilde"], trace_rel_opt=L["rel_opt"], residual=Bt["residual"]))
    end
    wr(n, R) = (open(io -> (println(io, join(keys(R[1]), ",")); foreach(x -> println(io, join(values(x), ",")), R)), joinpath(F_OUT, "$n$(E_TAG).csv"), "w"); println("== $n"); foreach(x -> println(join([v isa Float64 ? "$k=$(round(v; sigdigits=3))" : "$k=$v" for (k, v) in pairs(x)], " ")), R))
    wr("two_steps", rows); od = NamedTuple[]
    for r in (1e-3, 1e-4, 1e-2); x = filter(z -> z.ridge == r, rows); length(x) == 2 || continue
        o(k) = log2(x[1][k] / x[2][k]); push!(od, (; geometry=E_GEO, ridge=r, bias_rms=o(:bias_rms), biasA_rms=o(:biasA_rms), err_Atilde_e=o(:err_Atilde_e), err_A_e=o(:err_A_e), err_true_e=o(:err_true_e), linearisation=o(:linearisation), replacement=o(:replacement), trace_err_tilde=o(:trace_err_tilde), trace_err_A=o(:trace_err_A))); end
    isempty(od) || wr("orders", od)
    # ε test: data from Ã + ε (A - Ã) on the same grid. First order in ε: p̃ = ε p̃(1), exactly
    er = NamedTuple[]
    for q in (1, 2), ε in (0.125, 0.25, 0.5, 1.0); isfile(f_fwi(:CONVfd, 1e-3, ε, q)) || continue
        L = JLD2.load(f_lin(q)); R = JLD2.load(f_fwi(:CONVfd, 1e-3, ε, q)); H = L["H"] + 1e-3 * λ0 * q * I; b = P * R["m"]; pt = -ε * P * (H \ L["Jtilde"]); pe = -P * (H \ R["gt"]); lin, rep = b - pe, pt - pe
        push!(er, (; geometry=E_GEO, h_m=25 / q, eps=ε, ok=R["ok"], bias_rms=rms(b), rel_Atilde_e=rms(pt - b) / rms(b), rel_true_e=rms(pe - b) / rms(b), err_Atilde_e=rms(pt - b), linearisation=rms(lin), replacement=rms(rep), corr_lin_rep=dot(lin, rep) / norm(lin) / norm(rep), slope_lin_rep=dot(lin, rep) / dot(lin, lin)))
    end
    isempty(er) || wr("epsilon", er)
    haskey(V, (1e-3, 2)) && haskey(V, (1e-3, 1)) || return
    fig = Figure(size=(1750, 700)); xk, zk = (14:58) .* 0.025 .+ E_X0 / 1e3, (14:58) .* 0.025 .+ E_Z0 / 1e3; sq(v) = reshape(v, 45, 45)
    for q in (1, 2)
        v = V[1e-3, q]; lim = maximum(abs, v.b); T = [("Ã: inverted - true", v.b), ("predicted, Ã e", v.pt), ("predicted, A e", v.po), ("Ã e: prediction - bias", v.pt - v.b), ("A e: prediction - bias", v.po - v.b), ("A: inverted - true", v.a)]
        for (j, (t, A)) in enumerate(T); ax = Axis(fig[q, j], yreversed=true, aspect=1, title="$t", titlesize=14, ylabel=j == 1 ? "h = $(25/q) m    depth (km)" : ""); heatmap!(ax, xk, zk, sq(A), colormap=:balance, colorrange=(-lim, lim)); end
        Colorbar(fig[q, 7], colormap=:balance, colorrange=(-lim, lim), label="δμ / local μ (%)")
    end
    save(joinpath(F_OUT, "two_steps$(E_TAG).png"), fig)
end
runStepF(a) = a[1] == "ref" ? f_reference(parse(Int, a[2])) : a[1] == "lin" ? f_linear() : a[1] == "fwi" ? f_run(Symbol(a[2]), parse(Float64, a[3]), length(a) > 3 ? parse(Float64, a[4]) : 0.0) : a[1] == "compare" ? f_compare() : error("stepF: unknown $(a[1])")
