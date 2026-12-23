# Step I4 -- small box of step I1, three sources: (1) J from sources + receivers against J from linearised marches; (2) does the converged model depend on
# the matrix that only accelerates the iterations? (3) a stopping rule common to all operators. Nothing here runs in Marmousi.
include(joinpath(EF_DIR, "stages", "stepI_adjoint.jl")); include(joinpath(EF_DIR, "lib", "hessianSH.jl"))
struct Small; D; Φ; T; dAs; ir; fs; at; free; end
"kind :ref uses dA with the continuation X frozen at m = 0; exactdA(m) recomputes the full derivative."
function smallProblem(s, kind; q=s === :OPT5w ? 4 : 2, T=60.0, srcs=((22.0, 18.0), (50.0, 18.0), (36.0, 36.0)))
    S, φs, reg, G, B = smallCase(; T); D = lightDisc(efRecipe(N_EQ, s, N_Δ), S, 1.0; C=0.2); Φ = basisMatrix(B, D); K = size(Φ, 2); R = gridOf(D, reg); g0 = G(D)
    system(f; factor=false) = operatorSystem(D, 6.0, φs, R, [(μ=a.μ .* f, ρ=a.ρ) for a in g0], (μ=0.0, ρ=0.47, slow=0.1), s, kind, q; factor)
    at(m) = system(reshape(1 .+ Φ * m, D.g.nx, D.g.nz); factor=true); T0 = at(zeros(K)); sf = system
    if kind === :ref; sea = (x, z) -> z - 6 + 1e-13; ni(f, fac) = nitscheSim(D, φs, [(μ=a.μ .* f, ρ=a.ρ) for a in g0], s; opt=NOpt(; q), sea, factor=fac); X0 = ni(ones(D.g.nx, D.g.nz), true).sim.E
        sf = f -> (a = [X0' * M * X0 for M in ni(f, false).Mt]; (Ap=a[1], A0=a[2], Am=a[3])); end
    dAs = colourDerivatives(sf, B, D, Φ, zeros(K), T0.free); P = Small(D, Φ, T0, dAs, freeIndex(T0, [node(D, r) for r in S.rec]), [srcRHS(T0, gammaSource(D, S, p)) for p in srcs], at, T0.free)
    return P, m -> colourDerivatives(system, B, D, Φ, m, T0.free)
end
tracesOf(P, T) = [forwardStore(T, f, P.ir) for f in P.fs]
function misfitGrad(P, d, m, λ; dAs=P.dAs, grad=true)
    T = P.at(m); X = tracesOf(P, T); J = λ / 2 * dot(m, m) + sum(sum(abs2, x[1] - y) for (x, y) in zip(X, d)) / 2; grad || return J, m
    return J, λ .* m .+ sum(correlationGradient(dAs, x[2], adjointStore(T, x[1] - y, P.ir), length(m)) for (x, y) in zip(X, d))
end
directJ(P) = reduce(vcat, [(U = forwardStore(P.T, f, P.ir)[2]; reduce(hcat, [vec(linearised(P.T, P.dAs, U, (v = zeros(size(P.Φ, 2)); v[k] = 1.0; v), P.ir)) for k in axes(P.Φ, 2)])) for f in P.fs])
function fastJ(P, F, ts=1:P.T.nt)
    Us = [sourceField(P.T, f, P.ir, F) for f in P.fs]; Ls = [receiverField(P.T, i, F) for i in P.ir]; J = jacobianTime(jacobianHat(P.dAs, Us, Ls, F, size(P.Φ, 2)), F, ts)
    return J, length(P.ir), length(P.fs)                                         # rows (r, s, t)
end
"Preconditioned L-BFGS: H only sets the metric (first inverse Hessian), it is in neither the misfit nor the ridge. Stops on the common rule max|Φ H0⁻¹ g| < tol."
function invert(P, d, λ, H, H0; tol=1e-6, maxit=60, dAf=nothing, log=nothing, loose=false)
    C, C0 = cholesky(Symmetric(H + λ * I)), cholesky(Symmetric(H0 + λ * I)); m = zeros(size(P.Φ, 2)); S, Y = Vector{Float64}[], Vector{Float64}[]; f(x) = misfitGrad(P, d, x, λ; dAs=dAf === nothing ? P.dAs : dAf(x)); φ, g = f(m); it = 0
    while it < maxit
        e = maximum(abs, P.Φ * (C0 \ g)); log === nothing || push!(log, (m=copy(m), rule=e)); e < tol && break
        q = copy(g); al = zeros(length(S)); for i in length(S):-1:1; al[i] = dot(S[i], q) / dot(S[i], Y[i]); q .-= al[i] .* Y[i]; end
        p = C \ q; for i in eachindex(S); p .+= (al[i] - dot(Y[i], p) / dot(S[i], Y[i])) .* S[i]; end; a = 1.0
        φn, gn = f(m - p); while !(φn <= φ - 1e-4a * dot(g, p) + 1e-13φ || loose && norm(gn) <= 0.9norm(g)) && a > 1e-3; a /= 2; φn, gn = f(m - a * p); end   # loose: the frozen Nitsche derivative is not exactly the gradient of φ
        isfinite(φn) || (println("march blew up along the whole step: stop (μ too far from the true model)"); break)
        push!(S, -a .* p); push!(Y, gn - g); dot(S[end], Y[end]) <= 0 && (pop!(S); pop!(Y)); length(S) > 12 && (popfirst!(S); popfirst!(Y)); m -= a .* p; φ, g = φn, gn; it += 1
    end
    return m, it, maximum(abs, P.Φ * (C0 \ g)), φ
end
"(1) J of the four operators, saved."
function hessianTest()
    rows = NamedTuple[]; Hs = Dict{Any,Any}(); Ps = Dict{Any,Any}(); wr(n, R) = open(io -> (println(io, join(keys(R[1]), ",")); foreach(r -> println(io, join(values(r), ",")), R)), joinpath(I_OUT, n), "w")
    for c in ((:CONVcons, :none), (:CONVcons, :cond), (:OPT3w, :cond), (:OPT3w, :ref)); P, ex = smallProblem(c...); Ps[c] = (P, ex); nt = P.T.nt; dt = P.T.dt; J = directJ(P); H = J'J; nr, ns = length(P.ir), length(P.fs)
        perm = vec([r + (t - 1) * nr + (s - 1) * nr * nt for r in 1:nr, s in 1:ns, t in 1:nt]); J = J[perm, :]; Hs[c, :exact] = H
        for (n, F) in ((:all, exactFreqs(nt)), (:f3, bandFreqs(nt, dt, 0.3)), (:f25, bandFreqs(nt, dt, 0.25))); t = @elapsed Jf = fastJ(P, F)[1]; Hs[c, n] = Jf'Jf
            λ = 1e-3maximum(diag(H)); ev = eigvals(Symmetric(H + λ * I), Symmetric(Hs[c, n] + λ * I)); push!(rows, (; scheme=c[1], kind=c[2], version=n, frequencies=length(F.z), relative_error_J=norm(Jf - J) / norm(J), relative_error_JtJ=norm(Hs[c, n] - H) / norm(H), eig_min=ev[1], eig_max=ev[end], seconds=t)); println(rows[end]); flush(stdout); end
    end
    wr("hessian_J.csv", rows); jldsave(joinpath(EF_CACHE, "stepI_hessians.jld2"); Hs)
end
"(2) and (3) for one operator, with the J of hessianTest (one process per operator)."
function inversionTest(s, kind; maxit=60)
    c = (s, kind); Hs = JLD2.load(joinpath(EF_CACHE, "stepI_hessians.jld2"), "Hs"); H0 = Hs[(:OPT3w, :cond), :exact]; λ = 1e-3maximum(diag(H0)); f = joinpath(EF_CACHE, "stepI_small_data.jld2"); isfile(f) || jldsave(f; d=smallData(:OPT5w, :ref)); d = JLD2.load(f, "d")
    P, ex = smallProblem(c...); R = NamedTuple[]; log = []; ms, it0, e0, _ = invert(P, d, λ, get(Hs, (c, :exact), H0), H0; tol=kind === :ref ? 1e-7 : 1e-9, log, maxit=kind === :ref ? 15 : 2maxit, loose=kind === :ref)
    println("$c reference: $it0 iterations, rule $e0, bias rms $(100sqrt(mean(abs2, P.Φ * ms))) %, min $(100minimum(P.Φ * ms)) %, max $(100maximum(P.Φ * ms)) %"); flush(stdout)
    save_(n, m, it, e) = (push!(R, (; scheme=s, kind, matrix=n, iterations=it, rule=e, bias_rms_pct=100sqrt(mean(abs2, P.Φ * m)), max_difference_pct=100maximum(abs, P.Φ * (m - ms)), relative_difference=norm(P.Φ * (m - ms)) / norm(P.Φ * ms))); println(R[end]); flush(stdout))
    own = haskey(Hs, (c, :exact)) ? (("own J all frequencies", Hs[c, :exact]), ("own J up to 3 f0", Hs[c, :f3]), ("own J up to 2.5 f0", Hs[c, :f25])) : ()
    all_ = (own..., ("J of CONV image", Hs[(:CONVcons, :cond), :exact]), ("J of OPT3 cut cells", H0), ("diagonal of JtJ", Matrix(Diagonal(diag(H0))))); tests = kind === :ref ? (own[2], ("J of OPT3 cut cells", H0)) : all_
    for (n, H) in tests; m, it, e, _ = invert(P, d, λ, H, H0; maxit=kind === :ref ? 15 : maxit, loose=kind === :ref); save_(n, m, it, e); end
    kind === :ref && ((m, it, e, _) = invert(P, d, λ, Hs[c, :exact], H0; dAf=ex, maxit=6, tol=1e-5); save_("full derivative of X", m, it, e))
    t = "_$(s)_$(kind).csv"; w(n, X) = open(io -> (println(io, join(keys(X[1]), ",")); foreach(r -> println(io, join(values(r), ",")), X)), joinpath(I_OUT, n * t), "w")
    w("hessian_choice", R); w("stopping_rule", [(; iteration=i - 1, rule=l.rule, true_error=maximum(abs, P.Φ * (l.m - ms))) for (i, l) in enumerate(log)])
end
"Traces of the true model for the three sources."
function smallData(s, kind; q=4, T=60.0, srcs=((22.0, 18.0), (50.0, 18.0), (36.0, 36.0)))
    S, φs, reg, G, _ = smallCase(; T); D = lightDisc(efRecipe(N_EQ, s, N_Δ), S, 1.0; C=0.2); X = operatorSystem(D, 6.0, φs, gridOf(D, reg), G(D), (μ=0.0, ρ=0.47, slow=0.1), s, kind, q; factor=true); ir = freeIndex(X, [node(D, r) for r in S.rec])
    return [forwardStore(X, srcRHS(X, gammaSource(D, S, p)), ir)[1] for p in srcs]
end
"CONV with Vs = 0: does a long run with the matrix of another operator reach the model found with its own matrix? Reference: 120 iterations with its own J."
function vsZeroLong(name; maxit=120)
    c = (:CONVcons, :none); Hs = JLD2.load(joinpath(EF_CACHE, "stepI_hessians.jld2"), "Hs"); H0 = Hs[(:OPT3w, :cond), :exact]; λ = 1e-3maximum(diag(H0)); d = JLD2.load(joinpath(EF_CACHE, "stepI_small_data.jld2"), "d"); P, _ = smallProblem(c...)
    ms, _, e0, φ0 = invert(P, d, λ, Hs[c, :exact], H0; tol=1e-6, maxit=name == "own" ? 1 : 120); m, it, e, φ = invert(P, d, λ, name == "own" ? Hs[c, :f3] : Hs[(Symbol(name), :cond), :exact], H0; tol=1e-6, maxit)
    println("long $name: $it iterations, rule $e (reference $e0), objective $φ (reference $φ0), bias rms $(100sqrt(mean(abs2, P.Φ * m))) % (reference $(100sqrt(mean(abs2, P.Φ * ms))) %), relative difference $(norm(P.Φ * (m - ms)) / norm(P.Φ * ms))")
end
