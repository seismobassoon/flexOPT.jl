# Step J -- SH FWI in the simplified Marmousi-2 (h = 12.5 m), one operator per run, data of OPT5 + Nitsche at 6.25 m (go-ahead of N. Fuji, 23/12/2026: the
# four operators with a sea-floor condition, no Vs = 0). Unknowns: μ = μ_true (1 + Φ m), cubic B-splines every 150 m; ρ, interfaces and sea floor known.
# Every command saves its state and stops before 30 min; run it again to go on.
include(joinpath(EF_DIR, "stages", "stepI_hessian.jl"))
const J_OUT = mkpath(joinpath(EF_OUT, "stepJ")); const J_C = mkpath(joinpath(EF_CACHE, "stepJ")); const J_T0 = time(); const J_BUDGET = 60 * parse(Float64, get(ENV, "EF_MINUTES", "26"))
const J_SRC = [[(x, 72.0) for x in (36.0, 92.0, 148.0, 204.0)]; [(x, 168.0) for x in (36.0, 92.0, 148.0, 204.0)]]      # depths 1300 and 2500 m
const J_REC = [[(20.0 + 10i, 8.0) for i in 0:20]; [(20.0 + 10i, 176.0) for i in 0:20]]                                 # depths 500 and 2600 m, every 125 m
const J_S = Setup(M_LX / M_D, M_LZ / M_D, 0.1, 15.0, 140.0, J_SRC, J_REC); const J_W = [hypot((r .- p)...) >= 25 for r in J_REC, p in J_SRC]   # traces closer than 312 m to the source not used
const J_OPS = ((:CONVcons, :cond), (:OPT3w, :ref), (:OPT3w, :cond), (:OPT5w, :cond)); const J_TOL = 1e-5; const J_RIDGE = 1e-3
jname(c) = "$(c[1])_$(c[2])"; elapsed() = time() - J_T0; spare(t) = elapsed() + t < J_BUDGET; jf(x) = joinpath(J_C, x * ".jld2"); say(x) = (println(x); flush(stdout))
function saveAs(f; kw...); t = f * ".tmp"; for k in 1:5; try; jldopen(t, "w") do io; for (a, b) in kw; io[string(a)] = b; end; end; mv(t, f; force=true); return; catch e; k == 5 && rethrow(); sleep(3); end; end; end
jDisc(s, h=1.0) = lightDisc(efRecipe(N_EQ, s, N_Δ), J_S, h; C=M_DT)
ownF(T) = CutSim(T.Ap, T.A0, T.Am, copy(T.F), T.E, T.mask, T.free, T.nt, T.dt, T.check, T.ncut)          # one work space per thread
"f(i) for all i on the threads, at most nthreads at a time."
function onThreads(f, I); out = Vector{Any}(undef, length(I)); ch = Channel{Int}(length(I)); foreach(k -> put!(ch, k), eachindex(I)); close(ch); @sync for _ in 1:Threads.nthreads(); Threads.@spawn for k in ch; out[k] = f(I[k]); end; end; return out; end
function marchTraces(T, f!, ir)
    n = length(T.free); um, u, b, up = zeros(n), zeros(n), zeros(n), zeros(n); tr = zeros(length(ir), T.nt)
    for it in 2:T.nt-1; mul!(b, T.A0, u, -1.0, 0.0); mul!(b, T.Am, um, -1.0, 1.0); f!(b, it); ldiv!(up, T.F, b); um, u, up = u, up, um; tr[:, it+1] .= u[ir]; end
    return tr
end
jrec(D, T) = freeIndex(T, [node(D, r) for r in J_REC]); jsrc(D, T, i) = srcRHS(T, gammaSource(D, J_S, J_SRC[i]))
function jData()
    todo = [i for i in eachindex(J_SRC) if !isfile(jf("data_$i"))]; isempty(todo) && return say("data done"); D = jDisc(:OPT5w, 0.5); T = mSystem(simplifiedModel(), D, :OPT5w, :ref, 4); say("data: assembled, $(round(elapsed())) s, $(length(T.free)) unknowns, $(D.nt) steps"); ir = jrec(D, T)
    onThreads(i -> (T1 = ownF(T); u = marchTraces(T1, jsrc(D, T1, i), ir); saveAs(jf("data_$i"); d=u[:, 1:2:end]); say("data source $i, $(round(elapsed())) s")), todo)
end
jd() = [JLD2.load(jf("data_$i"), "d") for i in eachindex(J_SRC)]
struct JProb; D; Φ; B; T; dAs; ir; at; end
"dA: exact for the operators affine in μ; Nitsche: continuation X frozen at the true model."
function jProblem(s, kind; q=s === :OPT5w ? 4 : 2, needdA=true)
    M = simplifiedModel(); D = jDisc(s); B = Basis(J_S, 12.0); Φ = basisMatrix(B, D); pt(f) = gridOf(D, f); G = [(v = pt((x, z) -> vsAt(M, r, x, z)); ρ = pt((x, z) -> ρAt(M, r, x, z)); (μ=ρ .* v .^ 2, ρ=ρ)) for r in 1:length(M.z)+1]; R = pt((x, z) -> regionAt(M, x, z)); φs = levels(M)
    system(f; factor=false) = operatorSystem(D, seaZ(), φs, R, [(μ=a.μ .* f, ρ=a.ρ) for a in G], (μ=0.0, ρ=1010 / M.ρ0, slow=0.1), s, kind, q; factor); at(m) = system(reshape(1 .+ Φ * m, D.g.nx, D.g.nz); factor=true); T0 = at(zeros(size(Φ, 2))); dAs = nothing
    if needdA; fd = jf("dA_" * jname((s, kind)))
        if isfile(fd); dAs = JLD2.load(fd, "dAs"); else; sf = system
            if kind === :ref; sea = (x, z) -> z - seaZ() + 1e-13; ni(f) = nitscheSim(D, φs, [(μ=a.μ .* f, ρ=a.ρ) for a in G], s; opt=NOpt(; q), sea, factor=false); X0 = T0.E; sf = f -> (a = [X0' * A * X0 for A in ni(f).Mt]; (Ap=a[1], A0=a[2], Am=a[3])); end
            dAs = [(map(dropzeros!, t), own) for (t, own) in colourDerivatives(sf, B, D, Φ, zeros(size(Φ, 2)), T0.free)]; saveAs(fd; dAs); say("$(jname((s, kind))): dA, $(round(elapsed())) s"); end; end
    return JProb(D, Φ, B, T0, dAs, jrec(D, T0), at)
end
"λ is not stored: the products λ_i(n) u_j(n+s) are summed by blocks of steps while the adjoint march goes back."
function adjointCorrelate!(Cs, T, r, ir, U; block=48)
    n = length(T.free); Ft = transpose(T.F); b, l1, l2 = zeros(n), zeros(n), zeros(n); L = zeros(n, block); ns = Int[]
    flush_() = (for (C, s) in zip(Cs, (1, 0, -1)); rv, nz = C.rowval, C.nzval; for j in 1:n, (c, k) in enumerate(ns); @inbounds u = U[j, k+s]; @inbounds @simd for p in nzrange(C, j); nz[p] += u * L[rv[p], c]; end; end; end; empty!(ns))
    for k in T.nt:-1:3
        mul!(b, transpose(T.A0), l1, -1.0, 0.0); mul!(b, transpose(T.Am), l2, -1.0, 1.0); for (j, i) in enumerate(ir); b[i] -= r[j, k]; end
        l = Ft \ b; l2, l1 = l1, l; push!(ns, k - 1); L[:, length(ns)] .= l; length(ns) == block && flush_()
    end
    flush_()
end
contract(dAs, Cs, K) = (g = zeros(K); for (A3, own) in dAs, t in 1:3; A, C = A3[t], Cs[t]; for j in axes(A, 2); q = first(nzrange(C, j)); for p in nzrange(A, j); i = A.rowval[p]; while C.rowval[q] < i; q += 1; end; own[i] > 0 && (g[own[i]] += A.nzval[p] * C.nzval[q]); end; end; end; g)
"J'R for residuals R[source] (already masked), with stored forward fields made on the fly; res(i, traces) gives the residual. Returns the gradient, ½Σr² and the traces."
function jGradient(P::JProb, T, res)
    pat = [patternOf(P.dAs, t) for t in 1:3]; ch = Channel{Any}(64); nw = 0
    out = onThreads(function (i); T1 = ownF(T); tr, U = forwardStore(T1, jsrc(P.D, T1, i), P.ir); all(isfinite, tr) || return (nothing, Inf, tr); r = res(i, tr); C = copy.(pat); adjointCorrelate!(C, T1, r, P.ir, U); (contract(P.dAs, C, size(P.Φ, 2)), sum(abs2, r) / 2, tr); end, eachindex(J_SRC))
    any(o -> o[1] === nothing, out) && return fill(Inf, size(P.Φ, 2)), Inf, [o[3] for o in out]; return sum(o[1] for o in out), sum(o[2] for o in out), [o[3] for o in out]
end
"Traces at the true model against the data, per receiver row."
function jCheck()
    d = jd(); rows = NamedTuple[]
    for c in ((:OPT5w, :ref), J_OPS...); f = jf("true_" * jname(c)); isfile(f) || (P = jProblem(c...; needdA=false); saveAs(f; u=onThreads(i -> (T1 = ownF(P.T); marchTraces(T1, jsrc(P.D, T1, i), P.ir)), eachindex(J_SRC))))
        u = JLD2.load(f, "u"); e(I, S) = sqrt(sum(sum(abs2, (J_W[I, i] .* (u[i]-d[i])[I, :])) for i in S) / sum(sum(abs2, J_W[I, i] .* d[i][I, :]) for i in S))
        push!(rows, (; scheme=c[1], kind=c[2], all=e(1:42, 1:8), rec500=e(1:21, 1:8), rec2600=e(22:42, 1:8), src1300_rec500=e(1:21, 1:4), src1300_rec2600=e(22:42, 1:4), src2500_rec500=e(1:21, 5:8), src2500_rec2600=e(22:42, 5:8))); say("true model: $(rows[end]), $(round(elapsed())) s"); end
    open(io -> (println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows)), joinpath(J_OUT, "true_model_traces.csv"), "w")
end
"JᵀJ at the true model from 8 + 42 marches, up to 3 f0, time samples every 8 steps."
function jHessian(s, kind)
    f = jf("H_" * jname((s, kind))); isfile(f) && return say("H $s $kind done"); P = jProblem(s, kind); F = bandFreqs(P.T.nt, P.T.dt, 0.3); say("H: $(length(F.z)) frequencies, $(round(elapsed())) s")
    Us = onThreads(i -> (T1 = ownF(P.T); sourceField(T1, jsrc(P.D, T1, i), P.ir, F)), eachindex(J_SRC)); say("H: sources, $(round(elapsed())) s"); Ls = onThreads(i -> receiverField(ownF(P.T), i, F), P.ir); say("H: receivers, $(round(elapsed())) s")
    Jh = jacobianHat(P.dAs, Us, Ls, F, size(P.Φ, 2)); Jh .*= reshape(J_W, 42, 8, 1, 1); say("H: contraction, $(round(elapsed())) s"); J = jacobianTime(Jh, F, 1:8:P.T.nt); H = 8 .* (J'J); saveAs(f; H); say("H $s $kind saved: max diag $(maximum(diag(H))), $(round(elapsed())) s, peak memory $(round(Sys.maxrss() / 1e9; digits=1)) GB")
end
"Resumable preconditioned L-BFGS of stepI_hessian.invert; H0 (OPT3, sea-floor condition) preconditions and measures the stop for every operator."
function jInvert(s, kind; maxit=100)
    c = jname((s, kind)); f = jf("fwi_" * c); H0 = JLD2.load(jf("H_OPT3w_cond"), "H"); λ = J_RIDGE * maximum(diag(H0)); C0 = cholesky(Symmetric(H0 + λ * I)); d = jd(); loose = kind === :ref; st = isfile(f) ? JLD2.load(f) : nothing; st !== nothing && st["done"] && return say("fwi $c done")
    P = jProblem(s, kind); say("fwi $c: problem ready, $(round(elapsed())) s"); nd = sqrt(sum(sum(abs2, J_W[:, i] .* d[i]) for i in eachindex(d))); res(i, u) = J_W[:, i] .* (u .- d[i]); tl = 0.0
    function ev(x); local gx, φx, t; t = time(); gx, φx, _ = jGradient(P, all(iszero, x) ? P.T : P.at(x), res); tl = time() - t; return φx + λ / 2 * dot(x, x), gx .+ λ .* x, sqrt(2φx) / nd; end
    if st === nothing; m = zeros(size(P.Φ, 2)); φ, g, r = ev(m); S, Y = Vector{Float64}[], Vector{Float64}[]; log = [(it=0, rule=maximum(abs, P.Φ * (C0 \ g)), residual=r, step=0.0, max_dmu=0.0)]; g0 = copy(g)
    else; m, φ, g, S, Y, log, g0 = (st[k] for k in ("m", "φ", "g", "S", "Y", "log", "g0")); end
    say("fwi $c it $(log[end].it) rule $(log[end].rule) residual $(log[end].residual), gradient $(round(tl)) s, $(round(elapsed())) s")
    keep(done) = saveAs(f; m, φ, g, S, Y, log, g0, λ, done, rss=Sys.maxrss() / 1e9); keep(log[end].rule < J_TOL)
    while log[end].rule >= J_TOL && log[end].it < maxit && spare(2.5max(tl, 20.0))
        q = copy(g); al = zeros(length(S)); for i in length(S):-1:1; al[i] = dot(S[i], q) / dot(S[i], Y[i]); q .-= al[i] .* Y[i]; end
        p = C0 \ q; for i in eachindex(S); p .+= (al[i] - dot(Y[i], p) / dot(S[i], Y[i])) .* S[i]; end; a = min(1.0, 0.5 / maximum(abs, P.Φ * p))      # never more than 50 % of μ in one step
        φn, gn, r = ev(m - a * p); while !(φn <= φ - 1e-4a * dot(g, p) + 1e-13φ || loose && norm(gn) <= 0.9norm(g)) && a > 1e-3; a /= 2; φn, gn, r = ev(m - a * p); end
        isfinite(φn) || (say("fwi $c: march blew up along the whole step, STOP"); break)
        push!(S, -a .* p); push!(Y, gn - g); dot(S[end], Y[end]) <= 0 && (pop!(S); pop!(Y)); length(S) > 12 && (popfirst!(S); popfirst!(Y)); m = m - a .* p; φ, g = φn, gn
        push!(log, (it=log[end].it + 1, rule=maximum(abs, P.Φ * (C0 \ g)), residual=r, step=a, max_dmu=maximum(abs, P.Φ * m))); keep(log[end].rule < J_TOL)
        say(@sprintf("fwi %s it %d rule %.2e residual %.5f step %.3g max|dmu/mu| %.3f, %.0f s per gradient, %.0f s, %.1f GB", c, log[end].it, log[end].rule, r, a, log[end].max_dmu, tl, elapsed(), Sys.maxrss() / 1e9))
    end
    say("fwi $c slice end: rule $(log[end].rule), done $(log[end].rule < J_TOL)")
end
"Quick check on the real problem: dot(g, v) against a finite difference of the misfit (two marches of all the sources)."
function jGradCheck(s, kind; e=2e-4)
    P = jProblem(s, kind); d = jd(); v = randn(MersenneTwister(3), size(P.Φ, 2)); v ./= maximum(abs, P.Φ * v); g, φ, _ = jGradient(P, P.T, (i, u) -> J_W[:, i] .* (u .- d[i])); J(m) = (T = P.at(m); sum(onThreads(i -> (T1 = ownF(T); sum(abs2, J_W[:, i] .* (marchTraces(T1, jsrc(P.D, T1, i), P.ir) .- d[i])) / 2), eachindex(J_SRC))))
    say("gradient check $s $kind: relative difference $(abs((J(e * v) - J(-e * v)) / 2e / dot(g, v) - 1)), $(round(elapsed())) s")
end
include(joinpath(EF_DIR, "stages", "stepJ_report.jl"))
include(joinpath(EF_DIR, "stages", "stepJ_figures.jl"))
runStepJ(a) = a[1] == "figures" ? jFigures() : a[1] == "predict" ? jPredict(Symbol.(split(a[2], ":"))..., Symbol.(a[3:end])...) : a[1] == "data" ? jData() : a[1] == "check" ? jCheck() : a[1] == "hessian" ? jHessian(Symbol.(split(a[2], ":"))...) : a[1] == "gradcheck" ? jGradCheck(Symbol.(split(a[2], ":"))...) : a[1] == "fwi" ? jInvert(Symbol.(split(a[2], ":"))...) : jReport()
