# Step K -- why does e from Ã e = Aũ - Γf fail at a sharp interface or at the sea floor? Small box only.
#   exact:       A e = r,  r = Aũ - Γf   (e = ũ - u_A to rounding)          replacement:  Ã ẽ = S r,  S = change of row scale (test function) from A to Ã
# R = |ẽ - e| / |e| on the traces. Ã and A share the volume scheme when Ã = OPT3 without Nitsche and A = OPT3 + Nitsche: only the interface differs.
include(joinpath(EF_DIR, "stages", "stepJ_fwi.jl")); using LinearAlgebra
const K_OUT = mkpath(joinpath(EF_OUT, "stepK"))
Base.@kwdef struct KCase; z0::Float64 = 26.37; tilt::Float64 = 0.0; μ2::Float64 = 3.2; ρ2::Float64 = 1.0; iface::Bool = true; sea::Bool = false; zs::Float64 = 6.0; w::Float64 = 0.0; T::Float64 = 60.0; end
kSetup(c) = Setup(72.0, 54.0, 0.1, 15.0, c.T, [(36.0, 18.0)], [[(12.0 + 8i, 10.0) for i in 0:6]; [(12.0 + 8i, 46.0) for i in 0:6]])
kDisc(c, s, h) = lightDisc(efRecipe(N_EQ, s, N_Δ), kSetup(c), h; C=0.2)
kφ(c) = (x, z) -> cosd(c.tilt) * (z - c.z0) - sind(c.tilt) * (x - 36)
"kind :plain (one operator, μ sampled at the nodes), :nitsche; the sea floor adds the stress image (CONV) or the cut cells (OPT). w > 0: interface smoothed (erf, w in units of 12.5 m = 1)."
function kSim(D, c, s, kind; opt=NOpt())
    φ = kφ(c); g(a, b) = gridOf(D, (x, z) -> !c.iface ? a : c.w == 0 ? (φ(x, z) > 0 ? b : a) : a + (b - a) * (1 + tanh(φ(x, z) / c.w)) / 2); ext(a) = gridOf(D, (x, z) -> a); μ, ρ = g(1.0, c.μ2), g(1.0, c.ρ2); sea = c.sea ? ((x, z) -> z - c.zs + 1e-13) : nothing
    kind === :nitsche && return nitscheSim(D, Function[φ], [(μ=ext(1.0), ρ=ext(1.0)), (μ=ext(c.μ2), ρ=ext(c.ρ2))], s; opt, sea).sim
    if c.sea; s === :CONVcons || return freeSim(D, (x, z) -> -sea(x, z), μ, ρ, s); wet = gridOf(D, (x, z) -> z < c.zs - 1e-9 ? 0.0 : 1.0); B = imageFD(D, μ .* wet, ρ, c.zs); else; B = s === :CONVcons ? consFD(D, μ, ρ) : recipeFD(D, μ, ρ); end
    ed = Set(edgeRows(D.g, 1)); fr = [k for k in 1:D.n if !(k in ed)]; a = [m[fr, fr] for m in B]; return CutSim(a[1], a[2], a[3], lu(a[1]), nothing, ones(D.n), fr, D.nt, D.dt, 0.0, 0)
end
kRec(D, T, S) = freeIndex(T, [node(D, r) for r in S.rec]); rel(a, b) = norm(a - b) / norm(b)
"Fields ũ (Ã), residual r of A, true e; positions of the unknowns of A in those of Ã."
function kFields(c, Dt, Tt, DA, TA)
    S = kSetup(c); ut, U = forwardStore(Tt, srcRHS(Tt, gammaSource(Dt, S, S.src[1])), kRec(Dt, Tt, S)); uA = marchTraces(TA, srcRHS(TA, gammaSource(DA, S, S.src[1])), kRec(DA, TA, S)); pos = Dict(k => i for (i, k) in enumerate(Tt.free)); at = [pos[k] for k in TA.free]; V = U[at, :]
    r = zeros(size(V)); fA! = srcRHS(TA, gammaSource(DA, S, S.src[1])); b, y = zeros(length(at)), zeros(length(at)); for n in 2:TA.nt-1; fill!(b, 0.0); fA!(b, n); mul!(y, TA.Ap, view(V, :, n + 1)); mul!(y, TA.A0, view(V, :, n), 1.0, 1.0); mul!(y, TA.Am, view(V, :, n - 1), 1.0, 1.0); r[:, n] .= y .- b; end
    return (; ut, uA, e=ut - uA, r, at, S)
end
kSolve(T, D, S, r, at=1:length(T.free)) = marchTraces(T, (b, n) -> (for (k, i) in enumerate(at); b[i] += r[k, n]; end), kRec(D, T, S))
massRatio(Tt, TA, at) = (Tt.Ap*ones(size(Tt.Ap, 2)))[at] ./ (TA.Ap * ones(size(TA.Ap, 2)))
"Share of |r|² (per unit mass) within d cells of the interface / sea floor."
function kWhere(c, D, TA, r, hs=(1.5, 3.0)); m = TA.Ap * ones(size(TA.Ap, 2)); e = vec(sum(abs2, r ./ m; dims=2)); dist = [(x = D.h * ((k - 1) % D.g.nx); z = D.h * ((k - 1) ÷ D.g.nx); (c.iface ? abs(kφ(c)(x, z)) : Inf, c.sea ? abs(z - c.zs) : Inf)) for k in TA.free]; return [sum(e[[min(q...) <= t * D.h for q in dist]]) / sum(e) for t in hs]; end
function kRun(name, c, (st, kt), (sa, ka), h; opt=nothing, full=false)
    opt === nothing && (opt = NOpt(; q=sa === :OPT5w ? 4 : 2))
    Dt, DA = kDisc(c, st, h), kDisc(c, sa, h); Tt, TA = kSim(Dt, c, st, kt), kSim(DA, c, sa, ka; opt); F = kFields(c, Dt, Tt, DA, TA); sc = massRatio(Tt, TA, F.at); R(x) = rel(x, F.e)
    q = (; test=name, tilde="$st $kt", A="$sa $ka", h, tilt=c.tilt, mu2=c.μ2, w=c.w, frac=mod(c.z0 / h, 1), γ=opt.γ, terms=opt.terms, e_rel=norm(F.e) / norm(F.uA), exact=R(kSolve(TA, DA, F.S, F.r)), raw=R(kSolve(Tt, Dt, F.S, F.r, F.at)), row_mass=R(kSolve(Tt, Dt, F.S, sc .* F.r, F.at)),
        full_mass=full ? R(kSolve(Tt, Dt, F.S, (x = zeros(length(Tt.free), TA.nt); x[F.at, :] = TA.F \ F.r; Tt.Ap * x))) : NaN, scale_min=minimum(sc), scale_max=maximum(sc), near15=kWhere(c, DA, TA, F.r)[1], near3=kWhere(c, DA, TA, F.r)[2])
    say("K " * join(["$k=$(v isa Float64 ? round(v; sigdigits=3) : v)" for (k, v) in pairs(q)], " ") * " | $(round(elapsed())) s"); return q
end
kSave(n, R) = open(io -> (println(io, join(keys(R[1]), ",")); foreach(r -> println(io, join(values(r), ",")), R)), joinpath(K_OUT, n * ".csv"), "w")
const PN = ((:OPT3w, :plain), (:OPT3w, :nitsche)); const CN = ((:CONVcons, :plain), (:OPT3w, :nitsche)); const CP = ((:CONVcons, :plain), (:OPT3w, :plain))
function kTest(w)
    I = KCase(); R = w == "cases" ? [kRun("no boundary", KCase(iface=false), CP..., 1.0; full=true), kRun("sea floor", KCase(iface=false, sea=true), CP..., 1.0; full=true), kRun("sea floor", KCase(iface=false, sea=true), CP..., 0.5; full=true), kRun("interface", I, PN..., 1.0; full=true), kRun("interface", KCase(tilt=4.0), PN..., 1.0; full=true), kRun("interface", I, CN..., 1.0; full=true), kRun("both", KCase(sea=true, tilt=4.0), CN..., 1.0; full=true)] :
        w == "contrast" ? [kRun("contrast", KCase(μ2=m), PN..., 1.0) for m in (1.05, 1.2, 1.5, 2.0, 3.2, 6.0, 1 / 3.2)] :
        w == "smooth" ? vcat([kRun("smooth", KCase(w=x), CP..., 1.0) for x in (0.0, 1.0, 2.0, 4.0)], [kRun("smooth", KCase(w=x), CP..., 0.5) for x in (0.0, 1.0, 2.0, 4.0)]) :
        w == "options" ? vcat([kRun("penalty", I, PN..., 1.0; opt=NOpt(γ=g)) for g in (0.0, 10.0, 100.0)], [kRun("no jump terms", I, PN..., 1.0; opt=NOpt(terms=false))], [kRun("position", KCase(z0=26 + f), PN..., 1.0) for f in (0.05, 0.25, 0.5, 0.75, 0.95)]) :
        w == "h" ? vcat([kRun("h", KCase(z0=26.5), PN..., x) for x in (1.0, 1 / 3, 0.2)], [kRun("h", KCase(z0=26.5), CN..., x) for x in (1.0, 1 / 3, 0.2)]) :
        w == "pairs" ? [kRun("lower order Nitsche", KCase(tilt=t), (:OPT3w, :nitsche), (:OPT5w, :nitsche), x) for t in (0.0, 4.0), x in (1.0, 0.5)] |> vec : error(w)
    kSave(w, R)
end
"Solver with the rows of A within b cells of the interface / sea floor and those of Ã elsewhere."
function kHybrid(c, D, Tt, TA, at, b)
    near = [(x = D.h * ((k - 1) % D.g.nx); z = D.h * ((k - 1) ÷ D.g.nx); min(c.iface ? abs(kφ(c)(x, z)) : Inf, c.sea ? abs(z - c.zs) : Inf) <= b * D.h) for k in TA.free]; W = Diagonal(Float64.(near)); a = [W * getfield(TA, s) + (I - W) * getfield(Tt, s)[at, at] for s in (:Ap, :A0, :Am)]; return CutSim(a[1], a[2], a[3], lu(a[1]), nothing, ones(0), TA.free, TA.nt, TA.dt, 0.0, 0), near
end
fieldOf(T, D, S, r, at) = forwardStore(T, (b, n) -> (for (k, i) in enumerate(at); b[i] += r[k, n]; end), kRec(D, T, S))
applyA(TA, V) = (o = zeros(size(V)); for n in 2:TA.nt-1; o[:, n] .= TA.Ap * V[:, n+1] .+ TA.A0 * V[:, n] .+ TA.Am * V[:, n-1]; end; o)
function kFix(name, c, (st, kt), (sa, ka), h)
    Dt, DA = kDisc(c, st, h), kDisc(c, sa, h); Tt, TA = kSim(Dt, c, st, kt), kSim(DA, c, sa, ka; opt=NOpt(; q=sa === :OPT5w ? 4 : 2)); F = kFields(c, Dt, Tt, DA, TA); sc = massRatio(Tt, TA, F.at); S = F.S; R(x) = rel(x, F.e); out = NamedTuple[]
    add(v, x, t) = (g = maximum(abs, x) < 1e3 ? R(x) : NaN; push!(out, (; test=name, tilde="$st $kt", A="$sa $ka", h, tilt=c.tilt, variant=v, error=g, seconds=t)); say("F $name $st $kt / $sa $ka h $h tilt $(c.tilt) | $v: $(round(g; sigdigits=3)), $(round(t; digits=2)) s"))
    kSolve(TA, DA, S, F.r); t = @elapsed x = kSolve(TA, DA, S, F.r); add("A e (exact)", x, t); kSolve(Tt, Dt, S, sc .* F.r, F.at); t = @elapsed x = kSolve(Tt, Dt, S, sc .* F.r, F.at); add("row mass", x, t)
    pos = Dict(k => i for (i, k) in enumerate(TA.free)); nx = DA.g.nx; r2 = zeros(size(F.r)); for (i, k) in enumerate(TA.free), (d, w) in ((-nx, 0.25), (0, 0.5), (nx, 0.25)); j = get(pos, k + d, i); r2[j, :] .+= w .* F.r[i, :]; end; add("residual smoothed 1-2-1 in depth", kSolve(Tt, Dt, S, sc .* r2, F.at), NaN)
    # defect correction ẽ ← ẽ + Ã⁻¹ S (r - A ẽ)
    E = fieldOf(Tt, Dt, S, sc .* F.r, F.at)[2][F.at, :]; ir = kRec(DA, TA, S); for k in 1:3; d = F.r .- applyA(TA, E); E = E .+ fieldOf(Tt, Dt, S, sc .* d, F.at)[2][F.at, :]; add("defect correction $k", E[ir, :], NaN); end
    for b in (1.5, 3.0, 6.0); H, near = kHybrid(c, DA, Tt, TA, F.at, b); w = ifelse.(near, 1.0, sc); kSolve(H, DA, S, w .* F.r); t = @elapsed x = kSolve(H, DA, S, w .* F.r); add("rows of A within $b cells", x, t); end
    return out
end
kFixes(w) = kSave("fix_" * w, w == "opt3" ? vcat(kFix("interface", KCase(), PN..., 1.0), kFix("interface", KCase(tilt=4.0), PN..., 1.0), kFix("interface", KCase(tilt=4.0), PN..., 0.5)) : w == "conv" ? vcat(kFix("interface", KCase(tilt=4.0), CN..., 1.0), kFix("interface", KCase(tilt=4.0), CN..., 0.5), kFix("no boundary", KCase(iface=false), CP..., 1.0), kFix("no boundary", KCase(iface=false), CP..., 0.5)) : kFix("lower order", KCase(tilt=4.0), (:OPT3w, :nitsche), (:OPT5w, :nitsche), 1.0))
"ẽ - e at a receiver = Σ (S λ̃ - λ)·r with λ̃, λ the adjoint fields of Ã, A (impulse at that receiver): how different are they next to the interface, and does the difference decrease with h?"
function kKernel()
    out = NamedTuple[]; for x in (1.0, 1 / 3, 0.2), s in (:OPT3w, :CONVcons); c = KCase(z0=26.5); S = kSetup(c); Dt, DA = kDisc(c, s, x), kDisc(c, :OPT3w, x); Tt, TA = kSim(Dt, c, s, :plain), kSim(DA, c, :OPT3w, :nitsche); F = kFields(c, Dt, Tt, DA, TA); sc = massRatio(Tt, TA, F.at); i = 4
        sy(T) = norm(T.A0 - T.A0') / norm(T.A0); ad(T, D) = (ir = kRec(D, T, S); w = exp.(-((1:T.nt) .* D.dt .- 0.8c.T) .^ 2 ./ 8)'; adjointStore(T, w .* 1.0, ir[i:i])); q = findall(k -> abs((k - 1) % DA.g.nx * x - 36) < 1e-6 && abs((k - 1) ÷ DA.g.nx * x - 26.5) <= 12, TA.free)
        a = ad(TA, DA)[q, :]; b = (sc .* ad(Tt, Dt)[F.at, :])[q, :]; z = [(TA.free[k] - 1) ÷ DA.g.nx * x for k in q]; sel(lo, hi) = findall(t -> lo <= abs(t - 26.5) / x <= hi, z); d(k) = norm(a[k, :] - b[k, :]) / norm(a[k, :]); m = maximum(abs, a); jump(v) = maximum(abs, v[findlast(<(26.5), z)+1, :] - v[findlast(<(26.5), z), :]) / m
        push!(out, (; tilde=s, h=x, asym_tilde=sy(Tt), asym_A=sy(TA), kernel_near=d(sel(0, 1.6)), kernel_far=d(sel(6, 12 / x)), jump_tilde=jump(b), jump_A=jump(a), monopole=norm(sum(F.r[q, :]; dims=1)) / sum(norm(F.r[k, :]) for k in q), r_sum=x^2 * sum(norm(F.r[k, :]) for k in q))); say("N " * string(out[end])); end
    kSave("kernel", out)
end
"""
Residual with node-by-node rows: the regional rows of Nitsche-OPT are summed for each node, P'MX with P = [I; I] (test function continuous across the interface),
instead of the reduced rows X'MX (test functions spread over the neighbours by the continuation). Used ONLY to evaluate the residual, never to march.
"""
function kLocal()
    out = NamedTuple[]; for (t, z, x) in ((0.0, 26.5, 1.0), (4.0, 26.37, 1.0), (4.0, 26.37, 0.5), (0.0, 26.5, 1 / 3)), s in (:OPT3w, :CONVcons); c = KCase(z0=z, tilt=t); S = kSetup(c); Dt, DA = kDisc(c, s, x), kDisc(c, :OPT3w, x); ext(a) = gridOf(DA, (x, z) -> a)
        N = nitscheSim(DA, Function[kφ(c)], [(μ=ext(1.0), ρ=ext(1.0)), (μ=ext(c.μ2), ρ=ext(c.ρ2))], :OPT3w; opt=NOpt()); Tt, TA = kSim(Dt, c, s, :plain), N.sim; F = kFields(c, Dt, Tt, DA, TA); sc = massRatio(Tt, TA, F.at); n = length(TA.free)
        P = vcat(sparse(1.0I, DA.n, DA.n), sparse(1.0I, DA.n, DA.n))[:, TA.free]; TL = CutSim((P' * M * TA.E for M in N.Mt)..., TA.F, nothing, ones(0), TA.free, TA.nt, TA.dt, 0.0, 0); FL = kFields(c, Dt, Tt, DA, CutSim(TL.Ap, TL.A0, TL.Am, TA.F, nothing, ones(0), TA.free, TA.nt, TA.dt, 0.0, 0)); sl = massRatio(Tt, TL, F.at)
        R(r, w) = rel(kSolve(Tt, Dt, S, w .* r, F.at), F.e); d(r, w) = norm(kSolve(Tt, Dt, S, w .* r, F.at) - F.e) / norm(F.uA); push!(out, (; tilde=s, tilt=t, h=x, e_rel=norm(F.e) / norm(F.uA), reduced_rows=R(F.r, sc), nodal_rows=R(FL.r, sl), nodal_rows_raw=R(FL.r, one.(sl)), abs_reduced=d(F.r, sc), abs_nodal=d(FL.r, sl), scale=extrema(sl)[1])); say("L " * string(out[end])); end
    kSave("nodal_rows", out)
end
"Two controls: (i) are the nodal rows consistent, i.e. is Ã⁻¹(P'MX u_A - Γf) small? (ii) A = 3-point conservative scheme with the exact effective μ of the interface cell (harmonic mean, interface half-way): no continuation, rows on 3 nodes."
function kControl()
    out = NamedTuple[]; for x in (1.0, 1 / 3, 0.2); c = KCase(z0=26.5); S = kSetup(c); Dt, DA = kDisc(c, :OPT3w, x), kDisc(c, :OPT3w, x); ext(a) = gridOf(DA, (x, z) -> a); a = nothing
        if x > 0.3; N = nitscheSim(DA, Function[kφ(c)], [(μ=ext(1.0), ρ=ext(1.0)), (μ=ext(c.μ2), ρ=ext(c.ρ2))], :OPT3w; opt=NOpt()); Tt, TA = kSim(Dt, c, :OPT3w, :plain), N.sim; P = vcat(sparse(1.0I, DA.n, DA.n), sparse(1.0I, DA.n, DA.n))[:, TA.free]
            TL = CutSim((P' * M * TA.E for M in N.Mt)..., TA.F, nothing, ones(0), TA.free, TA.nt, TA.dt, 0.0, 0); f! = srcRHS(TA, gammaSource(DA, S, S.src[1])); uA, U = forwardStore(TA, f!, kRec(DA, TA, S)); r = applyA(TL, U); b = zeros(length(TA.free)); for n in 2:TA.nt-1; fill!(b, 0.0); f!(b, n); r[:, n] .-= b; end; a = norm(kSolve(Tt, Dt, S, r)) / norm(uA); end
        D = kDisc(c, :CONVcons, x); μ = gridOf(D, (x, z) -> z > 26.5 ? c.μ2 : 1.0); ρ = gridOf(D, (x, z) -> 1.0); ed = Set(edgeRows(D.g, 1)); fr = [k for k in 1:D.n if !(k in ed)]; mk(m) = (b = [q[fr, fr] for q in consFD(D, μ, ρ; mean=m)]; CutSim(b[1], b[2], b[3], lu(b[1]), nothing, ones(D.n), fr, D.nt, D.dt, 0.0, 0)); T1, T2 = mk(:arith), mk(:harm)
        F = kFields(c, D, T1, D, T2); y = kSolve(T1, D, S, F.r); push!(out, (; h=x, nodal_rows_on_uA=a === nothing ? NaN : a, three_point_e_rel=norm(F.e) / norm(F.uA), three_point_R=rel(y, F.e), three_point_abs=norm(y - F.e) / norm(F.uA), ratio=dot(y, F.e) / dot(F.e, F.e), after_ratio=norm(y .- F.e .* (dot(y, F.e) / dot(F.e, F.e))) / norm(y), mu_ratio=(2c.μ2 / (1 + c.μ2)) / ((1 + c.μ2) / 2))); say("C " * string(out[end])); end
    kSave("controls", out)
end
