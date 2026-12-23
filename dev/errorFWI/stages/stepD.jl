# Step D -- noise. Homogeneous medium, configuration of step C (same λ, same reference model μ = 1).
#
# Noise: Gaussian, independent from trace to trace, stationary in time, power spectrum = the one of the
# source Ricker, |f² exp(-f²/f0²)|². S/N = rms(signal) / rms(noise), both over ALL the samples used in the
# inversion (traces farther than 2.5 λ, whole window 0..T, the quiet part before the arrivals included);
# the noise rms is the one of the ensemble, not of each draw.
# The draws ν_k (unit rms, fixed seeds) are the same for the four synthetic/kernel cases and are only
# rescaled from one S/N to the next.
#
# First order, synthetics X and kernel Y:  δm = G n,  G = (J_YᵀJ_X + λ I)⁻¹ J_Yᵀ,  cov = G C_d Gᵀ
# (X = Y: the usual formula). J at the noise-free solution (10 points/λ) or the true model (20 points/λ).
include(joinpath(@__DIR__, "stepC.jl"))
using Random
const D_OUT = mkpath(joinpath(EF_OUT, "stepD"))
const D_SN = [100.0, 30.0, 10.0, 3.0, 1.0]
const D_CASES = ((:OPT3w, :OPT3w), (:OPT3w, :CONVfd), (:CONVfd, :OPT3w), (:CONVfd, :CONVfd))
d_file(k, X, Y) = joinpath(EF_CACHE, "noise_$(k)_$(X)_$(Y)$(B2_TAG).jld2")

"Correlation matrix (nt × nt, unit variance) of the band-limited noise and a square root of it."
function d_noiseCovariance(nt, dt)
    fs = range(0, 4B2_S.f0; length=2001); P = [(f^2 * exp(-(f / B2_S.f0)^2))^2 for f in fs]
    c = [sum(P .* cos.(2π .* fs .* (k * dt))) / sum(P) for k in 0:nt-1]
    C = [c[abs(i - j)+1] for i in 1:nt, j in 1:nt]; e = eigen(Symmetric(C))
    return C, e.vectors * Diagonal(sqrt.(max.(e.values, 0.0)))
end
"Draw k: unit-rms noise in the layout (receiver, time, source) of the data vector."
function d_draw(k, R, nt)
    rng = Xoshiro(20261222 + k); nr = length(B2_S.rec)
    reduce(vcat, [vec((R * randn(rng, nt, nr))') for _ in B2_S.src])
end
function d_setup()
    dat = JLD2.load(joinpath(EF_CACHE, "data_homog$(B2_TAG).jld2"), "d"); D = Disc(b_recipe(:OPT3w), B2_S, B2_H); w = b2_maskvec(D)
    return (; dat, D, w, Φ=basisMatrix(b2_basis(), D), srms=norm(w .* dat) / sqrt(sum(w)))
end

function d_linear(X, Y)
    s = d_setup(); r = JLD2.load(c_file("homog", X, Y)); m, λ = r["m"], r["λ"]
    jac(Z) = B2_Q > 1 ? c_jtrue("homog", Z) : (D = Disc(b_recipe(Z), B2_S, B2_H); s.w .* jacobian(D, sim(D, b2_mu(D, s.Φ, m)), B2_S, derivativeMatrices(D, s.Φ)))
    JY = jac(Y); JX = X === Y ? JY : jac(X); H = JY'JX + λ * I
    jldsave(d_file("lin", X, Y); G=Matrix(H \ JY'), H, m)
    println("linear operator $X/$Y done")
end

"""
K = ∂g/∂m at the noise-free solution, by finite differences of g (81 evaluations). It contains the second-order
term Σ r ∂²u that J_YᵀJ_X + λI leaves out: exact first-order response δm = K⁻¹ J_Yᵀ n, and a true Newton matrix.
"""
function d_newton(X, Y; ε=1e-4)
    s = d_setup(); L = JLD2.load(d_file("lin", X, Y)); m = L["m"]; DY = Disc(b_recipe(Y), B2_S, B2_H); DX = X === Y ? DY : Disc(b_recipe(X), B2_S, B2_H)
    g0 = c_gradient(DX, DY, s.dat, s.Φ, m)[1]; K = zeros(length(m), length(m)); λ = JLD2.load(c_file("homog", X, Y), "λ")
    for k in eachindex(m); mk = copy(m); mk[k] += ε; K[:, k] = (c_gradient(DX, DY, s.dat, s.Φ, mk)[1] - g0) / ε; end
    K += λ * I
    jldsave(d_file("newton", X, Y); K, Gexact=K \ (L["H"] * L["G"]))
    println("$X/$Y  |K - H|/|H| = ", norm(K - L["H"]) / norm(L["H"]))
end

function d_mc(X, Y, draws, levels)
    s = d_setup(); L = JLD2.load(d_file("lin", X, Y)); K = JLD2.load(d_file("newton", X, Y), "K"); H = lu(K); λ = JLD2.load(c_file("homog", X, Y), "λ"); DY = Disc(b_recipe(Y), B2_S, B2_H); DX = X === Y ? DY : Disc(b_recipe(X), B2_S, B2_H)
    _, R = d_noiseCovariance(DX.nt, DX.dt)
    for k in draws, sn in levels
        f = joinpath(EF_CACHE, "mc_$(X)_$(Y)_sn$(sn)_k$k$(B2_TAG).jld2"); isfile(f) && continue
        dat = s.dat .+ (s.srms / sn) .* d_draw(k, R, DX.nt); t0 = time(); its = 0; ok = false
        m = L["m"]; prev = Inf
        try
            for it in 1:40
                g, _ = c_gradient(DX, DY, dat, s.Φ, m); δ = -(H \ (g .+ λ .* m)); m = m + δ; st = maximum(abs, s.Φ * δ); its = it
                st < 5e-6 && (ok = true; break)
                (st > 2 || !isfinite(st)) && break
                if it % 10 == 0 && st > 0.3prev                        # slow: refresh the matrix at the current model
                    jac(D) = s.w .* jacobian(D, sim(D, b2_mu(D, s.Φ, m)), B2_S, derivativeMatrices(D, s.Φ))
                    JY = jac(DY); H2 = JY'jac(DX) + λ * I; H = lu(H2)
                end
                prev = st
            end
        catch e
            println("draw $k S/N $sn: ", sprint(showerror, e)[1:min(end, 120)])
        end
        H = lu(K)
        jldsave(f; m, ok, its); println(@sprintf("%s/%s S/N %5.0f draw %2d  %s  %2d it  %.1f s", X, Y, sn, k, ok ? "ok" : "FAILED", its, time() - t0)); flush(stdout)
    end
end
"G C_d G'ᵀ for unit-rms noise independent from trace to trace."
function d_cov(G, C)
    nr = length(B2_S.rec); nt = size(C, 1); V = zeros(size(G, 1), size(G, 1))
    for is in eachindex(B2_S.src), r in 1:nr
        g = G[:, (is-1)*nr*nt .+ r .+ (0:nt-1) .* nr]; any(!iszero, g) && (V += g * C * g')
    end
    return V
end

function d_plot()
    s = d_setup(); D = s.D; C, _ = d_noiseCovariance(D.nt, D.dt); nm = Dict(:OPT3w => "A", :CONVfd => "Ã"); O, F = :OPT3w, :CONVfd
    xs = [(i - 1) * D.h for j in 1:D.g.nz for i in 1:D.g.nx]; zs = [(j - 1) * D.h for j in 1:D.g.nz for i in 1:D.g.nx]
    P = 100Matrix(s.Φ)[(14 .<= xs .<= 58) .& (14 .<= zs .<= 58), :]; pm = vec(mean(P; dims=1)); pc = 100vec(s.Φ[labIdx(D.g, 36B2_Q + 1, 36B2_Q + 1), :])
    quant = (:mean, :centre, :node_rms)
    bias(v) = (abs(pm'v), abs(pc'v), sqrt(mean(abs2, P * v))); sd(V) = (sqrt(pm'V * pm), sqrt(pc'V * pc), sqrt(mean(sum((P * V) .* P; dims=2))))
    lin = Dict(c => JLD2.load(d_file("lin", c...)) for c in D_CASES); mt = zeros(size(P, 2)); rows = NamedTuple[]; pairs2 = NamedTuple[]
    Gex = Dict(c => isfile(d_file("newton", c...)) ? JLD2.load(d_file("newton", c...), "Gexact") : nothing for c in D_CASES)
    s1 = Dict(c => s.srms .* sd(d_cov(lin[c]["G"], C)) for c in D_CASES)                         # std at S/N = 1
    s1x = Dict(c => Gex[c] === nothing ? (NaN, NaN, NaN) : s.srms .* sd(d_cov(Gex[c], C)) for c in D_CASES)
    b0 = Dict(c => bias(lin[c]["m"]) for c in D_CASES)
    function draws(c, sn)
        fs = [joinpath(EF_CACHE, "mc_$(c[1])_$(c[2])_sn$(sn)_k$k$(B2_TAG).jld2") for k in 1:16]; [k => JLD2.load(f, "m") for (k, f) in enumerate(fs) if isfile(f) && JLD2.load(f, "ok")]
    end
    MC = Dict((c, sn) => draws(c, sn) for c in D_CASES for sn in D_SN)
    for c in D_CASES, (q, name) in enumerate(quant)
        push!(rows, (; ppw=10B2_Q, synthetic=nm[c[1]], kernel=nm[c[2]], quantity=name, SN="Inf", draws=0, bias=b0[c][q], bias_se=0.0, std_formula=0.0, std_exact1st=0.0, std_mc=NaN, std_mc_se=NaN, SN_equal_formula=s1[c][q] / b0[c][q], SN_equal_exact1st=s1x[c][q] / b0[c][q], failures=0))
        for sn in D_SN
            M = MC[c, sn]; N = length(M); nf = count(k -> isfile(joinpath(EF_CACHE, "mc_$(c[1])_$(c[2])_sn$(sn)_k$k$(B2_TAG).jld2")), 1:16) - N; b = se = sm = NaN
            if N > 2
                A = reduce(hcat, last.(M)); Q = q == 1 ? pm' * A : q == 2 ? pc' * A : P * A; v = var(Q; dims=2); mb = mean(Q; dims=2)
                sm = sqrt(mean(v)); b = q < 3 ? abs(mb[1]) : sqrt(max(mean(abs2, mb) - mean(v) / N, 0.0)); se = sm / sqrt(N)      # rms: noise part of the mean removed
            end
            push!(rows, (; ppw=10B2_Q, synthetic=nm[c[1]], kernel=nm[c[2]], quantity=name, SN=string(sn), draws=N, bias=b, bias_se=se, std_formula=s1[c][q] / sn, std_exact1st=s1x[c][q] / sn, std_mc=sm, std_mc_se=N > 2 ? sm / sqrt(2(N - 1)) : NaN,
                SN_equal_formula=NaN, SN_equal_exact1st=N > 2 ? sm * sn / b0[c][q] : NaN, failures=nf))
        end
    end
    for (c, ref) in (((O, F), (O, O)), ((F, O), (F, F)))
        d0 = bias(lin[c]["m"] - lin[ref]["m"]); g(L) = L[c] === nothing ? (NaN, NaN, NaN) : s.srms .* sd(d_cov(L[c] - L[ref], C)); dl = g(Dict(k => v["G"] for (k, v) in lin)); dx = g(Gex)
        for (q, name) in enumerate(quant), sn in D_SN
            a, b = Dict(MC[c, sn]), Dict(MC[ref, sn]); ks = sort(collect(intersect(keys(a), keys(b)))); mm = ss = NaN
            if length(ks) > 2
                A = reduce(hcat, [a[k] - b[k] for k in ks]); Q = q == 1 ? pm' * A : q == 2 ? pc' * A : P * A; ss = sqrt(mean(var(Q; dims=2))); mm = sqrt(mean(abs2, mean(Q; dims=2)))
            end
            push!(pairs2, (; ppw=10B2_Q, synthetic=nm[c[1]], quantity=name, SN=sn, pairs=length(ks), kernel_effect_noise_free=d0[q], kernel_effect_mean_mc=mm, pair_std_formula=dl[q] / sn, pair_std_exact1st=dx[q] / sn, pair_std_mc=ss,
                noise_std_formula=s1[ref][q] / sn, noise_std_exact1st=s1x[ref][q] / sn, ratio_formula=dl[q] / s1[ref][q], ratio_exact1st=dx[q] / s1x[ref][q]))
        end
    end
    for (n, R) in (("noise", rows), ("noise_pairs", pairs2))
        open(joinpath(D_OUT, "$n$(B2_TAG).csv"), "w") do io; println(io, join(keys(R[1]), ",")); foreach(r -> println(io, join(values(r), ",")), R); end
        println("== $n"); foreach(r -> println(join([v isa Float64 ? "$k=$(round(v; sigdigits=3))" : "$k=$v" for (k, v) in pairs(r)], " ")), R)
    end
    fig = Figure(size=(1350, 480)); x = 10 .^ range(-1.1, 2.6; length=50); col = Dict(O => "#0072B2", F => "#D55E00")
    for (q, t) in enumerate(("mean in the array", "centre", "rms per node"))
        ax = Axis(fig[1, q], xscale=log10, yscale=log10, xlabel="S/N (rms / rms, all used samples)", ylabel="δμ (%)", title="$t, $(10B2_Q) points per wavelength"); xlims!(ax, 0.08, 400); vspan!(ax, 0.08, 1.0, color=(:gray, 0.15), label="S/N < 1: extrapolated")
        for X in (O, F)
            c = (X, X); y = s1x[c][q]; y = isnan(y) ? s1[c][q] : y
            hlines!(ax, [b0[c][q]], color=col[X], linewidth=2.5, label="numerical bias, $(nm[X])"); lines!(ax, x, y ./ x, color=col[X], linestyle=:dash, linewidth=1.8, label="noise std, 1st order, $(nm[X])")
            R = filter(r -> r.synthetic == nm[X] && r.kernel == nm[X] && r.quantity == quant[q] && r.draws > 2, rows)
            isempty(R) || (xx = parse.(Float64, [r.SN for r in R]) .* (X === O ? 0.96 : 1.04); yy = [r.std_mc for r in R]; e = [r.std_mc_se for r in R]; errorbars!(ax, xx, yy, e, color=col[X]); scatter!(ax, xx, yy, color=col[X], markersize=9, label="noise std, inversions, $(nm[X])"))
            0.08 < y / b0[c][q] < 400 && scatter!(ax, [y / b0[c][q]], [b0[c][q]], color=:black, marker=:xcross, markersize=14)
        end
        q == 3 && Legend(fig[1, 4], ax)
    end
    save(joinpath(D_OUT, "noise$(B2_TAG).png"), fig)
end

"""
Inversions against first order on the SAME draws: m_k − m_0 = G n_k + rest. The mean of the rest is the shift of the bias
caused by the noise (second order), without most of the sampling error; its size says where first order stops being valid.
"""
function d_check()
    s = d_setup(); D = s.D; _, R = d_noiseCovariance(D.nt, D.dt); nm = Dict(:OPT3w => "A", :CONVfd => "Ã")
    xs = [(i - 1) * D.h for j in 1:D.g.nz for i in 1:D.g.nx]; zs = [(j - 1) * D.h for j in 1:D.g.nz for i in 1:D.g.nx]
    P = 100Matrix(s.Φ)[(14 .<= xs .<= 58) .& (14 .<= zs .<= 58), :]; pm = mean(P; dims=1); pc = 100Matrix(s.Φ[labIdx(D.g, 36B2_Q + 1, 36B2_Q + 1):labIdx(D.g, 36B2_Q + 1, 36B2_Q + 1), :])
    N = reduce(hcat, [s.srms .* d_draw(k, R, D.nt) for k in 1:16]); rows = NamedTuple[]
    sd(Q) = sqrt(mean(var(Q; dims=2)))
    for c in D_CASES
        isfile(d_file("newton", c...)) || continue
        m0 = JLD2.load(d_file("lin", c...), "m"); L = JLD2.load(d_file("newton", c...), "Gexact") * N
        for sn in D_SN
            f(k) = joinpath(EF_CACHE, "mc_$(c[1])_$(c[2])_sn$(sn)_k$k$(B2_TAG).jld2"); ks = [k for k in 1:16 if isfile(f(k)) && JLD2.load(f(k), "ok")]; length(ks) > 2 || continue
            dm = reduce(hcat, [JLD2.load(f(k), "m") - m0 for k in ks]); l = L[:, ks] ./ sn; n = length(ks)
            for (q, W) in (("mean", pm), ("centre", pc), ("node_rms", P))
                A, B = W * dm, W * l; E = A - B; e = vec(mean(E; dims=2)); one = size(W, 1) == 1; b0 = W * m0
                push!(rows, (; synthetic=nm[c[1]], kernel=nm[c[2]], quantity=q, SN=sn, draws=n, std_inversions=sd(A), std_1st_same_draws=sd(B), rest_rms=sqrt(mean(abs2, E)), rest_over_std=sqrt(mean(abs2, E)) / sd(B),
                    bias_shift=one ? e[1] : sqrt(max(mean(abs2, e) - mean(var(E; dims=2)) / n, 0.0)), shift_se=sd(E) / sqrt(n), bias_noise_free=one ? b0[1] : sqrt(mean(abs2, b0)), bias_corrected=one ? b0[1] + e[1] : sqrt(max(mean(abs2, b0 .+ e) - mean(var(E; dims=2)) / n, 0.0))))
            end
        end
    end
    open(joinpath(D_OUT, "noise_check$(B2_TAG).csv"), "w") do io; println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows); end
    foreach(r -> println(join([v isa Float64 ? "$k=$(round(v; sigdigits=3))" : "$k=$v" for (k, v) in pairs(r)], " ")), rows)
end

function runStepD(a)
    a[1] == "lin" ? d_linear(Symbol(a[2]), Symbol(a[3])) :
    a[1] == "newton" ? d_newton(Symbol(a[2]), Symbol(a[3])) :
    a[1] == "mc" ? d_mc(Symbol(a[2]), Symbol(a[3]), eval(Meta.parse(a[4])), length(a) > 4 ? parse.(Float64, split(a[5], ",")) : D_SN) :
    a[1] == "check" ? d_check() : d_plot()
end
