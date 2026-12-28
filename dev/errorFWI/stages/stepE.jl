# Step E -- 2-D SH FWI in smoothed Marmousi-2: do the conclusions of the homogeneous medium hold when μ and ρ vary?
# Window of 1.8 km × 1.8 km = 72 cells of 25 m, same array as step B2. Units: h = 25 m, slowest Vs of the window
# = 1, mean ρ of the window = 1; f0 = 0.1 (10 points per wavelength where Vs is slowest). Edges u = 0 as before.
include(joinpath(@__DIR__, "stepB2.jl")); include(joinpath(EF_ROOT, "dev", "errorFWI", "lib", "marmousi.jl"))
const E_OUT = mkpath(joinpath(EF_OUT, "stepE"))
const E_SIG = parse(Float64, get(ENV, "EF_SIG", "100"))                          # smoothing σ (m)
const E_X0, E_Z0, E_DX = parse(Float64, get(ENV, "EF_X0", "9000")), parse(Float64, get(ENV, "EF_Z0", "1100")), 25.0
const E_GEO = get(ENV, "EF_GEO", "ring")                                         # ring (as step B2) or surf (one line at the top)
const E_S = E_GEO == "ring" ? B2_S : Setup(72, 72, 0.1, 12, 84, [(6.0 + 15i, 6.0) for i in 0:4], [(6.0 + 2i, 6.0) for i in 0:30])
const E_TAG = "_s$(round(Int, E_SIG))" * (E_GEO == "ring" ? "" : "_$E_GEO")
e_mask() = [hypot((r .- p)...) >= (E_GEO == "ring" ? 25 : 10) for r in E_S.rec, p in E_S.src]
e_w(nt) = reduce(vcat, [repeat(Float64.(e_mask()[:, is]), nt) for is in eachindex(E_S.src)])
struct Medium; m::Marm; c0::Float64; ρ0::Float64; cmax::Float64; dt::Float64; end
function medium(σ=E_SIG)
    m = marmousi(σ); at(A) = [spl(A, m.d, E_X0 + E_DX * i / 4, E_Z0 + E_DX * j / 4) for i in 0:4*72, j in 0:4*72]
    v, r = at(m.vs), at(m.ρ); c0 = minimum(v); cm = maximum(v) / c0
    Medium(m, c0, mean(r), cm, E_S.T / ceil(E_S.T * cm / 0.4))                 # largest local Courant number 0.4; T is a multiple of Δt
end
e_disc(M, s, q=B2_Q) = Disc(b_recipe(s), E_S, 1 / q; C=M.dt)                    # Δt = M.dt / q
e_vs(M, D) = gridOf(D, (x, z) -> spl(M.m.vs, M.m.d, E_X0 + E_DX * x, E_Z0 + E_DX * z) / M.c0)
e_ρ(M, D) = gridOf(D, (x, z) -> spl(M.m.ρ, M.m.d, E_X0 + E_DX * x, E_Z0 + E_DX * z) / M.ρ0)
e_μ(M, D) = e_ρ(M, D) .* e_vs(M, D) .^ 2
e_f0(M) = 0.1 * M.c0 / E_DX                                                      # Hz
e_fwd(M, s, q) = joinpath(EF_CACHE, "marm_fwd_$(s)_q$(q)$(E_TAG)_x$(round(Int, E_X0))z$(round(Int, E_Z0)).jld2")

function e_model()
    M = medium(); D = e_disc(M, :OPT3w, 1); raw = marmRaw(); v = e_vs(M, D) .* M.c0; r = e_ρ(M, D) .* M.ρ0; f0 = e_f0(M); ppw = v ./ (f0 * E_DX); p17 = v ./ (6.5 * 25)
    grad = maximum(hypot.(diff(log.(v); dims=1)[:, 1:end-1], diff(log.(v); dims=2)[1:end-1, :]))
    println(@sprintf("window x %.0f-%.0f m, depth %.0f-%.0f m, σ = %.0f m", E_X0, E_X0 + 1800, E_Z0, E_Z0 + 1800, E_SIG))
    println(@sprintf("Vs %.0f-%.0f m/s (ratio %.2f), ρ %.0f-%.0f, μ ratio %.2f, largest |Δ ln Vs| per cell %.3f", extrema(v)..., M.cmax, extrema(r)..., maximum(r .* v .^ 2) / minimum(r .* v .^ 2), grad))
    println(@sprintf("f0 = %.3f Hz, points per wavelength at f0: min %.1f median %.1f max %.1f; 2017 (6.5 Hz, 25 m): min %.1f median %.1f max %.1f", f0, minimum(ppw), median(ppw), maximum(ppw), minimum(p17), median(p17), maximum(p17)))
    println(@sprintf("Δt = %.3f ms, %d steps, T = %.2f s; 2017 step for 10 points at 6.5 Hz: %.1f m", 1e3 * M.dt * E_DX / M.c0, D.nt, E_S.T * E_DX / M.c0, minimum(v) / 65))
    fig = Figure(size=(1500, 760)); xk, zk = (0:72) .* 0.025 .+ E_X0 / 1e3, (0:72) .* 0.025 .+ E_Z0 / 1e3
    ax = Axis(fig[1, 1:4], yreversed=true, aspect=DataAspect(), title="Marmousi-2, Vs before the extra smoothing (m/s); window used", xlabel="x (km)", ylabel="depth (km)")
    h = heatmap!(ax, (0:1700) .* 0.01, (0:350) .* 0.01, raw.vs, colormap=:viridis); Colorbar(fig[1, 5], h); lines!(ax, [xk[1], xk[end], xk[end], xk[1], xk[1]], [zk[1], zk[1], zk[end], zk[end], zk[1]], color=:red, linewidth=2.5)
    for (j, (t, Q, cm)) in enumerate((("Vs, σ = $(round(Int, E_SIG)) m (m/s)", v, :viridis), ("ρ (kg/m³)", r, :viridis), ("points per wavelength at $(round(f0; digits=2)) Hz", ppw, :cividis), ("same at 6.5 Hz (2017 set-up)", p17, :cividis)))
        gl = fig[2, j] = GridLayout(); a = Axis(gl[1, 1], yreversed=true, aspect=1, title=t, titlesize=14, xlabel="x (km)"); hh = heatmap!(a, xk, zk, Q, colormap=cm); Colorbar(gl[1, 2], hh)
        f(p) = (p[1] * 0.025 + E_X0 / 1e3, p[2] * 0.025 + E_Z0 / 1e3); scatter!(a, f.(E_S.src), color=:red, marker=:star5, markersize=13); scatter!(a, f.(E_S.rec), color=:white, markersize=5)
    end
    save(joinpath(E_OUT, "model$(E_TAG).png"), fig)
    open(joinpath(E_OUT, "model$(E_TAG).csv"), "w") do io; println(io, "x_m,depth_m,vs,rho,ppw_f0,ppw_2017"); for j in 1:73, i in 1:73; println(io, join((E_X0 + 25(i - 1), E_Z0 + 25(j - 1), v[i, j], r[i, j], ppw[i, j], p17[i, j]), ",")); end; end
end

"Traces at the coarse times for scheme s on the grid h/q."
function e_forward(s, q)
    f = e_fwd(medium(), s, q); isfile(f) && return
    M = medium(); D = e_disc(M, s, q); t0 = time(); T = sim(D, e_μ(M, D); ρ=e_ρ(M, D))
    d = reduce(vcat, perSource((is, t) -> vec(forward(D, t, E_S, E_S.src[is]).traces[:, 1:q:end]), T, E_S)); jldsave(f; d)
    println(@sprintf("%s h/%d: %d dof, %d steps, %.0f s", s, q, D.n, D.nt, time() - t0))
end

function e_checks(s)
    M = medium(); io = open(joinpath(E_OUT, "checks_$(s)$(E_TAG).csv"), "w"); println(io, "check,scheme,value,detail")
    rec(c, v, det="") = (println(rpad(c, 30), rpad(s, 8), @sprintf("%.4g", v), "   ", det); println(io, "$c,$s,$v,\"$det\""); flush(stdout))
    SL = Setup(72, 72, 0.1, 12, 420, E_S.src, E_S.rec); D = Disc(b_recipe(s), SL, 1.0; C=M.dt); ρ, μ = e_ρ(M, D), e_μ(M, D)
    for (C, lab) in ((M.dt, "0.4"), (1.5M.dt, "0.6"))
        DL = Disc(b_recipe(s), SL, 1.0; C); tr = forward(DL, sim(DL, μ; ρ), SL, SL.src[1]).traces; n = size(tr, 2)
        rec("late/early max amplitude", maximum(abs, tr[:, n-n÷5:n]) / maximum(abs, tr[:, 1:n÷5]), "$n steps, largest local C = $lab")
    end
    D = e_disc(M, s, 1); T = sim(D, μ; ρ); p = E_S.src[1]; rc = [node(D, r) for r in E_S.rec]; fw(m; kw...) = forward(D, sim(D, m; ρ), E_S, p; kw...)
    dat = fw(μ .* gridOf(D, (x, z) -> 1 + 0.05sin(0.11x) * cos(0.09z))).traces; F = forward(D, T, E_S, p; store=true); r = F.traces - dat
    Λ = labAdjoint(T, k -> (g = zeros(D.n); g[rc] .= r[:, k]; g)); G = labGradient(T, scaled(D, μ; ρ), F.U, Λ, ["μ"])["μ"] ./ D.h^2
    dir = μ .* gridOf(D, (x, z) -> sin(0.3x + 0.1) * cos(0.23z)); ε = 1e-4; mis(m) = 0.5sum(abs2, fw(m).traces - dat)
    fd = (mis(μ + ε * dir) - mis(μ - ε * dir)) / 2ε; ad = sum(G .* dir); rec("gradient: |adj/fd - 1|", abs(ad / fd - 1), @sprintf("adjoint %.8e fd %.8e", ad, fd))
    S1 = Setup(E_S.Lx, E_S.Lz, E_S.f0, E_S.t0, E_S.T, [p], E_S.rec); J = jacobian(D, T, S1, derivativeMatrices(D, reduce(hcat, [sparse(vec(dir))])))[:, 1]
    jf = vec(fw(μ + ε * dir).traces - fw(μ - ε * dir).traces) / 2ε; rec("Jacobian vs fd (rel L2)", norm(J - jf) / norm(jf)); close(io)
end

"Trace errors against the finest OPT3 grid, observed orders, and the error of the reference itself."
function e_conv()
    M = medium(); w = e_w(e_disc(M, :OPT3w, 1).nt); ld(s, q) = w .* JLD2.load(e_fwd(M, s, q), "d"); have(s) = [q for q in (1, 2, 3, 4, 5, 6) if isfile(e_fwd(M, s, q))]
    qr = maximum(have(:OPT3w)); R = ld(:OPT3w, qr); nr = norm(R); rows = NamedTuple[]
    for s in (:CONVfd, :OPT3w)
        E = Dict(q => norm(ld(s, q) - R) / nr for q in have(s) if !(s === :OPT3w && q == qr)); qs = sort(collect(keys(E))); prev = nothing
        for q in qs
            push!(rows, (; sigma_m=E_SIG, scheme=s === :OPT3w ? "A" : "Ã", q, h_m=25 / q, error_vs_ref=E[q], order=prev === nothing ? NaN : log(E[prev] / E[q]) / log(q / prev))); prev = q
        end
        # successive differences: orders without any reference
        h = have(s); for k in 1:length(h)-1; println(@sprintf("%s |d(h/%d) - d(h/%d)| / |d| = %.3e", s, h[k], h[k+1], norm(ld(s, h[k]) - ld(s, h[k+1])) / nr)); end
    end
    h = have(:OPT3w); a, b = h[end-1], h[end]; e = norm(ld(:OPT3w, a) - R) / nr
    for p in (2, 4); println(@sprintf("error of the reference A h/%d if order %d: %.2e", b, p, e / ((b / a)^p - 1))); end
    f = have(:CONVfd); if length(f) > 1; x, y = f[end-1], f[end]; X = ld(:CONVfd, y) + (ld(:CONVfd, y) - ld(:CONVfd, x)) / ((y / x)^2 - 1); println(@sprintf("Ã extrapolated (h/%d, h/%d) vs A h/%d: %.2e", x, y, b, norm(X - R) / nr)); end
    open(joinpath(E_OUT, "convergence$(E_TAG).csv"), "w") do io; println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows); end
    foreach(println, rows)
end

# ---- inversion: μ = μ_true (1 + Σ m_k φ_k), ρ known, so m = 0 is the truth and Φ m is the bias in units of the local μ
include(joinpath(EF_ROOT, "dev", "errorFWI", "stages", "stepE_fwi.jl"))
runStepE(a) = a[1] == "model" ? e_model() : a[1] == "fwd" ? foreach(q -> e_forward(Symbol(a[2]), parse(Int, q)), a[3:end]) : a[1] == "checks" ? e_checks(Symbol(a[2])) : a[1] == "conv" ? e_conv() : runE2(a) || error("stepE: unknown $(a[1])")
