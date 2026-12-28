# dev/pegs_dec2026/stages/sphere_checks.jl -- checks of lib/selfGravSphere.jl (self-gravitating 1-D sphere,
# U, V, P per degree l) before the Tohoku PEGS:
#   (1) homogeneous sphere, l = 0: elastic radial modes vs the exact roots (spherical Bessel), and the
#       self-gravitating ones vs the exact shift ω² = ω_e² − 16πGρ/3 (Love);
#   (2) homogeneous, nearly incompressible sphere, static tide l = 2: Love numbers h2, k2 vs Kelvin
#       h2 = (5/2)/(1 + 19μ/(2ρga)), k2 = (3/2)/(1 + 19μ/(2ρga)) (λ/μ = 100, 1000);
#   (3) isotropic PREM (ocean, fluid core): 0S0, 0S2–0S5 with full gravity, Cowling, no gravity, next to the
#       published PREM periods (those include anisotropy and Q dispersion: agreement to a few 0.1 % expected).
include(joinpath(@__DIR__, "..", "lib", "selfGravSphere.jl"))

"Eigenfrequencies (Hz) of K(ω, l) = ω²T + H(l): P eliminated (Schur), V dropped for l = 0."
function sgModes(S, l; gravity=:full, nmax=12)
    Λ = l * (l + 1); k = sqrt(Λ)
    H = S.H0 .+ k .* S.Hk .+ Λ .* S.HΛ
    gravity in (:full, :cowling) && (H = H .+ S.G0 .+ k .* S.Gk)
    u = S.udofs
    if l == 0
        u = [S.dof[z][1, i] for z in eachindex(S.dof) for i in axes(S.dof[z], 2)] |> unique
    end
    Hu = Matrix(H[u, u])
    if gravity === :full
        C = S.C0 .+ k .* S.Ck; p = S.pdofs; Kpp = Matrix((S.P0 .+ Λ .* S.PΛ .+ l .* S.Pl)[p, p])
        Hu .-= Matrix(C[u, p]) * (Kpp \ Matrix(C[p, u]))
    end
    T = Matrix(S.T[u, u])
    ev = eigvals(Symmetric(-(Hu + Hu') / 2), Symmetric((T + T') / 2))
    f = sqrt.(filter(>(0), ev)) ./ 2π
    f[1:min(nmax, length(f))]
end

sphereChecks = myProduceOrLoad(Dict{String,Any}("stage" => "sphere_checks", "codeVersion" => CODE_VERSION["sphere_checks"]),
        GEO_CACHE_DIR, "sphere_checks") do cfg
    out = Dict{String,Any}()
    # (1) homogeneous sphere, radial modes
    a = 6371e3; ρ = 5515.0; vp = 8000.0; vs = 4500.0; μ = ρ * vs^2; λ = ρ * vp^2 - 2μ
    j1(x) = sin(x) / x^2 - cos(x) / x; dj1(x) = sin(x) / x - 2 * j1(x) / x
    bc(ka) = (λ + 2μ) * (ka / a) * dj1(ka) + 2λ * j1(ka) / a         # σrr(a) of U = j1(kr)
    roots = Float64[]; xs = range(0.5, 25.0; length=20000)
    for i in 1:length(xs)-1
        if bc(xs[i]) * bc(xs[i+1]) < 0
            lo, hi = xs[i], xs[i+1]
            for _ in 1:60
                mid = (lo + hi) / 2; bc(lo) * bc(mid) <= 0 ? (hi = mid) : (lo = mid)
            end
            push!(roots, (lo + hi) / 2)
        end
    end
    fe = roots[1:3] .* vp ./ a ./ 2π
    fg = sqrt.(max.((2π .* fe) .^ 2 .- 16π * GRAV_G * ρ / 3, 0)) ./ 2π
    for h in (40e3, 20e3, 10e3)
        S = sgSystem(homogeneousSphere(a=a, ρ=ρ, vp=vp, vs=vs); h=r -> h)
        nn = sgModes(S, 0; gravity=:none, nmax=3); nf = sgModes(S, 0; gravity=:full, nmax=3)
        @printf("  (1) homogeneous l = 0, h %2.0f km: elastic %s mHz (exact %s); gravitating %s (exact %s)\n", h / 1e3,
            join(round.(1e3 .* nn, digits=5), " "), join(round.(1e3 .* fe, digits=5), " "),
            join(round.(1e3 .* nf, digits=5), " "), join(round.(1e3 .* fg, digits=5), " "))
        out["homog_h$(Int(h/1e3))"] = Dict("none" => nn, "full" => nf, "exactNone" => fe, "exactFull" => fg)
    end
    # (2) Kelvin Love numbers (static tide, l = 2)
    for ratio in (100.0, 1000.0), h in (50e3, 20e3)
        μk = 1.0e11; λk = ratio * μk; ρk = 5515.0
        vpk = sqrt((λk + 2μk) / ρk); vsk = sqrt(μk / ρk)
        S = sgSystem(homogeneousSphere(a=a, ρ=ρk, vp=vpk, vs=vsk); h=r -> h)
        l = 2; k = sqrt(6.0)
        K = sgOperator(S, 0.0, l; gravity=:full)
        F = zeros(S.nd)                                  # ∫ w·(−ρ∇W) r² for W = (r/a)^l (W(a) = 1)
        q, w = _gl(6)
        for e in 1:length(S.r[1])-1
            r1, r2 = S.r[1][e], S.r[1][e+1]; he = r2 - r1
            for (qk, wk) in zip(q, w)
                x = (r1 + r2) / 2 + he / 2 * qk; wt = wk * he / 2
                W = (x / a)^l; dW = l * x^(l - 1) / a^l
                X = ((r2 - x) / he, (x - r1) / he)
                for i in 1:2
                    F[S.dof[1][1, e+i-1]] += wt * X[i] * x^2 * (-ρk * dW)
                    F[S.dof[1][2, e+i-1]] += wt * X[i] * x^2 * (-ρk * k * W / x)
                end
            end
        end
        sol = K \ (-F)
        Us, Ps = surfaceUP(S); g = S.gsurf
        h2 = -g * sol[Us]; k2 = sol[Ps]        # W, P physicists' potentials (force −ρ∇W): h2 = gU/V with V = −W
        den = 1 + 19μk / (2ρk * g * a)
        @printf("  (2) Kelvin λ/μ = %4.0f, h %2.0f km: h2 = %.4f (incompressible %.4f), k2 = %.4f (%.4f)\n", ratio, h / 1e3,
            h2, 2.5 / den, k2, 1.5 / den)
        out["love_$(Int(ratio))_$(Int(h/1e3))"] = Dict("h2" => h2, "k2" => k2, "h2K" => 2.5 / den, "k2K" => 1.5 / den)
    end
    # (3) PREM modes
    S = sgSystem(premIso(); h=r -> r > 5700e3 ? 10e3 : 25e3)
    refP = Dict(0 => 1227.52, 2 => 3233.25, 3 => 2134.0, 4 => 1545.6, 5 => 1190.1)   # 0Sl periods (s), PREM
    for l in (0, 2, 3, 4, 5)
        res = Dict(gv => sgModes(S, l; gravity=gv, nmax=100000) for gv in (:full, :cowling, :none))
        f0 = 1 / refP[l]
        pick(v) = v[argmin(abs.(v .- f0))]
        @printf("  (3) PREM 0S%d: full %.2f s, Cowling %.2f s, no gravity %.2f s; published PREM %.2f s\n", l,
            1 / pick(res[:full]), 1 / pick(res[:cowling]), 1 / pick(res[:none]), refP[l])
        out["prem_0S$l"] = Dict(String(k) => v for (k, v) in res)
    end
    out
end
