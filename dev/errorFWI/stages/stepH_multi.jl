# Step H3 -- several interfaces and variable media: thin slow layer against the exact layered solution; media varying on both sides and an
# interface whose contrast fades out, against a manufactured solution (exact) and by self-convergence.
include(joinpath(EF_DIR, "stages", "stepH_interface.jl"))
const H_L = (μ=0.35, ρ=0.9)
function growthOf(N; nt=6000); T = N.sim; n = length(T.free); r = marchN(T, [], Int[]; nt=nt + 2, u0=sin.(1:n) .* cos.((1:n) .^ 2))[2]; return length(r) < nt ? NaN : r[end] / r[1000]; end
function layerTest(s, q; ths=(6.0, 1.0, 0.3), hs=(1.0, 0.5), θs=(0.0, 10.0))
    rows = NamedTuple[]
    for θ in θs, th in ths, h in hs
        S, φ, pts, ns = interfaceCase(θ); D = lightDisc(efRecipe(N_EQ, s, N_Δ), S, h; C=H_C); g(v) = fill(v, D.g.nx, D.g.nz); G = [(μ=g(m.μ), ρ=g(m.ρ)) for m in (H_A, H_L, H_B)]; src = gammaSource(D, S, S.src[1]); rec = [node(D, r) for r in S.rec]
        x = layeredSH([H_A, H_L, H_B], [0.0, th], ns, pts, hTimes(D), 0.1, 15.0); err(u) = norm(u - x) / norm(x); φs = Function[φ, (a, b) -> φ(a, b) - th]; N = nitscheSim(D, φs, G, s; opt=NOpt(; q)); e = err(marchN(N.sim, src, rec)[1])
        r = [1 + (φ(i * h - h, j * h - h) > 0) + (φ(i * h - h, j * h - h) > th) for i in 1:D.g.nx, j in 1:D.g.nz]; m = (H_A, H_L, H_B); ep = err(labForward(lightSim(D, [m[k].μ for k in r]; ρ=[m[k].ρ for k in r]), src; rec).traces); gr = NaN
        if h == 1; S1 = Setup(36.0, 36.0, 0.1, 15.0, 10.0, [(5.0, 5.0)], [(5.0, 5.0)]); D1 = lightDisc(D.d, S1, 1.0; C=H_C); f(a, b) = sind(θ) * (a - 18) - cosd(θ) * (b - 18.37); g1(v) = fill(v, 37, 37); gr = growthOf(nitscheSim(D1, Function[f, (a, b) -> f(a, b) - th], [(μ=g1(k.μ), ρ=g1(k.ρ)) for k in m], s; opt=NOpt(; q))); end
        push!(rows, (; scheme=s, q, tilt=θ, thickness=th, h, nitsche=e, plain=ep, amp=N.amp, growth=gr)); println(@sprintf("layer %s q %d θ %2.0f thickness %.1f h %.2f  Nitsche %.3e  plain %.3e  Σ|w| %.0f growth %.3g", s, q, θ, th, h, e, ep, N.amp, gr)); flush(stdout)
    end
    open(io -> (println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows)), joinpath(H_OUT, "layer_$(s)_q$q.csv"), "w")
end
"Variable media on both sides; `fade`: the contrast (μ ratio 2.7) goes smoothly to zero between x = 66 and 90, i.e. the interface ends there."
function fadeMedia(D, fade)
    tp(x) = fade ? (y = clamp((90 - x) / 24, 0, 1); y^3 * (10 - 15y + 6y^2)) : 1.0; μa(x, z) = 1 + 0.2 * sin(2π * x / 40) * cos(2π * z / 50); ρa(x, z) = 1 + 0.1 * cos(2π * (x + z) / 45)
    A = (μ=gridOf(D, μa), ρ=gridOf(D, ρa)); return A, (μ=gridOf(D, (x, z) -> μa(x, z) * (1 + 1.7tp(x)) * (1 + 0.1tp(x) * sin(2π * z / 60))), ρ=gridOf(D, (x, z) -> ρa(x, z) * (1 + 0.2tp(x))))
end
function fadeRun(s, q, h, fade; θ=10.0)      # q = 0: one operator on the sampled model
    f = joinpath(EF_CACHE, "stepH_fade_$(fade)_$(s)_$(q)_$(h).jld2"); isfile(f) && return JLD2.load(f, "u"); S, φ, _, _ = interfaceCase(θ); D = lightDisc(efRecipe(N_EQ, s, N_Δ), S, h; C=0.2); A, B = fadeMedia(D, fade); src = gammaSource(D, S, S.src[1]); rec = [node(D, r) for r in S.rec]
    if q == 0; w = gridOf(D, (x, z) -> φ(x, z) <= 0); m = ifelse.(w, A.μ, B.μ); u = labForward(lightSim(D, m; ρ=ifelse.(w, A.ρ, B.ρ)), src; rec).traces; else; u = marchN(nitscheSim(D, φ, A, B, s; opt=NOpt(; q)).sim, src, rec)[1]; end
    u = u[:, 1:round(Int, 1 / h):end]; jldsave(f; u); return u
end
function fadeTest(s, q; hs=(1.0, 0.5))
    for fade in (false, true)
        for h in hs; t = @elapsed fadeRun(s, q, h, fade); println(@sprintf("fade %s %s q %d h %.2f done (%.0f s)", fade, s, q, h, t)); flush(stdout); end
        q == 0 && continue; S1 = Setup(60.0, 40.0, 0.1, 15.0, 10.0, [(5.0, 5.0)], [(5.0, 5.0)]); D = lightDisc(efRecipe(N_EQ, s, N_Δ), S1, 1.0; C=0.2); g(x, z) = x + 45; μ(M) = M     # box x 45…105 of the model
        D2 = lightDisc(D.d, Setup(150.0, 120.0, 0.1, 15.0, 10.0, [(5.0, 5.0)], [(5.0, 5.0)]), 1.0; C=0.2); A, B = fadeMedia(D2, fade); c(m) = (μ=m.μ[46:106, 31:71], ρ=m.ρ[46:106, 31:71]); _, φ, _, _ = interfaceCase(10.0)
        println(@sprintf("fade %s %s q %d growth 1000->6000 %.3g", fade, s, q, growthOf(nitscheSim(D, (x, z) -> φ(x + 45, z + 30), c(A), c(B), s; opt=NOpt(; q))))); flush(stdout)
    end
end
function fadeCompare(; ref=(:OPT5w, 4, 0.25))
    rows = NamedTuple[]; for fade in (false, true); R = fadeRun(ref..., fade); for (s, q) in ((:OPT3w, 0), (:OPT5w, 0), (:OPT3w, 2), (:OPT5w, 4)), h in (1.0, 0.5, 0.25); isfile(joinpath(EF_CACHE, "stepH_fade_$(fade)_$(s)_$(q)_$(h).jld2")) && (s, q, h) != ref || continue
        push!(rows, (; fades=fade, scheme=s, q, h, difference=norm(fadeRun(s, q, h, fade) - R) / norm(R))); println(rows[end]); end; end
    open(io -> (println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows)), joinpath(H_OUT, "variable_media.csv"), "w")
end
