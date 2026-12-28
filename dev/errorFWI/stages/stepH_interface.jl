# Step H1 -- SH, two half-spaces welded along a plane (0, 10, 25 degrees): Nitsche-OPT against the exact solution.
include(joinpath(EF_DIR, "lib", "nitscheSH.jl")); using CairoMakie
const H_OUT = mkpath(joinpath(EF_OUT, "stepH")); const H_A = (μ=1.0, ρ=1.0); const H_B = (μ=2.7, ρ=1.2); const H_C = 0.25
"""
Exact layered solution. media[1] holds the source; interfaces at n = d[1] < d[2] < ... (n: distance from source side, source at n = ns < d[1]).
Field for a point (τ, n), τ along the layers from the source: complex frequencies (wrap-around damped), sum over the wavenumber along the layers.
"""
function layeredSH(media, d, ns, pts, times, f0, t0)
    T = 2 * maximum(times); a = 18 / T; c = [sqrt(m.μ / m.ρ) for m in media]; Lk = 1.3 * maximum(c) * T + maximum(abs(p[1]) for p in pts); dk = 2π / Lk; nK = ceil(Int, 34 / (abs(d[1] - ns) + minimum(max(0.0, p[2] > d[1] ? 0.0 : d[1] - p[2]) for p in pts)) / dk) + ceil(Int, 6f0 * 2π / minimum(c) / dk)
    dt = 0.05; tt = 0:dt:T; w = [ricker2(t - t0, f0) * exp(-a * t) for t in tt]; out = zeros(length(pts), length(times)); nm = length(media)
    for m in 0:floor(Int, 4.5f0 * T)
        ω = 2π * m / T - im * a; W = sum(w .* cis.(-2π * m / T .* tt)) * dt; U = zeros(ComplexF64, length(pts))
        for j in -nK:nK
            k = j * dk; ν = [(z = sqrt(k^2 - (ω / cc)^2 + 0im); real(z) < 0 ? -z : z) for cc in c]; y = [media[i].μ * ν[i] for i in 1:nm]
            # upward recursion of the generalised reflection coefficient seen at the bottom of each interface
            R = zeros(ComplexF64, nm); for i in nm-1:-1:1; r = (y[i] - y[i+1]) / (y[i] + y[i+1]); q = i + 1 < nm ? R[i+1] * exp(-2ν[i+1] * (d[i+1] - d[i])) : 0.0im; R[i] = (r + q) / (1 + r * q); end
            A = [exp(-ν[1] * (d[1] - ns)) / (2y[1])]              # downgoing amplitude at the top of the interface i
            for i in 1:nm-1; q = i + 1 < nm ? R[i+1] * exp(-2ν[i+1] * (d[i+1] - d[i])) : 0.0im; B = A[i] * (1 + R[i]) / (1 + q); push!(A, i + 1 < nm ? B * exp(-ν[i+1] * (d[i+1] - d[i])) : B); end
            for (ip, (τ, n)) in enumerate(pts)
                l = findfirst(x -> n <= x, d); e = cis(k * τ)
                if l == 1; U[ip] += e * A[1] * R[1] * exp(-ν[1] * (d[1] - n))
                elseif l === nothing; U[ip] += e * A[nm] * exp(-ν[nm] * (n - d[nm-1]))
                else; U[ip] += e * A[l] * (exp(ν[l] * (d[l] - n)) + R[l] * exp(-ν[l] * (d[l] - n))); end
            end
        end
        U .*= W * dk / 2π; for (it, t) in enumerate(times), ip in eachindex(pts); out[ip, it] += (m == 0 ? 1 : 2) / T * real(U[ip] * cis(2π * m / T * t)) * exp(a * t); end
    end
    for (ip, (τ, n)) in enumerate(pts), (it, t) in enumerate(times); n <= d[1] && (out[ip, it] += exact2D(hypot(τ, n - ns) / c[1], t, f0, t0) / media[1].μ); end
    return out
end
"Interface through (75, 50.37 + shift), tilt θ; A below (source), B above; receivers on nodes of the coarse grid, 2 to 16 cells from Γ."
function interfaceCase(θ; shift=0.0, T=62.0)
    c0 = (75.0, 50.37 + shift); n = (sind(θ), -cosd(θ)); φ(x, z) = n[1] * (x - c0[1]) + n[2] * (z - c0[2]); src = (60.0, 72.0); zi(x) = c0[2] + (x - c0[1]) * tand(θ)
    rec = [[(x, Float64(floor(Int, zi(x)) + e)) for (x, e) in zip((56.0, 66.0, 76.0, 86.0, 96.0), (3, 6, 10, 4, 12))]; [(x, Float64(floor(Int, zi(x)) - e)) for (x, e) in zip((52.0, 60.0, 70.0, 80.0, 92.0), (3, 6, 12, 4, 2))]]
    S = Setup(150.0, 120.0, 0.1, 15.0, T, [src], rec); loc(p) = ((p[1] - src[1]) * cosd(θ) + (p[2] - src[2]) * sind(θ), φ(p...)); return S, φ, [loc(r) for r in rec], φ(src...)
end
twoMedia(D, φ, A=H_A, B=H_B) = (gridOf(D, (x, z) -> φ(x, z) <= 0 ? A.μ : B.μ), gridOf(D, (x, z) -> φ(x, z) <= 0 ? A.ρ : B.ρ))
"kind: :nitsche or :plain (one operator on the sampled model)."
function hRun(s, kind, S, φ, h; opt=NOpt(), A=H_A, B=H_B)
    D = lightDisc(efRecipe(N_EQ, s, N_Δ), S, h; C=H_C); src = gammaSource(D, S, S.src[1]); rec = [node(D, r) for r in S.rec]; g(x) = fill(x, D.g.nx, D.g.nz)
    kind === :plain && (m = twoMedia(D, φ, A, B); return D, labForward(lightSim(D, m[1]; ρ=m[2]), src; rec).traces)
    return D, marchN(nitscheSim(D, φ, (μ=g(A.μ), ρ=g(A.ρ)), (μ=g(B.μ), ρ=g(B.ρ)), s; opt).sim, src, rec)[1]
end
hTimes(D) = [(k - 1) * D.dt for k in 1:D.nt]
function interfaceTilt(θ; hs=(1.0, 0.5, 0.25))
    S, φ, pts, ns = interfaceCase(θ); f = joinpath(EF_CACHE, "stepH_$(θ).jld2"); out = isfile(f) ? JLD2.load(f, "out") : Dict{Any,Any}()
    for h in hs, (s, kind, q) in ((:OPT3w, :plain, 0), (:OPT5w, :plain, 0), (:CONVfd, :plain, 0), (:OPT3w, :nitsche, 2), (:OPT5w, :nitsche, 2), (:OPT3w, :nitsche, 4), (:OPT5w, :nitsche, 4))
        k = (s, kind, q, h); haskey(out, k) && continue; t = @elapsed (D, u) = hRun(s, kind, S, φ, h; opt=NOpt(q=max(q, 2))); x = get!(() -> layeredSH([H_A, H_B], [0.0], ns, pts, hTimes(D), 0.1, 15.0), out, (:exact, h))
        out[k] = (; u, dt=D.dt, err=norm(u - x) / norm(x), errA=norm(u[1:5, :] - x[1:5, :]) / norm(x[1:5, :]), errB=norm(u[6:end, :] - x[6:end, :]) / norm(x[6:end, :])); println(@sprintf("θ %2.0f %s %s q %d h %.2f  error %.3e  (side A %.2e, B %.2e; %.0f s)", θ, s, kind, q, h, out[k].err, out[k].errA, out[k].errB, t)); flush(stdout); jldsave(f; out)
    end
end
"Free march of nt steps from a random state in a small box: growth of |uⁿ⁺¹ - uⁿ| between step 1000 and the end (NaN: diverged)."
function smallBoxGrowth(s, θ; opt, A=H_A, B=H_B, nt=6000, C=H_C)
    S = Setup(36.0, 36.0, 0.1, 15.0, 10.0, [(5.0, 5.0)], [(5.0, 5.0)]); φ(x, z) = sind(θ) * (x - 18) - cosd(θ) * (z - 18.37); D = lightDisc(efRecipe(N_EQ, s, N_Δ), S, 1.0; C); g(x) = fill(x, D.g.nx, D.g.nz)
    T = nitscheSim(D, φ, (μ=g(A.μ), ρ=g(A.ρ)), (μ=g(B.μ), ρ=g(B.ρ)), s; opt).sim; n = length(T.free); r = marchN(T, [], Int[]; nt=nt + 2, u0=sin.(1:n) .* cos.((1:n) .^ 2))[2]; return length(r) < nt ? NaN : r[end] / r[1000]
end
function penalty(s; γs=(0.0, 1.0, 3.0, 10.0, 30.0, 100.0), θs=(0.0, 25.0))
    q = s === :OPT5w ? 4 : 2; rows = NamedTuple[]
    for θ in θs, (γ, t, terms) in [[(γ, 1.0, true) for γ in γs]; (10.0, 0.0, true); (0.0, 0.0, false)]
        S, φ, pts, ns = interfaceCase(θ); o = NOpt(; q, γ, θ=t, terms); D, u = hRun(s, :nitsche, S, φ, 1.0; opt=o); x = layeredSH([H_A, H_B], [0.0], ns, pts, hTimes(D), 0.1, 15.0)
        push!(rows, (; scheme=s, q, tilt=θ, γ, sym=t, terms, error=norm(u - x) / norm(x), growth=smallBoxGrowth(s, θ; opt=o))); r = rows[end]; println(@sprintf("penalty %s q %d θ %2.0f γ %5.0f sym %.0f terms %s  error %.3e  growth 1000->6000 %.3g", s, q, θ, γ, t, terms, r.error, r.growth)); flush(stdout)
    end
    open(io -> (println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows)), joinpath(H_OUT, "penalty_$s.csv"), "w")
end
function interfacePlot()
    X = Dict(θ => JLD2.load(joinpath(EF_CACHE, "stepH_$(θ).jld2"), "out") for θ in (0.0, 10.0, 25.0)); rows = NamedTuple[]
    for θ in (0.0, 10.0, 25.0), k in sort([k for k in keys(X[θ]) if k[1] !== :exact]; by=string); r = X[θ][k]; push!(rows, (; tilt=θ, scheme=k[1], kind=k[2], q=k[3], h=k[4], error=r.err, sideA=r.errA, sideB=r.errB)); end
    open(io -> (println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows)), joinpath(H_OUT, "interface.csv"), "w")
    fig = Figure(size=(1600, 1000)); Y = X[25.0]; e = Y[:exact, 1.0]; a = 0.9 / maximum(abs, e)
    for (j, (lab, L)) in enumerate((("without interface treatment", ((:CONVfd, :plain, 0, :red), (:OPT3w, :plain, 0, :green), (:OPT5w, :plain, 0, :blue))), ("Nitsche-OPT", ((:OPT3w, :nitsche, 2, :green), (:OPT5w, :nitsche, 4, :blue)))))
        ax = Axis(fig[1, j], title="interface tilted by 25°, h = 1 (10 points per wavelength), $lab", xlabel="time", ylabel="receiver (1-5 source side, 6-10 other side)")
        for r in axes(e, 1); lines!(ax, (0:size(e, 2)-1) .* Y[:OPT3w, :plain, 0, 1.0].dt, r .+ a .* e[r, :]; color=:black, linewidth=3.5, label="exact"); for (s, kd, q, c) in L; y = Y[s, kd, q, 1.0]; lines!(ax, (0:size(e, 2)-1) .* y.dt, r .+ a .* y.u[r, :]; color=c, linewidth=1.4, label=s === :CONVfd ? "CONV" : s === :OPT3w ? "OPT3" : "OPT5"); end; end
        axislegend(ax; unique=true, position=:lt)
    end; save(joinpath(H_OUT, "interface.png"), fig)
end
