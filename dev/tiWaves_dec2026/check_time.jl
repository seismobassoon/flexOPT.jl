# Time marching, 2-D P-SV, tilted TI medium: elastic and viscoelastic (L = 2), OPT3.
# Reference: exact in space (each Fourier mode of a periodic box) and RK4 with a small step in time,
# written directly from ρ ü = ∇·σ, σ = C:ε(u) - Σ D^l:ε(w^l), ẇ^l = ω_l (u - w^l).
# usage: julia check_time.jl <points per wavelength of the slowest wave at f0>
include(joinpath(@__DIR__, "env.jl"))
include(joinpath(@__DIR__, "memoryMarch.jl"))
const G = length(ARGS) > 0 ? parse(Float64, ARGS[1]) : 8.0
const base = (A=9.0, C=6.0, F=1.8, L=1.6, N=2.6); const ax = (sind(20), 0.0, cosd(20)); const Q = 30.0; const Lm = 2
const Vmin = sqrt(1.6); const Vmax = 3.0
const f0 = 1.0; const h = Vmin / f0 / G; const dt = 0.3h / Vmax   # physical units, ρ = 1
const t0 = 1.2 / f0; const T = 3.2; const Nt = round(Int, T / dt)
const half = Vmax * 1.05 * (T - 0.3t0) / 1.0
const n = 2 * ceil(Int, 0.62half / h) + 1   # waves reach the edge only at the end
const band = (0.3, 3.0)
const rates = relaxationRates(Lm, band...); const y = relaxationWeights(Q, rates, band...)
const yields = [map(M -> yl * M, base) for yl in y]
ricker(t) = (a = (π * f0 * (t - t0))^2; (1 - 2a) * exp(-a))
const width = 0.12 * Vmin / f0 * 2   # Gaussian source, physical width
const dirF = (0.6, 0.8)
const receivers = [(0.9, 0.5), (0.2, 1.2), (-1.0, 0.7)]
const c0 = (n + 1) ÷ 2
const recNodes = [(round(Int, r[1] / h), round(Int, r[2] / h)) for r in receivers]
@printf("G = %.0f, h = %.4f, dt = %.5f, %d² nodes, %d steps\n", G, h, dt, n, Nt)

function march(visco; scheme=:direct)
    name = visco ? "2DviscoelasticPSVTimeAnisoL$(Lm)Hetero" : "2DelasticPSVTimeAnisoHetero"
    rec, ch = tiRecipe(name)
    s = (dt / h)^2; full(M) = fill(M * s, n, n)
    kw = visco ? (yields=[map(full, d) for d in yields], rates=rates .* dt) : (;)
    models = tiModels(ch.vars; map(full, base)..., axis=ax, inertia=ones(n, n), kw...)
    tA = @elapsed lin = tiAssemble(rec, models)
    src = zeros(lin.NforcePoints, lin.NForceField, Nt + 2)
    for k in 1:Nt+2, j in 1:n, i in 1:n
        r2 = ((i - c0)^2 + (j - c0)^2) * h^2
        r2 < (6width)^2 || continue
        a = ricker((k - 2) * dt) * exp(-r2 / 2width^2) * dt^2
        src[i+n*(j-1), 1, k] = a * dirF[1]; src[i+n*(j-1), 2, k] = a * dirF[2]
    end
    # history: one level per step; output k ↔ time (k-1) dt with the source time axis above
    tM = @elapsed r = propagateLinearSystem(lin, Nt, dt; sourceFull=src, scheme=:direct, blowup_limit=1e6)
    @printf("  %-12s %d unknowns per node, assembly %.1f s, implicit march %.1f s, max|u| %.2e\n",
        visco ? "viscoelastic" : "elastic", lin.NField, tA, tM, maximum(abs, r.history))
    if visco      # explicit march with the memory variables eliminated, against the implicit one
        for (st, nc) in ((:predictor, 2), (:predictor, 4), (:extrapolated, 2))
            tE = @elapsed e = memoryMarch(lin, 2, rates .* dt, Nt; sourceFull=src, corrections=nc, start=st)
            d = reshape(e, n, n, 2, :) .- r.history[:, :, 1:2, :]
            @printf("  explicit (%s, %d corrections): %.1f s, difference with the implicit march %.1e\n", st, nc, tE, norm(d) / norm(r.history[:, :, 1:2, :]))
        end
        flush(stdout)
    end
    if visco      # long run after the source: no growth allowed
        r2 = propagateLinearSystem(lin, 4Nt, dt; sourceFull=cat(src, zeros(size(src, 1), size(src, 2), 3Nt); dims=3), output_stride=Nt)
        println("  long run, max|u| at T, 2T, 3T, 4T (reflecting box): ", [round(maximum(abs, r2.history[:, :, :, q]); sigdigits=3) for q in 2:5])
    end
    H = r.history
    lin, [H[c0+a, c0+b, c, k] for (a, b) in recNodes, c in 1:2, k in 1:size(H, 4)]
end

"Exact in space: modes of a periodic box, RK4 in time (sub-steps of dt/3)."
function reference(visco; box=2.6half, m=150)
    κs = 2π / box .* (-m:m)
    cu = tiVoigt(base..., ax); Lq = visco ? Lm : 0
    out = zeros(length(recNodes), 2, Nt + 1)
    lk = [ReentrantLock()]
    Threads.@threads for kx in κs
        loc = zeros(length(recNodes), 2, Nt + 1)
        for kz in κs
            g = 2π * width^2 * exp(-(kx^2 + kz^2) * width^2 / 2) / box^2
            g < 1e-9 * width^2 / box^2 && continue
            Γ = christoffel(cu, (kx, 0.0, kz))[[1, 3], [1, 3]]
            a11, a12, a22 = Γ[1, 1], Γ[1, 2], Γ[2, 2]
            st = zeros(4 + 2Lq); k1 = similar(st); k2 = similar(st); k3 = similar(st); k4 = similar(st); tmp = similar(st)
            rhs!(d, s, t) = begin
                e1, e2 = s[1], s[2]
                for l in 1:Lq
                    e1 -= y[l] * s[3+2l]; e2 -= y[l] * s[4+2l]
                    d[3+2l] = rates[l] * (s[1] - s[3+2l]); d[4+2l] = rates[l] * (s[2] - s[4+2l])
                end
                d[1] = s[3]; d[2] = s[4]
                r = ricker(t)
                d[3] = -(a11 * e1 + a12 * e2) + r * dirF[1]
                d[4] = -(a12 * e1 + a22 * e2) + r * dirF[2]
            end
            sub = max(1, ceil(Int, dt * Vmax * hypot(kx, kz) / 0.25)); τ = dt / sub
            ph = [cos(kx * a * h + kz * b * h) for (a, b) in recNodes]
            for k in 1:Nt
                for q in 0:sub-1
                    t = (k - 1) * dt + q * τ
                    rhs!(k1, st, t)
                    @. tmp = st + τ / 2 * k1; rhs!(k2, tmp, t + τ / 2)
                    @. tmp = st + τ / 2 * k2; rhs!(k3, tmp, t + τ / 2)
                    @. tmp = st + τ * k3; rhs!(k4, tmp, t + τ)
                    @. st += τ / 6 * (k1 + 2k2 + 2k3 + k4)
                end
                for q in eachindex(ph)
                    loc[q, 1, k+1] += g * ph[q] * st[1]; loc[q, 2, k+1] += g * ph[q] * st[2]
                end
            end
        end
        lock(lk[1]) do; out .+= loc; end
    end
    out
end

traces = Dict{String,Any}()
for visco in (false, true)
    _, num = march(visco)
    tR = @elapsed ref = reference(visco)
    err = norm(num .- ref) / norm(ref)
    flush(stdout)
    traces[visco ? "visco" : "elastic"] = (num=num, ref=ref)
    @printf("  %-12s relative trace error vs exact: %.3e   (reference %.0f s)\n", visco ? "viscoelastic" : "elastic", err, tR)
end
@printf("  effect of attenuation on the exact traces: %.2f\n", norm(traces["visco"].ref .- traces["elastic"].ref) / norm(traces["elastic"].ref))
using DelimitedFiles
for (key, v) in traces
    writedlm(joinpath(mkpath(joinpath(@__DIR__, "outputs")), "traces_$(key)_G$(Int(G)).txt"),
        hcat((0:Nt) .* dt, reshape(permutedims(v.num, (3, 1, 2)), Nt + 1, :), reshape(permutedims(v.ref, (3, 1, 2)), Nt + 1, :)))
end
