# dev/cmbSGT/inv/coreKernel.jl   (Claude, 31 Dec 2026)   small test: PKIKP kernels of δlnVp in the outer core and the inner core, 0.5-1 Hz, and their cost
#   julia --project=. -t N dev/cmbSGT/inv/coreKernel.jl out=DIR [step=8 h=0.25 pmax=172]        ω: every `step`-th of 1/2048 Hz (8: record of 256 s)
# A vertical force at the surface, a vertical receiver (PREM + Q + TI, OPT5): u and dilatation d_l(r) from r = 10 km to the CMB (liquid: div u = ω q / λ, q = P/ω).
# Tests: (1) U continuous at the CMB; (2) for each (ω, l) the core field is ONE regular solution whatever the load, so d_l(r) / U(CMB) is the same for both load columns;
# (3) the travel-time kernel of δlnVp(r) alone, K(r) = -∫ u' δu / ∫ u'² (exact sum over l), against the ray: -2 / (v sqrt(1 - p²v²/r²)). Then the kernel in the plane of the ray.
include(joinpath(@__DIR__, "..", "env.jl")); include(joinpath(@__DIR__, "scatterKernels.jl")); using DelimitedFiles
opt = Dict(split(a, "="; limit=2) for a in ARGS); F_(k, d) = parse(Float64, get(opt, k, string(d))); O = opt["out"]; mkpath(O)
const tlen = 2048.0; const ωI = log(1e4) / tlen; const R = 6371.0; const DIST = [130.0, 135.0, 139.0, 150.0, 165.0, 170.0]
ks = collect(1024:Int(F_("step", 8)):2048); ωs = 2π .* ks ./ tlen; nk = length(ks); f = ks ./ tlen; pmax = F_("pmax", 172)
ramp(f) = f < 0.5 ? 0.0 : f < 0.6 ? 0.5 - 0.5cospi((f - 0.5) / 0.1) : f <= 0.9 ? 1.0 : f < 1.0 ? 0.5 + 0.5cospi((f - 0.9) / 0.1) : 0.0
sys = sgtSystems("PREM", "OPT5", F_("h", 0.25); nearRows=:clippedFamily); psv = sys.psv; model = sys.model
rad = [collect(10.0:2:1220); collect(1223.0:2:3479)]; nr = length(rad); λr = zeros(nr); vr = zeros(nr)
wP = sourceRadialWeights(psv, R; method=:lagrange, p=sys.p); qP = sys.an.psv; BP = BandedSystem(psv, qP)
LP = complex.(-(1 / R) .* hcat(wP.B0[:, 1], wP.B1[:, 1], wP.B0[:, 2], wP.B1[:, 2]))[BP.perm, [1, 3]]                       # U and V loads
ev0 = [radialEvaluator(psv, r; p=sys.p, side=:upper) for r in rad]; ev = [_permEvaluator(e, BP) for e in ev0]; fl = [e.fluid for e in ev0]
for (i, e) in enumerate(ev0); m = elasticMaterials(model, e.planetZone, e.ξ); λr[i] = real(m.A); vr[i] = sqrt(real(m.A) / m.ρ); end
top = _permEvaluator(radialEvaluator(psv, R; p=sys.p, side=:lower), BP); cu = _permEvaluator(radialEvaluator(psv, 3480.0; p=sys.p, side=:upper), BP); cl = _permEvaluator(radialEvaluator(psv, 3480.0; p=sys.p, side=:lower), BP); fm = _fluidMaterial(model, cl)
function dil!(d, X, j, l, ωc, ev, fl, rad, λr)
    k = sqrt(l * (l + 1.0))
    @inbounds for i in eachindex(rad)
        e = ev[i]
        if fl[i]; q = zero(ComplexF64); for n in eachindex(e.w0); q += e.w0[n] * X[e.dofs[1, n], j]; end; d[i] = ωc * q / λr[i]
        else; U, dU = _valder(e, X, 1, j); V, _ = _valder(e, X, 2, j); d[i] = dU + (2U - k * V) / rad[i]; end
    end
end
Lm = [ceil(Int, w * pmax) for w in ωs]; D = [zeros(ComplexF32, nr, L + 1) for L in Lm]; Us = [zeros(ComplexF64, L + 1) for L in Lm]; rank1 = zeros(nk); cont = zeros(ComplexF64, nk); ts = zeros(nk)
pool = Channel{Any}(Threads.nthreads()); for _ in 1:Threads.nthreads(); put!(pool, bandedWorkspace(BP, 2)); end; t0 = time()
Threads.@threads :greedy for n in nk:-1:1
    ws = take!(pool); a0 = time(); ωc = ωs[n] - im * ωI; d1 = zeros(ComplexF64, nr); d2 = similar(d1)
    for l in 0:Lm[n]
        X = _bandedSolve!(ws, BP, _operatorCoefficients(qP, ωc * R, ωs[n], l), LP, 'N'); s = loadColumns(l, 0, unitSource(:force, 1), R, 1.0)
        dil!(d1, X, 1, l, ωc, ev, fl, rad, λr); dil!(d2, X, 2, l, ωc, ev, fl, rad, λr); D[n][:, l+1] .= s[1] .* d1 .+ s[3] .* d2
        Us[n][l+1] = s[1] * _valder(top, X, 1, 1)[1] + s[3] * _valder(top, X, 1, 2)[1]
        if l == round(Int, 100ωs[n])
            u(e, j) = _valder(e, X, 1, j)[1]; cont[n] = (-_valder(cl, X, 1, 1)[2] / (fm.ρ * ωc)) / u(cu, 1); y1 = d1 ./ u(cu, 1); y2 = d2 ./ u(cu, 2); rank1[n] = norm(y1 .- y2) / norm(y1)
        end
    end
    ts[n] = time() - a0; put!(pool, ws)
end
nsys = sum(Lm .+ 1); @printf("%d systems, %d nodes, %.2f core-hours (%.3f s each), wall %.0f s\n", nsys, BP.n, sum(ts) / 3600, sum(ts) / nsys, time() - t0); flush(stdout)
@printf("(1) U liquid side / solid side at the CMB: %.6f%+.1ei (mean over ω)   (2) one solution: largest relative difference between the two loads %.1e\n", real(sum(cont) / nk), imag(sum(cont) / nk), maximum(rank1))
rp = ramp.(f); amp = 2 .* rp .* ((ks[2] - ks[1]) / tlen); tt(t) = [amp[k] * cis(ωs[k] * t) * exp(ωI * t) for k in 1:nk]
"ray of slowness p (s/rad): distance (deg), time, turning radius; PREM P speed, PKIKP"
rg = [collect(0.5:1:1221); collect(1222.0:1:6371)]; vg = [(iz = findfirst(i -> model.bottomRadius[i] <= r <= model.topRadius[i], 1:model.nzone); m = elasticMaterials(model, iz, r / R); sqrt(real(m.A) / m.ρ)) for r in rg]
"distance, time, turning radius and time below each node: exact for r / v = power of r between two nodes"
function ray(p, tab=nothing)
    Δ = T = 0.0; rt = rg[1]; for i in length(rg):-1:2
        a, b = rg[i-1] / vg[i-1], rg[i] / vg[i]; b <= p && (rt = rg[i]; break); q = log(b / a) / log(rg[i] / rg[i-1]); h(e) = e <= p ? (0.0, 0.0) : (acos(p / e) / q, sqrt(e^2 - p^2) / q)
        u, w = h(b), h(a); Δ += 2(u[1] - w[1]); T += 2(u[2] - w[2]); tab === nothing || (tab[i] = 2(u[2] - w[2])); a <= p && (rt = rg[i-1] * (p / a)^(1 / q); break)
    end; return rad2deg(Δ), T, rt
end
P = 1.0:0.02:112; rays = ray.(P); X = legendreX(maximum(Lm), DIST)[1]; out = zeros(nr, 2length(DIST)); L1(n) = round(Int, 126ωs[n]); θ2 = collect(0:0.1:360.0); is = 1:3:nr; XX = legendreX(maximum(Lm), collect(0:0.1:180.0))[1]
"radial kernel: the sum over the sphere of the two fields is exact for each l"
function depthKernel(D, G, X, λr, rad, Lm)
    nr = length(rad); K = zeros(nr, length(D))
    Threads.@threads for n in eachindex(D)
        d = D[n]; g = ComplexF64(G[n])
        for l in 0:Lm[n]; c = X[l+1] / sqrt((2l + 1) / 4π) * ltaper(l, round(Int, 0.95Lm[n]), Lm[n]); @inbounds for ir in 1:nr; K[ir, n] += 2 * λr[ir] * rad[ir]^2 * c * real(ComplexF64(d[ir, l+1])^2 * g); end; end
    end
    return vec(sum(K; dims=2))
end
function plane!(q, Q, is, λr, g, θ2, Δ); for (j, a) in enumerate(θ2); b = mod(round(Int, 10 * (a - Δ)), 3600) + 1; j1, j2 = z(j), z(b); @inbounds for m in eachindex(is); q[m, j] = 2 * λr[is[m]] * real(Q[m, j1] * Q[m, j2] * g); end; end; return q; end
z(i) = i <= 1801 ? i : 3602 - i
for (id, Δ) in enumerate(DIST)
    i = argmin([r[3] > 1221 ? 1e9 : abs(r[1] - Δ) for r in rays]); T, rt, p = rays[i][2], rays[i][3], P[i]
    us = [sum(ltaper(l, L1(n), Lm[n]) * Us[n][l+1] * X[l+1, id] for l in 0:Lm[n]) for n in 1:nk]; τ = T .+ (-8:0.05:8)
    env = [abs(sum(us .* tt(t))) for t in τ]; ip = argmax(env .* (abs.(τ .- T) .< 3)); tp = τ[ip]; tw = tp .+ (-3:0.05:3); wt = win.(tw .- tp, -2.0, 2.0); wt = [clamp(1.5 - abs(t - tp) / 2, 0, 1) for t in tw]
    B = [tt(t) for t in tw]; ud = [real(sum(im .* (ωs .- im * ωI) .* us .* b)) for b in B]; nrm = sum(ud .^ 2 .* wt); G = sum(ud[q] * wt[q] .* B[q] for q in eachindex(tw)) ./ nrm      # K = -Re Σ_k δu_k G_k
    κ = depthKernel(D, G, view(X, :, id), λr, rad, Lm)
    ex = [r <= rt + 1 ? 0.0 : -2 / (v * sqrt(max(1e-6, 1 - (p * v / r)^2))) for (r, v) in zip(rad, vr)]; out[:, 2id-1] = κ; out[:, 2id] = ex; ic = rad .< 1221.5
    tb = zeros(length(rg)); ray(p, tb); tic = sum(tb[rg .<= 1222]); toc = sum(tb[1222 .< rg .<= 3480])
    @printf("(3) %.0f deg: PKIKP %.1f s, peak at %+.2f s, turning radius %.0f km. Time in the inner core %.1f s, kernel %.1f s; outer core %.1f s, kernel %.1f s\n", Δ, T, tp - T, rt, tic, -2sum(κ[ic]), toc, -2sum(κ[.!ic])); flush(stdout)
    if Δ in (135.0, 165.0)
        K = zeros(Float64, length(is), length(θ2)); lk = ReentrantLock()
        Threads.@threads for n in 1:nk; w = [ltaper(l, round(Int, 0.95Lm[n]), Lm[n]) for l in 0:Lm[n]]; H = ComplexF64.(D[n][is, :]) .* w'; Q = zeros(ComplexF64, length(is), 1801); realmul!(Q, H, XX[1:Lm[n]+1, :])
            q = plane!(zeros(length(is), length(θ2)), Q, is, λr, G[n], θ2, Δ)
            lock(lk) do; K .+= q; end; end
        open(io -> write(io, Float32.(K)), joinpath(O, "plane_$(round(Int, Δ)).bin", ), "w")
    end
end
writedlm(joinpath(O, "depthKernel.csv"), [rad out], ','); writedlm(joinpath(O, "planeRadii.csv"), rad[is], ',')
@printf("storage of one solution per (ω, l): %.1f GB for 0.5-1 Hz, every 2nd frequency, single precision, %d radii\n", 8 * nr * sum(ceil(Int, 2π * k / tlen * pmax) + 1 for k in 1024:2:2048) / 1e9, nr)
