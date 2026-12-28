# dev/spherical25D_dec2026/mt_diag_bands.jl -- why the thrust check (τ 15, dx 25, σ = 1 cell) gave L2 0.34: per part and per band, cached files only (20 Dec 2026)
using JLD2, LinearAlgebra, DSP, Printf
dir = "data/dev/spherical25D_dec2026"; ref = JLD2.load(joinpath(dir, "ref1D_mt_d590.jld2"))
d0 = JLD2.load(joinpath(dir, "mt_time_m0_dx25.0_G1.0_d590_tau15.0_T2500.0.jld2")); d2 = JLD2.load(joinpath(dir, "mt_time_m2_dx25.0_G1.0_d590_tau15.0_T2500.0.jld2"))
ts = d0["ts"]; τs = 15.0; t0 = 60.0
G(ω) = τs * sqrt(π) * exp(-(ω * τs / 2)^2 - im * ω * t0)
interpRows(t2, U, t) = reduce(vcat, permutedims.([begin k = clamp(searchsortedlast(t2, τ), 1, length(t2) - 1); a = (τ - t2[k]) / (t2[k+1] - t2[k]); (1 - a) .* U[k, :] .+ a .* U[k+1, :] end for τ in t]))
ur2 = interpRows(d2["ts"], d2["ur"], ts); ut2 = interpRows(d2["ts"], d2["uθ"], ts)
function series(r, U, tt; taper = 0.2)
    nω = length(r.ω); w = ones(nω); k0 = floor(Int, (1 - taper) * (nω - 1))
    for k in k0:nω-1; w[k+1] = 0.5 * (1 + cos(π * (k - k0) / max(1, nω - 1 - k0))); end
    V = U .* [G(ω - im * r.ωI) for ω in r.ω]; Δω = 2π / r.tlen
    [(0.5 * real(w[1] * V[1, ir]) + sum(real(w[k] * V[k, ir] * cis(r.ω[k] * t)) for k in 2:nω)) * Δω / π * exp(r.ωI * t) for t in tt, ir in 1:size(V, 2)]
end
println(keys(ref)); rT, r0 = ref["thrust"], ref["thrust_m0"]
println("ref fields: ", keys(rT), "  θ: ", rT.θdeg[1:3], "…  fmax ", maximum(rT.ω)/2π)
aT_r = series(rT, rT.ur, ts); aT_t = series(rT, rT.uθ, ts); a0_r = series(r0, r0.ur, ts); a0_t = series(r0, r0.uθ, ts)
a2_r = aT_r .- a0_r; a2_t = aT_t .- a0_t
win = ts .<= 1500; rel(x, y) = norm(x[win, :] .- y[win, :]) / norm(y[win, :])
@printf("m0: u_r %.3f u_θ %.3f | m2: u_r %.3f u_θ %.3f (sign flipped: %.3f %.3f) | ratio ‖m2‖/‖ref m2‖ u_r %.3f\n",
    rel(d0["ur"], a0_r), rel(d0["uθ"], a0_t), rel(ur2, a2_r), rel(ut2, a2_t), rel(-ur2, a2_r), rel(-ut2, a2_t), norm(ur2[win,:]) / norm(a2_r[win,:]))
for j in (1, 4, 8, 12)
    @printf("  θ %5.0f: corr m2 u_r %.3f, amp ratio %.3f\n", rT.θdeg[j], dot(ur2[win,j], a2_r[win,j]) / (norm(ur2[win,j]) * norm(a2_r[win,j])), norm(ur2[win,j]) / norm(a2_r[win,j]))
end
dt = ts[2] - ts[1]; bw = digitalfilter(Bandpass(2e-3, 20e-3), Butterworth(4); fs = 1 / dt)
F(U) = hcat([filt(bw, U[:, j]) for j in 1:size(U, 2)]...)
@printf("filtered 2–20 mHz (displacement): thrust u_r %.3f u_θ %.3f; m0 u_r %.3f; m2 u_r %.3f\n",
    rel(F(d0["ur"] .+ ur2), F(aT_r)), rel(F(d0["uθ"] .+ ut2), F(aT_t)), rel(F(d0["ur"]), F(a0_r)), rel(F(ur2), F(a2_r)))
for (f1, f2) in ((2e-3, 6e-3), (2e-3, 10e-3), (10e-3, 20e-3), (20e-3, 40e-3))
    b = digitalfilter(Bandpass(f1, f2), Butterworth(4); fs = 1 / dt); Fb(U) = hcat([filt(b, U[:, j]) for j in 1:size(U, 2)]...)
    x = Fb(d0["ur"] .+ ur2); y = Fb(aT_r)
    @printf("band %4.0f–%4.0f mHz: thrust u_r L2 %.3f, amplitude ratio %.3f, m0 alone ratio %.3f\n", 1e3f1, 1e3f2, rel(x, y), norm(x[win,:]) / norm(y[win,:]), norm(Fb(d0["ur"])[win,:]) / norm(Fb(a0_r)[win,:]))
end
