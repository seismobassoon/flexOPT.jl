# dev/spherical25D_dec2026/xcorr_sb11.jl -- delay sb11 − PREM by cross-correlation (2 Jan 2027): 2–20 mHz, window ±120 s around the PREM max, lags ±40 s, parabolic refinement. Run: DDIR=$PWD SB11_MS="0 1 2" julia --project=../.. xcorr_sb11.jl
include_string(Main, join(readlines(joinpath(ENV["DDIR"], "compareB_sb11.jl"))[6:24], "\n"))
vel(t2, U) = (V = zeros(size(U)); V[2:end-1, :] .= (U[3:end, :] .- U[1:end-2, :]) ./ (t2[3:end] .- t2[1:end-2]); V)
ts = collect(2.0:1.0:Tmax)
for D in (P, S), m in ms, k in ("ur", "uθ", "uφ"); D[m][k] = resample(D[m]["ts"], D[m][k], ts); end
bw = digitalfilter(Bandpass(f1, f2), Butterworth(4); fs = 1.0)
keysU = ("ur", "uθ", "uφ"); comps = ("v_r", "v_θ", "v_φ"); ang(m, c) = c == 3 ? sin(m * φ) : cos(m * φ)
trace(D, c, mset) = filt(bw, sum(ang(m, c) .* vel(ts, D[m][keysU[c]]) for m in mset))
function delay(p, s; half = 120, maxlag = 40)
    i0 = argmax(abs.(p)); w = max(1, i0 - half):min(length(p), i0 + half)
    best = (-Inf, 0)
    for L in -maxlag:maxlag
        ws = w .+ L; (first(ws) < 1 || last(ws) > length(s)) && continue
        c = dot(p[w], s[ws]) / (norm(p[w]) * norm(s[ws])); c > best[1] && (best = (c, L))
    end
    c0, L = best; cm = dot(p[w], s[w .+ L .- 1]) / (norm(p[w]) * norm(s[w .+ L .- 1])); cp = dot(p[w], s[w .+ L .+ 1]) / (norm(p[w]) * norm(s[w .+ L .+ 1]))
    δ = 0.5 * (cm - cp) / (cm - 2c0 + cp)
    return L + δ, c0, ts[i0]
end
for (lab, mset) in (("m=0+1+2", (0, 1, 2)), ("m=0", (0,)))
    println("== ", lab)
    for c in 1:3
        (lab == "m=0" && c == 3) && continue
        Xp = trace(P, c, mset); Xs = trace(S, c, mset)
        for th in (30.0, 45.0, 60.0, 75.0)
            j = findfirst(==(th), θd); d, cc, tpk = delay(Xp[:, j], Xs[:, j])
            @printf("%-4s %5.0f°  t_peak %6.0f s  delay %+6.1f s  corr %.3f\n", comps[c], th, tpk, d, cc)
        end
    end
end
