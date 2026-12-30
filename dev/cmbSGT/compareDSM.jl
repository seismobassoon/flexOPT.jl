# dev/cmbSGT/compareDSM.jl -- surface seismograms: SGT solver (TSGT and RSGT) against classic DSM (tish + tipsv).
#   julia --project=. dev/cmbSGT/compareDSM.jl SEIS_DIR DSM_RUNS_DIR OUT_DIR [psvRun shRun]
# Raw spectra of both codes, no fitting or normalisation. Writes misfits (summary.txt), the time series and record sections.
using JLD2, LinearAlgebra, Printf, CairoMakie
seisDir, dsmDir, outDir = ARGS[1:3]; psvRun = get(ARGS, 4, "psv_re1e-05"); shRun = get(ARGS, 5, "sh_re1e-03"); mkpath(outDir)
o = load(joinpath(seisDir, "spectra.jld2"), "out"); θ = o["theta"]; ω = o["ω"]; tlen = o["tlen"]; ωI = o["ωI"]; nω = length(ω)
log_(s) = (println(s); flush(stdout); open(io -> println(io, s), joinpath(outDir, "summary.txt"), "a"))

"Sum of the ranges of one DSM run: spectra[i+1, iθ, (r, θ, φ)], NaN where a frequency is missing."
function dsmSpectra(run, part)
    U = fill(NaN + 0im, 410, length(θ), 3)
    for c in readdir(joinpath(dsmDir, run); join=true), (it, th) in enumerate(θ)
        f = joinpath(c, "o", @sprintf("%s_%03d.spc", part, round(Int, th))); isfile(f) || continue
        L = readlines(f); k = 6
        abs(parse(Float64, strip(L[2])) - tlen) < 1e-6 && abs(parse(Float64, split(L[4])[1]) - ωI) < 1e-6 * ωI || error("tlen or ω_I differs in $f")
        while k + 2 <= length(L) && !isempty(strip(L[k]))
            v = [parse.(Float64, split(L[k+j])[end-1:end]) for j in 0:2]; i = parse(Int, split(L[k])[1])
            for j in 1:3; U[i+1, it, j] = complex(v[j]...); end
            k += 3
        end
    end
    return U
end
P = dsmSpectra(psvRun, "psv"); H = dsmSpectra(shRun, "sh"); D = (P .+ H)[1:nω, :, :]
all(isfinite, D) || error("missing DSM frequencies: $(count(!isfinite, D))")
log_("our runs $(seisDir), h = $(o["h"]) km; DSM $(psvRun) + $(shRun); $(nω) frequencies up to $(round(ω[end] / 2π; digits=3)) Hz, $(length(θ)) distances")
mis(a, b) = norm(a .- b) / norm(b)
for (nm, key) in (("TSGT", "moment"), ("RSGT", "force")), (f1, f2) in ((0.0, 0.05), (0.05, 0.1), (0.1, 0.15), (0.15, 0.2))
    w = findall(x -> f1 <= x / 2π < f2, ω); isempty(w) && continue
    log_(@sprintf("%s vs DSM %.2f-%.2f Hz: L2 misfit Z %.2e  R %.2e  T %.2e", nm, f1, f2, (mis(o[key][w, :, c], D[w, :, c]) for c in 1:3)...))
end
for (a, b, part) in (("psv_re1e-04", "psv_re1e-05", "psv"), ("sh_re1e-04", "sh_re1e-03", "sh"), ("sh_re1e-03", "shquad_re1e-03", "sh"))
    A = dsmSpectra(a, part); B = dsmSpectra(b, part)
    all(isfinite, A) && all(isfinite, B) && log_(@sprintf("DSM against itself: %s vs %s, all frequencies: %.2e", a, b, mis(A[1:nω, :, :], B[1:nω, :, :])))
end

# time series: same cosine taper (0.75 fmax to fmax) for both codes; M(t) = M0 δ(t), i.e. the velocity for a moment step
fm = ω[end] / 2π; tap = [x / 2π < 0.75fm ? 1.0 : 0.5 + 0.5cos(π * (x / 2π - 0.75fm) / (0.25fm)) for x in ω]
t = collect(0.0:(tlen/2)/ceil(Int, 5fm * tlen):0.75tlen)
E = [cis(w * x) * (k == 1 ? 0.5 : 1.0) * tap[k] * 2 / tlen * exp(ωI * x) for x in t, (k, w) in enumerate(ω)]
series(U) = [real.(E * U[:, it, c]) .* 1e9 for it in eachindex(θ), c in 1:3]      # km/s -> µm/s
s1, s2, sd = series(o["moment"]), series(o["force"]), series(D)
jldsave(joinpath(outDir, "traces.jld2"); t=t, theta=θ, tsgt=s1, rsgt=s2, dsm=sd)
for c in 1:3
    e(s, it) = norm(s[it, c] .- sd[it, c]) / norm(sd[it, c])
    log_("traces $(("Z", "R", "T")[c]): relative L2 difference per distance, max over distances: TSGT $(@sprintf("%.2e", maximum(e(s1, it) for it in eachindex(θ)))), RSGT $(@sprintf("%.2e", maximum(e(s2, it) for it in eachindex(θ))))")
end
# record sections: raw amplitudes, ONE scale for all traces of a panel (clipped to 2 spacings only in the drawing)
for (name, win, dists, comps, amp) in (("ScS", (700.0, 1500.0), (10, 80), (3, 2), 1.5), ("SKS", (1200.0, 1700.0), (80, 140), (2, 1), 2.0))
    fig = Figure(size=(1500, 1000)); its = findall(x -> dists[1] <= x <= dists[2], θ); w = findall(x -> win[1] <= x <= win[2], t)
    for (ip, c) in enumerate(comps)
        med = sort([maximum(abs, sd[it, c][w]) for it in its])[(length(its)+1)÷2]; sc = 5 * amp / med
        ax = Axis(fig[1, ip]; xlabel="time (s)", ylabel="distance (deg)", title="$(name) window, $(("Z", "R", "T")[c]): one scale, $(@sprintf("%.3g", med / amp)) µm/s per 5 deg")
        clip(v) = clamp.(v .* sc, -10, 10)
        for it in its
            lines!(ax, t[w], θ[it] .+ clip(sd[it, c][w]); color=:black, linewidth=1.8)
            lines!(ax, t[w], θ[it] .+ clip(s1[it, c][w]); color=:crimson, linewidth=0.9)
            lines!(ax, t[w], θ[it] .+ clip(10 .* (s1[it, c][w] .- sd[it, c][w])); color=(:dodgerblue, 0.8), linewidth=0.7)
        end
    end
    Label(fig[0, 1:2], "PREM + Q, source 200 km, f ≤ $(round(fm; digits=2)) Hz. Black: classic DSM; red: SGT solver (TSGT); blue: 10 × difference. Raw amplitudes.")
    save(joinpath(outDir, "section_$(name).png"), fig)
end
log_("done")
