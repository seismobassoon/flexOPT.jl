# dev/japanTrench_nov2026/stages/f_series.jl
# Spectra of f_solve.jl -> time series with the names the time-domain figures
# use (surfaceTimes, surfaceU, snapTimes, secEW, secNS, sheet), so
# step3_common.jl / step3_figures.jl / step4_movie.jl work unchanged:
#   u(t) = e^{ω_I t} 2Δf Re Σ_k U(ω̃_k) e^{2πi f_k t}

"time series (…, nt) from spectra (…, nFreq) of freqResult at `times`"
function freqToTime(spec, times; fr=freqResult)
    fl = fr["freqs"]
    nF = length(fl)
    E = [cis(2π * fl[k] * t) for k in 1:nF, t in times]
    flat = reshape(ComplexF64.(spec), :, nF)
    out = real.(flat * E) .* (2 / fr["window"]) .* exp.(fr["omegaI"] .* times)'
    return reshape(Float32.(out), size(spec)[1:end-1]..., length(times))
end

surfaceTimes = collect(0.0:traceSampling:duration)
snapTimes = collect(0.0:snapshotEvery:duration)
surfaceU = freqToTime(freqResult["specSurface"], surfaceTimes)
secEW = freqToTime(freqResult["specEW"], snapTimes)
secNS = freqToTime(freqResult["specNS"], snapTimes)
sheet = freqResult["sheet"]
@printf("frequency-domain series: max |u| on the rock top %.2e m\n", maximum(abs, surfaceU))
