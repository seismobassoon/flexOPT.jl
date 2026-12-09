# dev/rawil_dec2026/stages/step3_traces.jl
# Ground velocity at the stations, written for benchmark/compare.jl, and wiggle
# record sections against the SeismicWavePC references A (rectilinear) and
# B (curvilinear), all low-passed with the same zero-phase filter, raw amplitudes.

fc = FC_COMPARE[rawilCase]
# ---- velocity: centred difference of the displacement (one-sided at the ends)
dtS = stationTimes[2] - stationTimes[1]
nS = length(stationTimes)
vel = similar(stationU)
if SOURCE_KIND == "rate"                           # source stf = dMt/dt: the marched field is already the velocity
    vel .= stationU
else for s in 1:nStations, c in 1:3
    u_ = @view stationU[:, c, s]
    vel[1, c, s] = (u_[2] - u_[1]) / dtS
    vel[nS, c, s] = (u_[nS] - u_[nS-1]) / dtS
    for n in 2:nS-1
        vel[n, c, s] = (u_[n+1] - u_[n-1]) / (2dtS)
    end
end end
"Linear interpolation of samples y(ts) onto t (held at the ends)."
function interpTrace(ts, y, t)
    map(t) do τ
        k = clamp(searchsortedlast(ts, τ), 1, length(ts) - 1)
        w = clamp((τ - ts[k]) / (ts[k+1] - ts[k]), 0, 1)
        (1 - w) * y[k] + w * y[k+1]
    end
end
outTimes = collect(0:OUTPUT_DT:stationTimes[end] + 1e-9)
velOut = zeros(length(outTimes), 3, nStations)
for s in 1:nStations, c in 1:3
    velOut[:, c, s] .= interpTrace(stationTimes, view(vel, :, c, s), outTimes)
end

# ---- traces for compare.jl (raw binary; bridge/toNetCDF.jl makes the .nc)
tracesDir = joinpath(DEV_OUTPUT_DIR[], DEV_STEP[], "traces")
mkpath(tracesDir)
write(joinpath(tracesDir, "time.f64"), outTimes)
write(joinpath(tracesDir, "velocity.f64"), velOut)
open(io -> foreach(n -> println(io, n), stationNames), joinpath(tracesDir, "names.txt"), "w")
open(io -> println(io, join(size(velOut), " ")), joinpath(tracesDir, "shape.txt"), "w")
open(joinpath(tracesDir, "run_info.txt"), "w") do io
    println(io, "case $rawilCase, free surface $(optResult["geometry"]) ($(optResult["scheme"]), chain of dev/cutCells/run3D.jl), dx = dy = dz = $dxKm km, dt = $dtOPT s, $(length(stationTimes)-1) steps, Cerjan $cerjanCells cells outside")
    println(io, "timings (s): ", optResult["timings"])
    haskey(optResult, "peakRSS_GB") && println(io, "peak memory (maxrss of the step2 process): ", round(optResult["peakRSS_GB"]; digits=1), " GB")
end
println("traces -> ", tracesDir)
ncName = "flexopt_$(rawilLabel).nc"
println("""
next, in ValaisRawilWaves:
  julia +1.13 --project=. $(joinpath(@__DIR__, "..", "bridge", "toNetCDF.jl")) $tracesDir output/$ncName
  julia +1.13 --project=. benchmark/compare.jl benchmark/reference/gh200_1hz_full_v2.nc output/$ncName $fc output/compare_flexopt_$(rawilLabel)_A.csv
  julia +1.13 --project=. benchmark/compare.jl benchmark/reference/cv_gh200_1hz_full.nc output/$ncName $fc output/compare_flexopt_$(rawilLabel)_B.csv""")

# ---- the same filter as compare.jl: 4th-order Butterworth, forward and backward
function butter4!(v, fc, dt)
    K = tan(π * fc * dt)
    for Q in (1 / (2cos(π / 8)), 1 / (2cos(3π / 8)))
        nrm = 1 / (1 + K / Q + K^2)
        b0 = K^2 * nrm; b1 = 2b0; a1 = 2(K^2 - 1) * nrm; a2 = (1 - K / Q + K^2) * nrm
        z1 = z2 = 0.0
        for i in eachindex(v)
            x = v[i]; y = b0 * x + z1
            z1 = b1 * x - a1 * y + z2; z2 = b0 * x - a2 * y
            v[i] = y
        end
    end
    return v
end
lowpass(y, dt) = reverse!(butter4!(reverse!(butter4!(Float64.(y), fc, dt)), fc, dt))

# ---- quick look at the misfit (compare.jl is the official number)
traceSets = Dict{String,Any}()
for (run, ref) in references
    tRef = ref.t
    dtRef = tRef[2] - tRef[1]
    rows = NamedTuple[]
    for (s, name) in enumerate(stationNames)
        r = findfirst(==(name), ref.names)
        isnothing(r) && continue
        for c in 1:3
            a = lowpass(ref.v[:, c, r], dtRef)
            b = lowpass(interpTrace(outTimes, view(velOut, :, c, s), tRef), dtRef)
            push!(rows, (c=c, peak=maximum(abs, b) / maximum(abs, a), misfit=norm(b .- a) / norm(a)))
        end
    end
    traceSets[run] = rows
    for (label, comps) in (("horizontal", (1, 2)), ("vertical", (3,)))
        sel = filter(r -> r.c in comps, rows)
        @printf("flexOPT vs %-18s at %.2f Hz, %-10s: median peak ratio %.3f, median misfit %.3f (%d traces)\n",
            run, fc, label, median([r.peak for r in sel]), median([r.misfit for r in sel]), length(sel))
    end
end

# ---- wiggle record sections: one panel per component, stations sorted by distance
dist = hypot.(stationE .- srcE, stationN .- srcN)
order = sortperm(dist)
refA = get(references, REFERENCE_RUNS[1], nothing)
refB = get(references, REFERENCE_RUNS[2], nothing)
tMaxPlot = min(40.0, outTimes[end])
fig = Figure(size=(1700, 1500))
for c in 1:3
    ax = Axis(fig[1, c]; xlabel="time (s)", yticks=(1:nStations, [@sprintf("%s %.0f km", stationNames[s], dist[s]) for s in order]),
        title=@sprintf("v_%s, low-pass %.2f Hz (zero phase), common scale", ("x east", "y north", "z up")[c], fc),
        yticklabelsize=9)
    # one scale per component: the largest |A| (raw amplitudes, no per-trace normalisation)
    tracesA = Dict{Int,Vector{Float64}}(); tracesB = Dict{Int,Vector{Float64}}(); tracesO = Dict{Int,Vector{Float64}}()
    for s in order
        tracesO[s] = lowpass(view(velOut, :, c, s), OUTPUT_DT)
        for (ref, store) in ((refA, tracesA), (refB, tracesB))
            isnothing(ref) && continue
            r = findfirst(==(stationNames[s]), ref.names)
            isnothing(r) || (store[s] = lowpass(ref.v[:, c, r], ref.t[2] - ref.t[1]))
        end
    end
    peak = maximum(maximum(abs, v) for v in values(isempty(tracesA) ? tracesO : tracesA))
    gain = 0.9 / peak
    for (row, s) in enumerate(order)
        haskey(tracesA, s) && lines!(ax, refA.t, row .+ gain .* tracesA[s]; color=:black, linewidth=1.2,
            label=(row == 1 ? "A rectilinear (SeismicWavePC)" : nothing))
        haskey(tracesB, s) && lines!(ax, refB.t, row .+ gain .* tracesB[s]; color=:dodgerblue, linewidth=1.0, linestyle=:dash,
            label=(row == 1 ? "B curvilinear (SeismicWavePC)" : nothing))
        lines!(ax, outTimes, row .+ gain .* tracesO[s]; color=:red, linewidth=1.0,
            label=(row == 1 ? @sprintf("flexOPT %s %s, dx = %.1f km", optResult["scheme"], optResult["geometry"], dxKm) : nothing))
    end
    xlims!(ax, 0, tMaxPlot); ylims!(ax, 0, nStations + 1)
    c == 3 && axislegend(ax; position=:rb, framevisible=true)
    @printf("component %s: scale 0.9 trace spacing = %.3e m/s\n", ("x", "y", "z")[c], peak)
end
devSave(fig, "record_section_$(rawilLabel)_fc$(fc)")
