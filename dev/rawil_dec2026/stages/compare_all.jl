# dev/rawil_dec2026/stages/compare_all.jl -- flexOPT (cut, zigzag) vs SPECFEM3D (same medium) vs SeismicWavePC (A, B)
#
# All traces low-passed with the zero-phase Butterworth of compare.jl at FC_COMPARE, raw
# amplitudes. Misfit = |u - u_ref|₂ / |u_ref|₂, peak ratio, lag of the largest cross-correlation
# (±2 s), medians over the stations, horizontal and vertical. Two references: SPECFEM3D on
# flexOPT's medium (tests the numerics) and A (SeismicWavePC on the fine model: medium + numerics).

fc = FC_COMPARE[rawilCase]
function readTracesDir(dir)
    nt, nc, ns = parse.(Int, split(readline(joinpath(dir, "shape.txt"))))
    (t=read!(joinpath(dir, "time.f64"), zeros(nt)), v=read!(joinpath(dir, "velocity.f64"), zeros(nt, nc, ns)),
     names=filter(!isempty, readlines(joinpath(dir, "names.txt"))))
end
function butter4c!(v, fc, dt)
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
    v
end
lowpassC(y, dt) = reverse!(butter4c!(reverse!(butter4c!(Float64.(y), fc, dt)), fc, dt))
interpC(ts, y, t) = [begin
    k = clamp(searchsortedlast(ts, τ), 1, length(ts) - 1)
    w = clamp((τ - ts[k]) / (ts[k+1] - ts[k]), 0, 1)
    (1 - w) * y[k] + w * y[k+1]
end for τ in t]

runs = Dict{String,Any}()
runs["A rectilinear (SeismicWavePC, fine model)"] = references[REFERENCE_RUNS[1]]
runs["B curvilinear (SeismicWavePC, fine model)"] = references[REFERENCE_RUNS[2]]
for g in ("cut", "zigzag")
    d = joinpath(DEV_OUTPUT_DIR[], "step3_$(rawilCase)_$(g)", "traces")
    isdir(d) ? (runs["flexOPT OPT3 $(g)"] = readTracesDir(d)) : @warn "no flexOPT $g traces ($d): run step2/step3 with RAWIL_GEOMETRY=$g"
end
sfDirs = filter(d -> startswith(d, "specfem3d_$(rawilCase)_"), readdir(DEV_OUTPUT_DIR[]))
isempty(sfDirs) && error("no SPECFEM3D traces in $(DEV_OUTPUT_DIR[]): run the step specfem first")
sfName = last(sort(sfDirs))
runs["SPECFEM3D (same medium as flexOPT)"] = readTracesDir(joinpath(DEV_OUTPUT_DIR[], sfName, "traces"))
println("SPECFEM3D run: ", sfName)

tC = collect(0:0.02:duration)
filtered = Dict(name => [lowpassC(interpC(r.t, r.v[:, c, findfirst(==(stationNames[s]), r.names)], tC), 0.02)
                         for c in 1:3, s in 1:nStations] for (name, r) in runs)
function stats(name, refName)
    rows = NamedTuple[]
    m = round(Int, 2 / 0.02)
    for s in 1:nStations, c in 1:3
        a, b = filtered[refName][c, s], filtered[name][c, s]
        cc = [sum(a[max(1, 1 - k):min(end, end - k)] .* b[max(1, 1 + k):min(end, end + k)]) for k in -m:m]
        push!(rows, (c=c, peak=maximum(abs, b) / maximum(abs, a), misfit=norm(b .- a) / norm(a), lag=(argmax(cc) - m - 1) * 0.02))
    end
    rows
end
order3 = ["SPECFEM3D (same medium as flexOPT)", "flexOPT OPT3 cut", "flexOPT OPT3 zigzag",
          "A rectilinear (SeismicWavePC, fine model)", "B curvilinear (SeismicWavePC, fine model)"]
order3 = filter(in(keys(runs)), order3)
tableFile = joinpath(DEV_OUTPUT_DIR[], "compare_$(rawilCase)_fc$(fc).txt")
open(tableFile, "w") do io
    for refName in ("SPECFEM3D (same medium as flexOPT)", "A rectilinear (SeismicWavePC, fine model)")
        for out in (stdout, io)
            @printf(out, "\nreference: %s, low-pass %.2f Hz, medians over %d stations\n", refName, fc, nStations)
            @printf(out, "%-44s %-10s %8s %8s %8s\n", "run", "comps", "peak", "misfit", "lag (s)")
        end
        for name in order3
            name == refName && continue
            rows = stats(name, refName)
            for (label, comps) in (("horizontal", (1, 2)), ("vertical", (3,)))
                sel = filter(r -> r.c in comps, rows)
                for out in (stdout, io)
                    @printf(out, "%-44s %-10s %8.3f %8.3f %8.2f\n", name, label, median([r.peak for r in sel]),
                        median([r.misfit for r in sel]), median([r.lag for r in sel]))
                end
            end
        end
    end
end
println("table -> ", tableFile)

# ---- wiggles: A black, SPECFEM3D green, flexOPT cut red, zigzag orange dashed; one scale per component
style = Dict("A rectilinear (SeismicWavePC, fine model)" => (color=:black, linestyle=:solid, linewidth=1.3),
    "SPECFEM3D (same medium as flexOPT)" => (color=:green3, linestyle=:solid, linewidth=1.3),
    "flexOPT OPT3 cut" => (color=:red, linestyle=:solid, linewidth=1.0),
    "flexOPT OPT3 zigzag" => (color=:darkorange, linestyle=:dash, linewidth=1.0))
dist = hypot.(stationE .- srcE, stationN .- srcN)
order = sortperm(dist)
fig = Figure(size=(1800, 1600))
for c in 1:3
    ax = Axis(fig[1, c]; xlabel="time (s)", yticks=(1:nStations, [@sprintf("%s %.0f km", stationNames[s], dist[s]) for s in order]),
        yticklabelsize=9, title=@sprintf("v_%s, low-pass %.2f Hz (zero phase), common scale", ("x east", "y north", "z up")[c], fc))
    peak = maximum(maximum(abs, filtered["SPECFEM3D (same medium as flexOPT)"][c, s]) for s in 1:nStations)
    for name in keys(style)
        haskey(filtered, name) || continue
        for (row, s) in enumerate(order)
            lines!(ax, tC, row .+ (0.9 / peak) .* filtered[name][c, s]; style[name]..., label=(row == 1 ? name : nothing))
        end
    end
    xlims!(ax, 0, duration); ylims!(ax, 0, nStations + 1)
    c == 3 && axislegend(ax; position=:rb, framevisible=true, labelsize=10)
end
devSave(fig, "compare_$(rawilCase)_fc$(fc)")
