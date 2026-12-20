#!/usr/bin/env julia
#
# helpers/cmame/cost3DAnalysis.jl   (Claude-authored, 16 Dec 2026)
# 3-D cost vs accuracy, flexOPT OPT3 cut-cell (lumped explicit) vs SPECFEM3D_Cartesian, flat3D
# (homogeneous half-space, flat free surface, Gaussian distribution of point forces at 6 km depth,
# 9 receivers at 3 km and 9 at 1 km depth, 6 s).
# Reference: SPECFEM3D with 0.5 km elements (NGLL 5), 8 MPI processes.
# Error: raw waveforms, rel. L2 over the three components (u1, u2, un) per receiver,
#   sqrt(Σ|u − u_ref|²) / sqrt(Σ|u_ref|²), window per receiver as dev/cutCells/compare3D.jl (up to
#   the first possible return from flexOPT's 10-cell Cerjan layers, inner faces of the ±8 km box;
#   same window for every code), mean over the 9 receivers of a line; the
#   reference is evaluated at the times of the tested code (linear interpolation, no
#   normalisation, no time shift).
# Inputs: flexOPT results data/dev/cutCells/run3D_*.jld2 with a "cfl" (runFlex3DQueue.sh, logs in
#   outputs/cost3D/flex_dx<Δx>_cfl<c>.log with /usr/bin/time -l), SPECFEM3D traces
#   dev/cutCells/outputs/references/specfem3d_flat3D_el<size>m[_np8].jld2 (runSpecfem3DQueue.sh).
# Outputs: helpers/cmame/outputs/cost3D/cost3D_table.{csv,md}
import Pkg
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
Pkg.activate(ROOT)
using JLD2, Statistics, Printf
include(joinpath(ROOT, "dev", "cutCells", "geometryCases3D.jl"))
# ENV CMAME_CASE3D = flat3D (default) | layer3D (17 Dec 2026: low-velocity layer, runLayer3DQueue.sh)
const CASE = get(ENV, "CMAME_CASE3D", "flat3D")
const TABTAG = CASE == "flat3D" ? "" : "_$(CASE)"
"compare3D.jl windowEnd: image source in the inner faces of flexOPT's box, Ricker onset."
function windowEnd(key; case=CASE)
    g = case3DGrid(case)
    s = case3DSource(case)
    line, i = split(key, "_")
    r = case3DReceivers(case)[Symbol(line)][parse(Int, i)].r
    mirrors = [[2g.x[1] - r[1], r[2], r[3]], [2g.x[end] - r[1], r[2], r[3]],
               [r[1], 2g.y[1] - r[2], r[3]], [r[1], 2g.y[end] - r[2], r[3]],
               [r[1], r[2], 2g.z[1] - r[3]]]
    tr = minimum(sqrt(sum(abs2, m .- s)) for m in mirrors) / GC3.vp
    min(GC3.duration, tr + gc3Delay() - 1 / gc3Frequency())
end
const OUT = joinpath(@__DIR__, "outputs", "cost3D")
const REFS = joinpath(ROOT, "dev", "cutCells", "outputs", "references")
const RUNS = joinpath(ROOT, "data", "dev", "cutCells")

function at(times, v, t)
    (t < times[1] || t > times[end]) && return 0.0
    k = clamp(searchsortedlast(times, t), 1, length(times) - 1)
    w = clamp((t - times[k]) / (times[k+1] - times[k]), 0.0, 1.0)
    (1 - w) * v[k] + w * v[k+1]
end

"mean rel. L2 per line (deep, shallow), components u1, u2, un, window 0 … tEnd."
function lineErrors(times, traces, ref; tEnd=6.0)
    out = Dict{String,Float64}()
    for line in ("deep", "shallow")
        errs = Float64[]
        for ir in 1:9
            key = "$(line)_$(ir)"
            (haskey(traces, key) && haskey(ref.traces, key)) || continue
            keep = times .<= min(tEnd, windowEnd(key), ref.times[end])
            tt = times[keep]
            num = 0.0; den = 0.0
            for c in (:u1, :u2, :un)
                r = [at(ref.times, getproperty(ref.traces[key], c), t) for t in tt]
                num += sum(abs2, getproperty(traces[key], c)[keep] .- r)
                den += sum(abs2, r)
            end
            push!(errs, sqrt(num / den))
        end
        out[line] = isempty(errs) ? NaN : mean(errs)
    end
    out
end

specFile(el, np) = joinpath(REFS, "specfem3d_$(CASE)_el$(el)m" * (np > 1 ? "_np$(np)" : "") * ".jld2")
function specRef(el, np)
    f = specFile(el, np)
    isfile(f) || return nothing
    d = load(f)
    (times=d["times"], traces=d["traces"], seconds=get(d, "seconds", NaN))
end
specDir(el, np) = joinpath(ROOT, "data", "specfem3d_benchmarks", "cutcells3d_$(CASE)_el$(el)m" * (np > 1 ? "_np$(np)" : ""))
function specInfo(el, np)
    out = joinpath(specDir(el, np), "OUTPUT_FILES")
    s = isfile(joinpath(out, "output_solver.txt")) ? read(joinpath(out, "output_solver.txt"), String) : ""
    num(r) = (m = match(r, s); m === nothing ? NaN : parse(Float64, m.captures[1]))
    loop = num(r"Total elapsed time in seconds =\s*([0-9.]+)")
    nstep = num(r"Total number of simulation steps \(NSTEP\)\s*=\s*([0-9]+)")
    m = isfile(joinpath(out, "output_meshfem3D.txt")) ?
        match(r"total number of points in entire mesh[^:]*:\s*([0-9]+)", read(joinpath(out, "output_meshfem3D.txt"), String)) : nothing
    npts = m === nothing ? NaN : parse(Float64, m.captures[1])
    (; loop, nstep, npts)
end

"wall time and max RSS (GB) from /usr/bin/time -l at the end of a log."
function timeLog(file)
    isfile(file) || return (wall=NaN, rss=NaN)
    s = read(file, String)
    w = match(r"([0-9.]+) real", s); r = match(r"([0-9]+)\s+maximum resident set size", s)
    (wall=w === nothing ? NaN : parse(Float64, w.captures[1]), rss=r === nothing ? NaN : parse(Float64, r.captures[1]) / 1e9)
end

function main()
    REFEL = parse(Int, get(ENV, "CMAME_REF_EL", "500")); REFNP = REFEL == 500 ? 8 : 1   # preliminary checks
    ref = specRef(REFEL, REFNP)
    ref === nothing && error("no SPECFEM3D reference $(specFile(500, 8))")
    println("comparison windows (s): ", join([@sprintf("%s %.2f", k, windowEnd(k)) for k in sort(collect(keys(ref.traces)))], ", "))
    rows = NamedTuple[]
    for f in filter(f -> startswith(f, "run3D_") && endswith(f, ".jld2"), readdir(RUNS))
        d = load(joinpath(RUNS, f))
        d = haskey(d, "traces") ? d : first(values(d))
        (d isa AbstractDict && haskey(d, "volumeTime") && get(d, "case", "") == CASE) || continue
        prod(d["wholeShape"]) < 50_000 && continue        # --tiny / --small test boxes
        # 18 Dec 2026: matrix-free runs before the velocity sponge (no absorption) are superseded
        get(d, "matrixFree", false) && get(d, "sponge", "rows") != "velocity" && continue
        dx = d["dx"]; dt = d["dt"]; cfl = 6000 * dt / dx
        # 17 Dec 2026: OPT5 runs (near27 predictor) store "scheme"; the first one did not (file name)
        scheme = get(d, "scheme", f == "run3D_2e50d9e0.jld2" ? "OPT5" : "OPT3")
        prefix = scheme == "OPT5" ? "opt5" : "flex"
        lg = CASE == "flat3D" ? joinpath(OUT, @sprintf("%s_dx%d_cfl%s%s.log", prefix, round(Int, dx), string(round(cfl; digits=3)),
                get(d, "matrixFree", false) ? "_mf" * get(d, "device", "") : "")) :
            joinpath(OUT, @sprintf("%s_%s_dx%d_cfl%s%s%s.log", CASE, scheme, round(Int, dx), string(round(cfl; digits=3)),
                get(d, "material", "point") == "cellAverage" ? "_avg" : get(d, "material", "point") == "cellAverageHarmonic" ? "_harm" : "",
                get(d, "matrixFree", false) ? "_mf" * get(d, "device", "") : ""))
        # 20 Dec 2026: σ·n = 0 ghosts (FLEXOPT_GHOST=1): logs end in _ghost
        ghost = get(d, "boundary", "aggregation") == "ghost"
        ghost && (lg = replace(lg, r"\.log$" => "_ghost.log"))
        isfile(lg) || (lg = joinpath(OUT, "flex_dx$(round(Int, dx))_cfl$(cfl).log"))
        tl = timeLog(lg)
        amp = maximum(abs, d["traces"]["deep_3"].un)
        e = isfinite(amp) && amp < 1e3 ? lineErrors(d["times"], d["traces"], ref) : Dict("deep" => Inf, "shallow" => Inf)
        n = prod(d["wholeShape"])
        push!(rows, (; code="flexOPT $(scheme) cut-cell" * (CASE == "layer3D" ? Dict("point" => " (point material)", "cellAverage" => "", "cellAverageHarmonic" => " (harmonic)")[get(d, "material", "point")] : "") *
                (get(d, "matrixFree", false) ? " [matrix-free" * (get(d, "device", "") == "" ? "" : "/" * d["device"]) * "]" : "") *
                (ghost ? " ghosts" : ""), resolution="Δx = $(round(Int, dx)) m", h_m=dx, cfl,
            dof=3n, steps=d["steps"], threads=d["threads"],
            prep_s=d["volumeTime"] + d["geometryTime"] + d["rowsTime"] + get(d, "mfSetupTime", 0.0) + get(d, "ghostTime", 0.0), march_s=d["marchTime"],  # OPT5 rows: 52 s per configuration, 3161 s node by node
            total_s=tl.wall, maxrss_GB=tl.rss, err_deep=e["deep"], err_shallow=e["shallow"], file=f))
    end
    for (el, np) in ((2000, 1), (1000, 1), (1000, 8), (500, 8))
        r = specRef(el, np)
        r === nothing && continue
        info = specInfo(el, np)
        e = (el, np) == (REFEL, REFNP) ? Dict("deep" => 0.0, "shallow" => 0.0) : lineErrors(r.times, r.traces, ref)
        push!(rows, (; code="SPECFEM3D (NGLL 5)", resolution="element $(el / 1000) km", h_m=el / 4, cfl=NaN,
            dof=3 * info.npts, steps=info.nstep, threads=np, prep_s=r.seconds - info.loop, march_s=info.loop,
            total_s=r.seconds, maxrss_GB=NaN, err_deep=e["deep"], err_shallow=e["shallow"], file=basename(specFile(el, np))))
    end
    sort!(rows; by=r -> (r.code, -r.h_m, r.threads, r.cfl))
    names = collect(keys(first(rows)))
    open(joinpath(OUT, "cost3D_table$(TABTAG).csv"), "w") do io
        println(io, join(names, ","))
        foreach(r -> println(io, join([string(getproperty(r, k)) for k in names], ",")), rows)
    end
    f1(x) = isfinite(x) ? @sprintf("%.1f", x) : "–"
    pct(x) = isfinite(x) ? @sprintf("%.2f %%", 100x) : (isinf(x) ? "unstable" : "–")
    io = IOBuffer()
    println(io, "| code | resolution | CFL | DOF | steps | threads/procs | prep. [s] | march [s] | total [s] | max RSS [GB] | err deep | err shallow |")
    println(io, "|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows
        println(io, "| $(r.code) | $(r.resolution) | $(isfinite(r.cfl) ? @sprintf("%.2f", r.cfl) : "–") | $(r.dof) | $(r.steps) | $(r.threads) | ",
            "$(f1(r.prep_s)) | $(f1(r.march_s)) | $(f1(r.total_s)) | $(isfinite(r.maxrss_GB) ? @sprintf("%.2f", r.maxrss_GB) : "–") | ",
            "$(pct(r.err_deep)) | $(pct(r.err_shallow)) |")
    end
    write(joinpath(OUT, "cost3D_table$(TABTAG).md"), String(take!(io)))
    print(read(joinpath(OUT, "cost3D_table$(TABTAG).md"), String))
end
main()
