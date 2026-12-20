#!/usr/bin/env julia
#
# helpers/cmame/costAnalysis.jl   (Claude-authored, Dec 2026)
# Cost vs accuracy, flexOPT cut-cell OPT3/OPT5 vs SPECFEM2D, from the runs of runCostQueue.sh.
# Reference: SPECFEM2D with 0.5 km elements (NGLL 5) on the case mesh, same receivers.
# Error: raw waveforms, rel. L2 over both components (u_t, u_n) per receiver,
#   sqrt(Σ|u − u_ref|²) / sqrt(Σ|u_ref|²), window 0 … min(9 s, first return from flexOPT's grid
#   edge), mean over the 5 receivers of a line; the reference is evaluated at the times of the
#   tested code (no resampling of the tested trace, no normalisation, no time shift).
# Also: the earlier flat-surface convergence runs (Aug 2026, data/elastic2d_convergence of the
#   main checkout) are tabulated as found.
# Outputs: helpers/cmame/outputs/cost/cost_table.csv, cost_table.md, fig_cost_vs_specfem.{png,pdf}

import Pkg
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
Pkg.activate(ROOT)
using JLD2, Statistics, Printf, CairoMakie
CairoMakie.activate!()

const COST = joinpath(@__DIR__, "outputs", "cost")
const REFS = joinpath(ROOT, "dev", "cutCells", "outputs", "references")
const SPEC = joinpath(ROOT, "data", "specfem2d_benchmarks")
const LOGS = joinpath(COST, "logs")

function at(times, v, t)
    (t < times[1] || t > times[end]) && return 0.0
    k = clamp(searchsortedlast(times, t), 1, length(times) - 1)
    w = clamp((t - times[k]) / (times[k+1] - times[k]), 0.0, 1.0)
    (1 - w) * v[k] + w * v[k+1]
end

"mean rel. L2 per line; `traces[key] = (ut, un)` sampled at `times`."
function lineErrors(times, traces, ref, windows)
    out = Dict{String,Float64}()
    for line in ("deep", "shallow")
        errs = Float64[]
        for ir in 1:5
            key = "$(line)_$(ir)"
            haskey(traces, key) || continue
            tEnd = min(9.0, windows[key], ref.times[end])   # the reference ends at 8.9994 s
            keep = times .<= tEnd
            tt = times[keep]
            rt = [at(ref.times, ref.traces[key].ut, t) for t in tt]
            rn = [at(ref.times, ref.traces[key].un, t) for t in tt]
            num = sum(abs2, traces[key].ut[keep] .- rt) + sum(abs2, traces[key].un[keep] .- rn)
            push!(errs, sqrt(num / (sum(abs2, rt) + sum(abs2, rn))))
        end
        out[line] = isempty(errs) ? NaN : mean(errs)
    end
    out
end

specRef(case, el) = (f = joinpath(REFS, el == 2000 ? "specfem_$(case).jld2" : "specfem_$(case)_el$(el)m.jld2");
    isfile(f) ? (d = load(f); (times=d["times"], traces=d["traces"])) : nothing)

function specLog(case, el)
    dir = joinpath(SPEC, "cutcells_$(case)_dx500m" * (el == 2000 ? "" : "_el$(el)m"))
    s = isfile(joinpath(dir, "solver.log")) ? read(joinpath(dir, "solver.log"), String) : ""
    num(r) = (m = match(r, s); m === nothing ? NaN : parse(Float64, m.captures[1]))
    loop = num(r"Total duration of the timeloop measured using date and time of the system\s+in seconds\s+=\s+([0-9.Ee+-]+)")
    nstep = num(r"\(NSTEP\)\s*=\s*([0-9]+)")
    npts = num(r"Exact total number of grid points in the mesh:\s+([0-9]+)")
    nspec = num(r"\(nspec\)\s*=\s*([0-9]+)")
    lg = joinpath(LOGS, "specfem_el$(el).log")
    total = NaN
    if isfile(lg)
        m = match(Regex("SPECFEM2D $(case) done in ([0-9.]+) s"), read(lg, String))
        m === nothing || (total = parse(Float64, m.captures[1]))
    end
    (; loop, nstep, npts, nspec, total)
end

function main()
    rows = NamedTuple[]
    windows = Dict{String,Dict{String,Float64}}()
    flex = Dict{String,Any}()
    for f in sort(filter(f -> startswith(f, "flex_") && endswith(f, ".jld2"), readdir(COST)))
        d = load(joinpath(COST, f))
        tm = d["timing"]
        flex[f] = d
        if tm.scheme == "OPT3" && tm.dx == 500 && !haskey(windows, tm.case)
            windows[tm.case] = Dict(k => v.tReturn for (k, v) in d["traces"])
        end
    end
    for (f, d) in flex
        tm = d["timing"]
        # tilted planes: the exact answer is the flat reference (tilt0) at the same receiver (flat frame)
        ref = specRef(startswith(tm.case, "tilt") ? "tilt0" : tm.case, 500)
        w = Dict(k => v.tReturn for (k, v) in d["traces"])
        e = ref === nothing ? Dict("deep" => NaN, "shallow" => NaN) : lineErrors(d["times"], d["traces"], ref, w)
        mname = (tm.march == "lu" ? "lu" : "$(tm.march)$(hasproperty(tm, :corrections) ? tm.corrections : 2)") * (get(tm, :predictor, "centre") == "centre" ? "" : "-near9") *
            (get(tm, :device, "") == "" ? "" : "-gpu") *  # 20 Dec 2026: march on a device (FLEXOPT_GPU)
            (occursin("_cubic", basename(f)) ? "-cubic" : "") * (occursin("_ghost", basename(f)) ? "-ghost" : "") * (occursin("_srcmom", basename(f)) ? "-srcmom" : "")   # receivers / ghosts (20 Dec)
        cfl = hasproperty(tm, :cfl) ? tm.cfl : 6000 * tm.dt / tm.dx
        push!(rows, (; code="flexOPT $(tm.scheme) $(get(tm, :geometry, "cut") == "zigzag" ? "staircase" : "cut-cell")", case=tm.case, march=mname, cfl,
            resolution="Δx = $(Int(tm.dx)) m",
            h_m=tm.dx, dof=tm.dof, steps=tm.steps, threads=tm.julia_threads,
            prep_s=tm.definitions_s + tm.setup_s - get(tm, :device_init_s, 0.0) + tm.rows_s, recipe_uncached_s=tm.recipe_uncached_s,
            march_s=tm.march_s, total_s=tm.load_s + tm.definitions_s + tm.run_s,
            maxrss_GB=tm.maxrss_GB, err_deep=e["deep"], err_shallow=e["shallow"]))
    end
    for case in ("tilt0", "hill", "tilt10", "tilt20", "tilt30"), el in (2000, 1000, 500)
        r = specRef(case, el)
        r === nothing && continue
        lg = specLog(case, el)
        ref = specRef(startswith(case, "tilt") ? "tilt0" : case, 500)   # tilted: the flat solution rotated
        w = get(windows, case, Dict("$(l)_$(i)" => 9.0 for l in ("deep", "shallow") for i in 1:5))
        e = (el == 500 && !(case in ("tilt10", "tilt20", "tilt30"))) ? Dict("deep" => 0.0, "shallow" => 0.0) : lineErrors(r.times, r.traces, ref, w)
        push!(rows, (; code="SPECFEM2D (NGLL 5)", case, march="explicit", cfl=NaN, resolution="element $(el / 1000) km",
            h_m=el / 4, dof=2 * lg.npts, steps=lg.nstep, threads=1, prep_s=lg.total - lg.loop,
            recipe_uncached_s=NaN, march_s=lg.loop, total_s=lg.total, maxrss_GB=NaN,
            err_deep=e["deep"], err_shallow=e["shallow"]))
    end
    sort!(rows; by=r -> (r.case, r.code, r.march, -r.h_m, r.threads, r.cfl))
    names = collect(keys(first(rows)))
    open(joinpath(COST, "cost_table.csv"), "w") do io
        println(io, join(names, ","))
        foreach(r -> println(io, join([string(getproperty(r, k)) for k in names], ",")), rows)
    end
    f1(x) = isfinite(x) ? @sprintf("%.1f", x) : "–"
    pct(x) = isfinite(x) ? @sprintf("%.2f %%", 100x) : "–"
    io = IOBuffer()
    println(io, "| case | code | march | CFL | resolution | DOF | steps | threads | prep. [s] | march [s] | total [s] | max RSS [GB] | err deep | err shallow |")
    println(io, "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows
        println(io, "| $(r.case) | $(r.code) | $(r.march) | $(isfinite(r.cfl) ? @sprintf("%.3f", r.cfl) : "–") | $(r.resolution) | $(r.dof) | $(r.steps) | $(r.threads) | ",
            "$(f1(r.prep_s)) | $(f1(r.march_s)) | $(f1(r.total_s)) | $(isfinite(r.maxrss_GB) ? @sprintf("%.2f", r.maxrss_GB) : "–") | ",
            "$(pct(r.err_deep)) | $(pct(r.err_shallow)) |")
    end
    write(joinpath(COST, "cost_table.md"), String(take!(io)))
    print(read(joinpath(COST, "cost_table.md"), String))

    fig = Figure(size=(1100, 420))
    cols = Dict("flexOPT OPT3 cut-cell" => :dodgerblue, "flexOPT OPT5 cut-cell" => :crimson, "SPECFEM2D (NGLL 5)" => :gray35)
    for (j, (xcol, xlab)) in enumerate(((:march_s, "time-marching wall time [s]"), (:dof, "degrees of freedom")))
        ax = Axis(fig[1, j]; xscale=log10, yscale=log10, xlabel=xlab, ylabel="rel. L2 error (mean deep + shallow)",
            title="tilt0 (flat free surface), vs SPECFEM2D 0.5 km elements", titlesize=11)
        for code in keys(cols)
            rs = sort(filter(r -> r.case == "tilt0" && r.code == code && r.march in ("lu", "explicit") && !(r.threads == 1 && startswith(code, "flexOPT")) &&
                isfinite(r.err_deep) && r.err_deep > 0, rows); by=r -> r.h_m)
            isempty(rs) && continue
            scatterlines!(ax, Float64[getproperty(r, xcol) for r in rs], [(r.err_deep + r.err_shallow) / 2 for r in rs];
                color=cols[code], label=code)
        end
        refrow = only(filter(r -> r.case == "tilt0" && r.resolution == "element 0.5 km", rows))
        vlines!(ax, [Float64(getproperty(refrow, xcol))]; color=:gray35, linestyle=:dash,
            label="SPECFEM2D 0.5 km (reference)")
        j == 2 && axislegend(ax; position=:rt, labelsize=10, framevisible=false)
    end
    for ext in ("png", "pdf")
        save(joinpath(COST, "fig_cost_vs_specfem.$(ext)"), fig)
    end

    # earlier flat convergence runs (main checkout, Aug 2026), as found
    old = "/Users/nobuaki/Documents/Github/flexOPT/data/elastic2d_convergence"
    io2 = IOBuffer()
    println(io2, "| run (created) | Δx | OPT3 setup / march [s] | OPT5 setup / march [s] | SPECFEM2D wall [s] |")
    println(io2, "|---|---|---|---|---|")
    for f in ("homogeneous_flat_free_surface/convergence_dx500m.jld2", "homogeneous_flat_free_surface/convergence_dx375m.jld2",
              "homogeneous_flat_free_surface/convergence_dx250m.jld2", "flat_free_surface_long_opt5/convergence_dx500m.jld2")
        p = joinpath(old, f)
        isfile(p) || continue
        r = load(p, "result")
        o5 = haskey(r, :OPT5) ? @sprintf("%.1f / %.1f", r.OPT5.timing.matrix_setup_wall_time_s, r.OPT5.timing.marching_wall_time_s) : "–"
        println(io2, "| $(f) ($(first(r.created_at, 10)), $(r.duration_s) s) | $(r.spacing_m) | ",
            @sprintf("%.1f / %.1f", r.OPT3.timing.matrix_setup_wall_time_s, r.OPT3.timing.marching_wall_time_s),
            " | $o5 | ", @sprintf("%.1f", r.SPECFEM2D.wall_time_s), " |")
    end
    write(joinpath(COST, "old_flat_runs.md"), String(take!(io2)))
    print(read(joinpath(COST, "old_flat_runs.md"), String))
end

main()
