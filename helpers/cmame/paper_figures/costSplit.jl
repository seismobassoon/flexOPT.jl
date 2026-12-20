#!/usr/bin/env julia
#
# helpers/cmame/paper_figures/costSplit.jl   (Claude-authored, Dec 2026; reads existing timings, runs nothing)
#
# Splits the measured cost of the topography benchmark (dev/cutCells, flat free surface tilt0 and
# Gaussian hill) into CONSTRUCTION and TIME MARCHING, for flexOPT and SPECFEM2D:
#   flexOPT (timing tuple of helpers/cmame/costFlexOPT.jl, outputs/cost/flex_*.jld2):
#     recipe = load of the cached semi-symbolic recipe + CutCellScheme + JIT compilation
#              (`definitions_s`); the uncached symbolic recipe (`recipe_uncached_s`) was measured
#              separately for tilt0 at 500 m (6.2 s OPT3, 9.9 s OPT5) and is NOT in the total;
#     rows   = cut-cell rows (`rows_s`);
#     assembly = numericalOperatorConstruction + prepareLinearSystem + installRows/aggregation
#              + (LU march) sparse LU factorisation, ≈ 2.7 s of it for OPT5 500 m (`setup_s`);
#     march  = time loop (`march_s`; for the lumped march it includes the condensation set-up).
#   SPECFEM2D (outputs/cost/logs/specfem_el*.log: whole run, integer seconds; solver.log of the
#     case: time loop and "preparing timerun"):
#     mesher + databases = total − loop − prepare; solver set-up = prepare; march = time loop.
# Errors: rel. L2 of raw traces vs SPECFEM2D 0.5 km elements (outputs/cost/cost_table.csv).
# flexOPT: 8 Julia threads (Apple M1 Max, CPU); SPECFEM2D: 1 core.
#
# Usage (repository root):  julia --project=. helpers/cmame/paper_figures/costSplit.jl
# Output: paper_figures/table_cost_split.csv, table_cost_split.tex

import Pkg
Pkg.activate(normpath(joinpath(@__DIR__, "..", "..", "..")))
using JLD2, Printf

const HERE = @__DIR__
const COST = joinpath(HERE, "..", "outputs", "cost")
const SOLVERLOGS = joinpath(HERE, "data", "cost")

function readcsv(path)
    lines = readlines(path)
    head = Symbol.(split(lines[1], ","))
    pv(s) = (v = tryparse(Float64, s); v === nothing ? String(s) : v)
    [NamedTuple{Tuple(head)}(Tuple(pv.(split(l, ",")))) for l in lines[2:end] if !isempty(l)]
end
costRows = readcsv(joinpath(COST, "cost_table.csv"))

rows = NamedTuple[]
# ---- flexOPT
for f in sort(filter(f -> startswith(f, "flex_") && endswith(f, ".jld2"), readdir(COST)))
    tm = load(joinpath(COST, f))["timing"]
    tm.julia_threads == 8 || continue
    mname = (tm.march == "lu" ? "lu" : "$(tm.march)$(tm.corrections)") * (get(tm, :device, "") == "" ? "" : "-gpu")
    mname *= (occursin("_cubic", f) ? "-cubic" : "") * (occursin("_ghost", f) ? "-ghost" : "") *
             (occursin("_srcmom", f) ? "-srcmom" : "")   # as costAnalysis.jl (20 Dec 2026)
    occursin("_T", f) && continue                                                               # long stability runs
    cfl = 6000 * tm.dt / tm.dx
    m = filter(r -> startswith(r.code, "flexOPT $(tm.scheme)") && r.case == tm.case && r.march == mname &&
                    r.h_m == tm.dx && r.threads == 8 && abs(r.cfl - cfl) < 1e-3, costRows)
    err = isempty(m) ? (NaN, NaN) : (m[1].err_deep, m[1].err_shallow)
    (err[2] > 1 || err[1] > 1) && continue                      # grew without blowing up: dropped
    push!(rows, (; case=tm.case, code="flexOPT $(tm.scheme) cut-cell", march=mname, cfl, h_m=tm.dx,
        resolution=@sprintf("Δx = %d m", tm.dx), dof=tm.dof, steps=tm.steps, threads=8,
        recipe_s=tm.definitions_s, rows_s=tm.rows_s, assembly_s=tm.setup_s - get(tm, :device_init_s, 0.0), mesher_s=NaN, prepare_s=NaN,
        construction_s=tm.definitions_s + tm.rows_s + tm.setup_s - get(tm, :device_init_s, 0.0), march_s=tm.march_s,
        ms_per_step=1e3 * tm.march_s / tm.steps, total_s=tm.load_s + tm.definitions_s + tm.run_s,
        err_deep=err[1], err_shallow=err[2]))
end
# ---- SPECFEM2D
for case in ("tilt0", "hill"), el in (2000, 1000, 500)
    sl = joinpath(SOLVERLOGS, "cutcells_$(case)_dx500m" * (el == 2000 ? "" : "_el$(el)m") * "_solver.log")
    isfile(sl) || continue
    s = read(sl, String)
    num(r) = (mm = match(r, s); mm === nothing ? NaN : parse(Float64, mm.captures[1]))
    loop = num(r"Total duration of the timeloop measured using date and time of the system\s+in seconds\s+=\s+([0-9.Ee+-]+)")
    prep = num(r"Elapsed time for preparing timerun in seconds\s+=\s+([0-9.Ee+-]+)")
    nstep = num(r"\(NSTEP\)\s*=\s*([0-9]+)")
    npts = num(r"Exact total number of grid points in the mesh:\s+([0-9]+)")
    lg = read(joinpath(COST, "logs", "specfem_el$(el).log"), String)
    mm = match(Regex("SPECFEM2D $(case) done in ([0-9.]+) s"), lg)
    total = mm === nothing ? NaN : parse(Float64, mm.captures[1])
    m = filter(r -> startswith(r.code, "SPECFEM2D") && r.case == case && r.resolution == "element $(el / 1000) km", costRows)
    push!(rows, (; case, code="SPECFEM2D (NGLL 5)", march="explicit", cfl=NaN, h_m=el / 4,
        resolution=@sprintf("element %.1f km", el / 1000), dof=round(Int, 2npts), steps=round(Int, nstep), threads=1,
        recipe_s=NaN, rows_s=NaN, assembly_s=NaN, mesher_s=max(total - loop - prep, 0.0), prepare_s=prep,
        construction_s=total - loop, march_s=loop, ms_per_step=1e3 * loop / nstep, total_s=total,
        err_deep=isempty(m) ? NaN : m[1].err_deep, err_shallow=isempty(m) ? NaN : m[1].err_shallow))
end
sort!(rows; by=r -> (r.case == "hill", !startswith(r.code, "SPECFEM"), r.code, r.march, -r.h_m, r.cfl))

# break-even number of forward runs on the SAME model (construction paid once) against the cheapest
# SPECFEM2D run of the same case that is at least as accurate (max of the two lines; mesher also
# paid once): N* = (C_flex − C_sem) / (M_sem − M_flex), only if M_flex < M_sem.
function breakEven(r)
    startswith(r.code, "SPECFEM") && return ("", NaN)
    e = max(r.err_deep, r.err_shallow)
    cands = filter(s -> startswith(s.code, "SPECFEM") && s.case == r.case && max(s.err_deep, s.err_shallow) <= e, rows)
    isempty(cands) && return ("", NaN)
    s = argmin(s -> s.total_s, cands)
    r.march_s >= s.march_s && return (s.resolution, Inf)
    (s.resolution, (r.construction_s - s.construction_s) / (s.march_s - r.march_s))
end

names = [:case, :code, :march, :cfl, :resolution, :dof, :steps, :threads, :recipe_s, :rows_s, :assembly_s,
         :mesher_s, :prepare_s, :construction_s, :march_s, :ms_per_step, :total_s, :err_deep, :err_shallow,
         :specfem_match, :breakeven_runs]
open(joinpath(HERE, "table_cost_split.csv"), "w") do io
    println(io, join(names, ","))
    for r in rows
        sm, n = breakEven(r)
        vals = [string(getproperty(r, k)) for k in names[1:end-2]]
        println(io, join(vcat(vals, [sm, string(n)]), ","))
    end
end

# LaTeX (booktabs): one representative subset, the full list is in the CSV
f1(x) = isfinite(x) ? (x >= 100 ? @sprintf("%.0f", x) : x >= 10 ? @sprintf("%.1f", x) : @sprintf("%.2f", x)) : "--"
pc(x) = isfinite(x) ? @sprintf("%.2f", 100x) : "--"
keep(r) = startswith(r.code, "SPECFEM") || r.march == "lu" ? (isapprox(r.cfl, 0.0707; atol=1e-3) || isnan(r.cfl)) :
    (r.march == "lumped2" && ((r.h_m == 500 && r.cfl in (0.0707, 0.3, 0.6)) || (r.h_m == 250 && r.cfl == 0.6) ||
                              (r.h_m == 375 && r.cfl == 0.9))) ||
    (r.march == "lumped1" && r.h_m == 500 && r.cfl in (0.3, 0.6))      # one correction (16 Dec runs)
open(joinpath(HERE, "table_cost_split.tex"), "w") do io
    println(io, "% helpers/cmame/paper_figures/costSplit.jl -- needs \\usepackage{booktabs}")
    println(io, "\\begin{tabular}{lllrrrrrrrr}\n\\toprule")
    println(io, "case & code / scheme & march & \\(\\Delta x\\) / element & DOF & steps & construction (s) & ",
        "per step (ms) & march (s) & err.\\ deep (\\%) & err.\\ shallow (\\%) \\\\\n\\midrule")
    for case in ("tilt0", "hill")
        for r in filter(r -> r.case == case && keep(r), rows)
            code = replace(replace(r.code, "flexOPT " => ""), " cut-cell" => " cut cell")
            march = r.march == "explicit" ? "explicit" : r.march == "lu" ? "LU" :
                    @sprintf("lumped, \\(k=%s\\), CFL %.2g", r.march[end:end], r.cfl)
            res = replace(r.resolution, "Δx = " => "", "element " => "el.\\ ")
            println(io, "$(case == "tilt0" ? "flat" : "hill") & $(code) & $(march) & $(res) & $(r.dof) & $(r.steps) & ",
                "$(f1(r.construction_s)) & $(f1(r.ms_per_step)) & $(f1(r.march_s)) & $(pc(r.err_deep)) & $(pc(r.err_shallow)) \\\\")
        end
        case == "tilt0" && println(io, "\\midrule")
    end
    println(io, "\\bottomrule\n\\end{tabular}")
    # plain explicit FD step, same sparse kernel (SparseArrays mul!, 1 thread): helpers/cmame/fdStepKernel.jl
    fd = joinpath(HERE, "..", "outputs", "cost", "fd_step_kernel.csv")
    if isfile(fd)
        ls = [split(l, ",") for l in readlines(fd)[2:end]]
        println(io, "\\par\\smallskip\\footnotesize Lumped march = collocated predictor--corrector (lumped future block ",
            "as predictor, extrapolated start, \\(k\\) corrections with the complete operator). Plain explicit FD step ",
            "with the same sparse kernel (one thread, full \\(P\\times P\\) stencil, 2 fields): ",
            join(["$(l[1]) $(l[2]) m: $(@sprintf("%.2f", parse(Float64, l[5]))) ms" for l in ls], "; "), ".")
    end
end
for r in rows
    sm, n = breakEven(r)
    @printf("%-6s %-24s %-8s cfl %-6.3g %-14s constr %8.1f s  march %8.2f s (%6.2f ms/step)  err %.4f/%.4f  vs %s: N* = %s\n",
        r.case, r.code, r.march, r.cfl, r.resolution, r.construction_s, r.march_s, r.ms_per_step,
        r.err_deep, r.err_shallow, sm, isnan(n) ? "-" : isinf(n) ? "never" : @sprintf("%.0f", n))
end
