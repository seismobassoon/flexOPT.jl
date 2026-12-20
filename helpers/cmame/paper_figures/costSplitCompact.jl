#!/usr/bin/env julia
# helpers/cmame/paper_figures/costSplitCompact.jl   (Claude, 20 Dec 2026; reads outputs only)
# Compact Table 7 (tab:costSplit) for the final 2-D runs: σ·n = 0 ghosts (band 5), cubic receivers,
# moment-corrected source, lumped march k = 2, CFL 0.6, CPU (8 threads) and GPU (Metal Float32).
# Times from the solver lines of outputs/cost/logs/gt_<case>_<scheme>_dx<h>_<cpu|metal>.log (without the
# loading and compilation of Julia): construction = volume operator + cut-cell rows + ghost values + condensation set-up,
# march = "lumped march" (CPU) / "device march" (GPU). Errors: outputs/cost/cost_table.csv (CPU run).
# SPECFEM2D rows: unchanged (same runs as before).
# Usage: julia --project=. helpers/cmame/paper_figures/costSplitCompact.jl  -> paper_figures/table_cost_split_compact.tex
using Printf
const HERE = @__DIR__
const LOGS = joinpath(HERE, "..", "outputs", "cost", "logs")
num(s, r) = (m = match(r, s); m === nothing ? NaN : parse(Float64, m.captures[1]))
function logTimes(case, scheme, h, dev)
    f = joinpath(LOGS, "gt_$(case)_$(scheme)_dx$(h)_$(dev).log"); isfile(f) || return nothing
    s = read(f, String)
    rows = num(s, r"cut-cell rows: ([0-9.]+) s"); gh = num(s, r"ghosts \(σ·n = 0[^\n]*, ([0-9.]+) s\n")
    setup = num(s, r"corrections, setup ([0-9.]+) s")
    vol = num(s, r"volume operator: ([0-9.]+) s")          # printed since 20 Dec 2026 evening
    march = dev == "cpu" ? num(s, r"lumped march ([0-9.]+) s") : num(s, r"device march: ([0-9.]+) s")
    steps = num(s, r"steps = ([0-9]+)"); dof = num(s, r"dof = ([0-9]+)")
    (; construction=vol + rows + gh + setup, march, steps=Int(steps), dof=Int(dof))
end
lines = readlines(joinpath(HERE, "..", "outputs", "cost", "cost_table.csv"))
hd = split(lines[1], ","); col(n) = findfirst(==(n), hd)
function errs(case, scheme, h)
    for l in lines[2:end]
        v = split(l, ",")
        v[col("case")] == case && v[col("code")] == "flexOPT $(scheme) cut-cell" && v[col("march")] == "lumped2-cubic-ghost-srcmom" &&
            parse(Float64, v[col("h_m")]) == h && return (100parse(Float64, v[col("err_deep")]), 100parse(Float64, v[col("err_shallow")]))
    end
    (NaN, NaN)
end
f1(x) = !isfinite(x) ? "--" : x >= 100 ? @sprintf("%.0f", x) : x >= 10 ? @sprintf("%.0f", x) : x >= 1 ? @sprintf("%.1f", x) : @sprintf("%.2f", x)
e2(x) = !isfinite(x) ? "--" : x >= 10 ? @sprintf("%.1f", x) : @sprintf("%.2f", x)
th(n) = replace(string(n), r"(\d)(?=(\d{3})+$)" => s"\1\\,")
io = IOBuffer()
println(io, "% helpers/cmame/paper_figures/costSplitCompact.jl (20 Dec 2026): ghosts band 5, cubic receivers, corrected source, k = 2, CFL 0.6")
println(io, "\\begin{tabular}{llrrrrrrrr}\n\\toprule")
println(io, " & & & & construction & \\multicolumn{3}{c}{time marching} & \\multicolumn{2}{c}{error (\\%)} \\\\")
println(io, "\\cmidrule(lr){6-8}\\cmidrule(lr){9-10}\nmethod & CFL & grid & DOF & (s) & steps & CPU (s) & GPU (s) & deep & shallow \\\\\n\\midrule")
spec = Dict("tilt0" => ["SPECFEM2D & & el.\\ 2 km & 77\\,602 & 0.2 & 1528 & 3.8 & -- & 0.22 & 0.12 \\\\",
                        "SPECFEM2D & & el.\\ 1 km & 308\\,802 & 1.7 & 3055 & 22 & -- & 0.01 & 0.01 \\\\",
                        "SPECFEM2D (ref.) & & el.\\ 0.5 km & 1\\,232\\,002 & 7.3 & 6110 & 147 & -- & -- & -- \\\\"],
            "hill" => ["SPECFEM2D & & el.\\ 2 km & 77\\,602 & 1.2 & 1528 & 3.8 & -- & 0.57 & 1.54 \\\\",
                       "SPECFEM2D (ref.) & & el.\\ 0.5 km & 1\\,232\\,002 & 7.5 & 6110 & 147 & -- & -- & -- \\\\"])
for (case, title, hs) in (("tilt0", "flat free surface", (500, 375, 250)), ("hill", "Gaussian hill", (500,)))
    println(io, "\\multicolumn{10}{l}{\\emph{$title}} \\\\")
    foreach(l -> println(io, l), spec[case])
    for scheme in ("OPT3", "OPT5"), h in hs
        c = logTimes(case, scheme, h, "cpu"); g = logTimes(case, scheme, h, "metal"); c === nothing && continue
        e = errs(case, scheme, h)
        println(io, "$scheme & 0.6 & $h m & $(th(c.dof)) & $(f1(c.construction)) & $(c.steps) & $(f1(c.march)) & ",
            "$(g === nothing ? "--" : f1(g.march)) & $(e2(e[1])) & $(e2(e[2])) \\\\")
    end
    case == "tilt0" && println(io, "\\midrule")
end
println(io, "\\bottomrule\n\\end{tabular}")
out = joinpath(HERE, "table_cost_split_compact.tex"); write(out, String(take!(io))); print(read(out, String))
