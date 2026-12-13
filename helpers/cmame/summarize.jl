#!/usr/bin/env julia
#
# helpers/cmame/summarize.jl   (Claude-authored, Dec 2026)
# Markdown tables of observed orders from the bench1D / bench2D JLD2 outputs.
# Orders are fitted only between grids whose errors are above a round-off floor
# (residual > 1e-10, solution > 1e-11): the median of the last three such pairs.
# Writes helpers/cmame/outputs/tables.md (pasted into SUMMARY.md) and
# orders_floor_*.csv.

import Pkg
Pkg.activate(normpath(joinpath(@__DIR__, "..", "..")))
using JLD2, Statistics, Printf

const OUT = joinpath(@__DIR__, "outputs")
const FLOOR = Dict(:residual => 1e-10, :solution_l2 => 1e-11)

function fitted(rs, col)
    rs = sort(filter(r -> isfinite(getproperty(r, col)) && getproperty(r, col) > FLOOR[col], rs); by=r -> r.n)
    o = [log(getproperty(rs[i], col) / getproperty(rs[i+1], col)) / log(rs[i+1].n / rs[i].n)
         for i in 1:length(rs)-1]
    isempty(o) && return NaN, 0
    return median(o[max(1, end-2):end]), rs[end].n
end

const PRED = Dict("FD3" => (2, 2), "FD5" => (4, 4), "OPT2" => (0, 0), "OPT3" => (4, 2),
    "OPT4" => (4, 3), "OPT5" => (6, 4), "OPT5mix" => (6, 6), "OPT7" => (8, 6), "OPT7mix" => (8, 8))
f2(x) = isfinite(x) ? @sprintf("%.2f", x) : "–"

function main()
    io = IOBuffer()
    rows = load(joinpath(OUT, "bench1D_conv.jld2"))["rows"]
    scen = ["homogeneous", "same_wave_phase0", "same_wave_phase_pi2", "short_material_phase0", "short_material_phase_pi2"]
    short = Dict("homogeneous" => "homog.", "same_wave_phase0" => "same λ, φ=0",
        "same_wave_phase_pi2" => "same λ, φ=π/2", "short_material_phase0" => "λ/3, φ=0",
        "short_material_phase_pi2" => "λ/3, φ=π/2")
    csv = ["equation,scheme,scenario,order_residual,n_last_residual,order_solution,n_last_solution,pred_const,pred_var"]
    for eq in unique(r.equation for r in rows)
        println(io, "\n#### $eq — observed order residual / solution (prediction const / var)\n")
        println(io, "| scheme | pred. | ", join([short[s] for s in scen], " | "), " |")
        println(io, "|---|---|", repeat("---|", length(scen)))
        for sc in unique(r.scheme for r in rows)
            cells = String[]
            for s in scen
                rs = filter(r -> r.equation == eq && r.scheme == sc && r.scenario == s, rows)
                a, na = fitted(rs, :residual); b, nb = fitted(rs, :solution_l2)
                push!(cells, "$(f2(a)) / $(f2(b))")
                p = get(PRED, sc, (NaN, NaN))
                push!(csv, join((eq, sc, s, a, na, b, nb, p[1], p[2]), ","))
            end
            p = get(PRED, sc, ("?", "?"))
            println(io, "| $sc | $(p[1])/$(p[2]) | ", join(cells, " | "), " |")
        end
    end
    write(joinpath(OUT, "orders_floor_1D.csv"), join(csv, "\n") * "\n")

    f2d = joinpath(OUT, "bench2D_conv.jld2")
    if isfile(f2d)
        rows2 = filter(r -> r.scenario != "-", load(f2d)["rows"])
        csv2 = ["equation,scheme,scenario,order_residual,n_last,residual_finest"]
        println(io, "\n#### 2-D — observed residual order (last pairs above floor), residual at finest grid\n")
        sc2 = unique(r.scenario for r in rows2)
        println(io, "| equation | scheme | ", join(sc2, " | "), " |")
        println(io, "|---|---|", repeat("---|", length(sc2)))
        for eq in unique(r.equation for r in rows2), sc in unique(r.scheme for r in rows2)
            cells = String[]
            for s in sc2
                rs = filter(r -> r.equation == eq && r.scheme == sc && r.scenario == s, rows2)
                a, na = fitted(rs, :residual)
                fin = filter(r -> isfinite(r.residual), rs)
                e = isempty(fin) ? NaN : sort(fin; by=r -> r.n)[end].residual
                push!(cells, isempty(fin) ? "failed" : "$(f2(a)) (n≤$(maximum(r.n for r in fin)), $(@sprintf("%.1e", e)))")
                push!(csv2, join((eq, sc, s, a, na, e), ","))
            end
            println(io, "| $eq | $sc | ", join(cells, " | "), " |")
        end
        write(joinpath(OUT, "orders_floor_2D.csv"), join(csv2, "\n") * "\n")
    end
    write(joinpath(OUT, "tables.md"), String(take!(io)))
    println(read(joinpath(OUT, "tables.md"), String))
end

main()
