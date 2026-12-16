#!/usr/bin/env julia
# helpers/cmame/exactDelta1/gtExactTable.jl  (Claude-authored, 16 Dec 2026)
#
# Exact-fraction version of scripts/compareTakeuchiGellerRecette.jl (quick mode):
# builds the GT95 (1DsismoFreqHomo), GT98 (1DsismoTimeHomo) and TG2000
# (2DacousticHomoTime) recipes with makeOPTsemiSymbolic(exactRational=true) on the
# dimensionless grid Δ = 1, separates the ρ (mass) and μ (stiffness) parts, and
# compares them, as exact fractions, with the published homogeneous operators.
# The same recipes are also built in the default Float64 mode to check that the
# exact mode reproduces them (max |Float64(exact) - float|).
#
# Usage: julia --project=. helpers/cmame/exactDelta1/gtExactTable.jl
# Writes helpers/cmame/paper_figures/table_GT_exact.tex and exactDelta1/gt_exact.log

import Pkg
const ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
Pkg.activate(ROOT)
using KernelAbstractions: CPU
using Printf, Symbolics
include(joinpath(ROOT, "src", "batchFiles", "batchGPU.jl"))
include(joinpath(ROOT, "src", "commonBatchs.jl"))
include(joinpath(ROOT, "src", "planet1D.jl"))
include(joinpath(ROOT, "src", "flexOPT.jl"))
using .flexOPT: makeOPTsemiSymbolic

const Q = Rational{BigInt}
itpl = (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1)

function recipe(eq, ncoord, so; exact)
    p = Dict{String,Any}("famousEquationType" => eq, "Δ" => Tuple(fill(1.0, ncoord)),
        "orderBtime" => 1, "orderBspace" => 1, "pointsInSpace" => 3, "pointsInTime" => 3,
        "supplementaryOrder" => so, "fieldItpl" => itpl, "materItpl" => itpl,
        "nuGeometryMode" => :middle, "recipe_backend" => CPU())
    exact && (p["exactRational"] = true)
    t = @elapsed r = redirect_stdout(devnull) do
        makeOPTsemiSymbolic(p)["recette"]
    end
    return r, t
end

function value_of(name, vals)
    for (k, v) in vals
        occursin(k, name) && return v
    end
    error("no value for $name")
end

"coefficients (offset => value) after substituting material values given by name pattern"
function coefficients(r, vals)
    rep = Dict{Any,Any}()
    for s in vec(r.lhs.varM)
        rep[s isa Num ? s[] : s] = value_of(string(s), vals)
    end
    nodes = r.nodes[1]; c = nodes[r.centresIndices[1]]
    out = Dict{Tuple,Any}()
    for (node, a) in zip(nodes, r.lhs.Ajiννᶜ[:, 1, 1, 1])
        v = Symbolics.value(Symbolics.substitute(a, rep))
        v = v isa Num ? Symbolics.value(v) : v
        out[Tuple(round.(Int, node .- c))] = v
    end
    return out
end
minus(a, b) = Dict(k => a[k] - b[k] for k in keys(a))

# published operators, Δ = 1, as exact fractions
s3 = Dict(-1 => Q(1), 0 => Q(10), 1 => Q(1)); d2 = Dict(-1 => Q(1), 0 => Q(-2), 1 => Q(1))
gt95 = (mass=Dict((x,) => s3[x] // 12 for x in -1:1),          # ρω² (1,10,1)/12
        stiff=Dict((x,) => d2[x] for x in -1:1))                # μ (1,-2,1)
gt98 = (mass=Dict((x, t) => s3[x] * d2[t] // 12 for x in -1:1, t in -1:1),
        stiff=Dict((x, t) => -d2[x] * s3[t] // 12 for x in -1:1, t in -1:1))
tg00 = (mass=Dict((x, z, t) => s3[x] * s3[z] * d2[t] // 144 for x in -1:1, z in -1:1, t in -1:1),
        stiff=Dict((x, z, t) => -(d2[x] * s3[z] + s3[x] * d2[z]) * s3[t] // 144
                   for x in -1:1, z in -1:1, t in -1:1))

cases = [
    ("GT95", "1DsismoFreqHomo", 1, ["ρ" => 1, "μ" => 0, "ω" => 1], ["ρ" => 0, "μ" => 1, "ω" => 0], gt95, false),
    ("GT98", "1DsismoTimeHomo", 2, ["ρ" => 1, "μ" => 0], ["ρ" => 0, "μ" => 1], gt98, false),
    ("TG2000", "2DacousticHomoTime", 3, ["v" => 0], ["v" => 1], tg00, true),
]
sos = parse.(Int, split(get(ENV, "GT_SO", "0,2"), ","))

io = open(joinpath(@__DIR__, "gt_exact.log"), "w")
say(x...) = (println(x...); println(io, x...); flush(io))
results = Dict{Any,Any}()
for (label, eq, nc, massv, stiffv, pub, stiffIsDifference) in cases, so in sos
    (label == "TG2000" && so != 0 && get(ENV, "GT_TG_SO2", "0") != "1") && continue
    rx, tx = recipe(eq, nc, so; exact=true)
    rf, tf = recipe(eq, nc, so; exact=false)
    mass = coefficients(rx, massv); stiffAll = coefficients(rx, stiffv)
    stiff = stiffIsDifference ? minus(stiffAll, mass) : stiffAll
    fm = coefficients(rf, massv); fs = coefficients(rf, stiffv)
    fs = stiffIsDifference ? minus(fs, fm) : fs
    devFloat = maximum(abs(Float64(mass[k]) - Float64(fm[k])) for k in keys(mass))
    devFloat = max(devFloat, maximum(abs(Float64(stiff[k]) - Float64(fs[k])) for k in keys(stiff)))
    idm = all(mass[k] == pub.mass[k] for k in keys(pub.mass))
    ids = all(stiff[k] == pub.stiff[k] for k in keys(pub.stiff))
    say(@sprintf("%-6s %-20s supplementaryOrder=%d  exact %.1fs float %.1fs  mass==paper:%s stiffness==paper:%s  max|exact-float|=%.2e",
        label, eq, so, tx, tf, idm, ids, devFloat))
    for k in sort(collect(keys(pub.mass)))
        say("    ", rpad(string(k), 14), " mass ", rpad(string(mass[k]), 10), " (paper ", rpad(string(pub.mass[k]), 8),
            ")   stiffness ", rpad(string(stiff[k]), 10), " (paper ", pub.stiff[k], ")")
    end
    results[(label, so)] = (; mass, stiff, idm, ids, devFloat, eq)
end

# --------------------------------------------------------------- LaTeX
frac(q) = denominator(q) == 1 ? string(numerator(q)) :
    (q < 0 ? "-" : "") * "\\tfrac{$(abs(numerator(q)))}{$(denominator(q))}"
tex = IOBuffer()
println(tex, "% generated by helpers/cmame/exactDelta1/gtExactTable.jl (", Base.Libc.strftime("%d %b %Y", time()), ")")
println(tex, "% makeOPTsemiSymbolic(exactRational=true), Delta = 1, 3 points in space (and time), hat test functions")
println(tex, "% TODO (author): cross-check the GT95 normalisation used here (mass rho*omega^2*Dx*(1,10,1)/12, stiffness mu*(1,-2,1)/Dx) against Geller & Takeuchi (1995) eq. 3.31.")
println(tex, "\\begin{table}[ht]\\centering\\small")
println(tex, "\\caption{Interior coefficients generated by \\texttt{makeOPTsemiSymbolic} in exact rational arithmetic on the dimensionless grid (\$\\Delta=1\$), next to the published homogeneous operators: GT95 Eq.~(3.31) (1-D, frequency domain, \$\\rho\\omega^2 u+\\mu u''\$; mass \$\\rho\\omega^2\\Delta x\\,(1,10,1)/12\$, stiffness \$\\mu\\,(1,-2,1)/\\Delta x\$, shown at \$\\Delta x=1\$), GT98 Eq.~(18) (1-D SH, time domain) and TG2000 Eqs.~(23)--(25) (2-D scalar wave). Offsets are \$(x)\$, \$(x,t)\$ or \$(x,z,t)\$; \$\\star\$ marks a coefficient identical to the published fraction. For TG2000 only the \$t\$-slices \$t=0\$ and \$t=-1\$ (\$=t=+1\$) are shown.}")
println(tex, "\\label{tab:GTexact}")
println(tex, "\\begin{tabular}{llrrrr}\\hline")
println(tex, "operator & offset & mass (OPT) & mass (paper) & stiffness (OPT) & stiffness (paper)\\\\\\hline")
for (label, pub) in (("GT95", gt95), ("GT98", gt98), ("TG2000", tg00))
    so = haskey(results, (label, 0)) ? 0 : first(s for s in sos if haskey(results, (label, s)))
    r = results[(label, so)]
    keysShown = sort(collect(keys(pub.mass)))
    label == "TG2000" && (keysShown = filter(k -> k[3] <= 0 && k[1] <= k[2], keysShown))
    first_row = true
    for k in keysShown
        star(a, b) = a == b ? "\$\\star\$" : ""
        println(tex, (first_row ? (label == "GT95" ? "GT95, eq.~3.31" : label) * " (\$s=$so\$)" : ""), " & \$", string(k), "\$ & \$", frac(r.mass[k]), "\$", star(r.mass[k], pub.mass[k]),
            " & \$", frac(pub.mass[k]), "\$ & \$", frac(r.stiff[k]), "\$", star(r.stiff[k], pub.stiff[k]), " & \$", frac(pub.stiff[k]), "\$\\\\")
        first_row = false
    end
    println(tex, "\\hline")
end
println(tex, "\\end{tabular}")
# s = 2 comparison hidden in the paper (owner, 16 Dec): kept as a LaTeX comment only
println(tex, "\\par\\smallskip\\footnotesize All coefficients with supplementary Taylor order \$s=0\$, the order used throughout.")
println(tex, "% identity per supplementary order: ",
    join(["$(l): " * join(["s=$s " * ((results[(l, s)].idm && results[(l, s)].ids) ? "yes" : "no") for s in sos if haskey(results, (l, s))], ", ")
          for l in ("GT95", "GT98", "TG2000")], "; "), ".")
println(tex, "\\end{table}")
write(joinpath(ROOT, "helpers", "cmame", "paper_figures", "table_GT_exact.tex"), String(take!(tex)))
say("wrote helpers/cmame/paper_figures/table_GT_exact.tex")
close(io)
