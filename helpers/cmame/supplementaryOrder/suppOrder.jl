#!/usr/bin/env julia
# helpers/cmame/supplementaryOrder/suppOrder.jl  (Claude-authored, 16 Dec 2026; no src/ change)
#
# supplementaryOrder 0 vs 2 for OPT3 (3 points in space and time, hat W, natural weak form):
#   1DsismoTime   (GT98-type 1-D SH, time domain; scenario "homogeneous" = the GT98 operator,
#                  "same_wave_phase0" = heterogeneous ρ, μ)
#   2DacousticTime (2-D scalar wave, time domain; homogeneous and heterogeneous v)
# Periodic manufactured solutions of scripts/runWavePeriodicFDvsOPT.jl (field wave vector
# (2,1)): absolute residual RMS[(A u_exact − Γ f)] at ≈5, 10, 20 points per wavelength,
# dt = 0.18 Δx/c, observed orders; relative phase-velocity error (von Neumann, homogeneous,
# same Courant number) at 5, 10, 20 ppw; max stable Courant number.
# Time domain: no time marching here, so the "solution error" is not computed (residual only).
# Usage: julia --project=. helpers/cmame/supplementaryOrder/suppOrder.jl
include(joinpath(@__DIR__, "..", "cmame_common.jl"))
using Printf

cm_equation(id) = only(filter(e -> e.equation == id, EQUATIONS))
cm_scenario(name) = only(filter(s -> s.name == name, MATERIAL_SCENARIOS))

function so_recipe(equation, so, dx, dt)
    d = equation.space_dimension
    itpl = (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1.0, YorderBspace=-1, YorderBtime=-1)
    params = Dict{String,Any}("famousEquationType" => equation.equation,
        "Δ" => Tuple(vcat(fill(Float64(dx), d), Float64(dt))), "orderBtime" => 1, "orderBspace" => 1,
        "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => so,
        "fieldItpl" => itpl, "materItpl" => itpl, "nuGeometryMode" => :middle,
        "taylorInverseMode" => :hierarchical_constrained, "recipe_backend" => CPU(),
        "variationalForm" => :weak)
    return compile_recipe(cm_quiet(() -> makeOPTsemiSymbolic(params)["recette"]))
end

kmag(equation) = norm(collect(FIELD_WAVE[1:equation.space_dimension]))
rows = NamedTuple[]; disp = NamedTuple[]; cfls = NamedTuple[]
for eqid in ("1DsismoTime", "2DacousticTime"), so in (0, 2)
    equation = cm_equation(eqid); c = characteristic_speed(equation); k = kmag(equation)
    for G in (5, 10, 20)
        n = round(Int, G * k); dx = 2pi / n; dt = CFL_RUN * dx / c
        t = @elapsed numeric = so_recipe(equation, so, dx, dt)
        for sc in ("homogeneous", "same_wave_phase0")
            res, rel, _ = residual_error(numeric, equation, cm_scenario(sc), n, dx, dt)
            push!(rows, (; equation=eqid, supplementaryOrder=so, scenario=sc, n, ppw=n / k, dx, dt,
                residual=Float64(res), relative=Float64(rel), recipe_seconds=t))
            cm_log(@sprintf("%s so=%d %s ppw=%.1f residual %.3e", eqid, so, sc, n / k, res))
        end
    end
    # dispersion, homogeneous medium, Δx = 1, same Courant number
    dt = CFL_RUN / c
    numeric = so_recipe(equation, so, 1.0, dt); mapping = homogeneous_mapping(numeric, equation)
    dirs = equation.space_dimension == 1 ? [("axis", [1.0])] : [("axis", [1.0, 0.0]), ("diagonal", [1, 1] ./ sqrt(2))]
    for (dname, u) in dirs, G in (5.0, 10.0, 20.0)
        θ = 2pi / G
        roots = amplification_roots(numeric, equation, θ .* u, mapping)
        exact = c * θ * dt; num = physical_root(roots, exact)
        push!(disp, (; equation=eqid, supplementaryOrder=so, direction=dname, ppw=G, courant=CFL_RUN,
            relative_phase_velocity_error=num / exact - 1))
    end
    # max stable Courant number (von Neumann, homogeneous)
    stable(cfl) = (nm = so_recipe(equation, so, 1.0, cfl / c); max_amplification(nm, equation; samples=13) <= 1 + 2e-7)
    lo = 0.0; hi = Inf
    for cfl in 0.1:0.1:1.5
        stable(cfl) ? (lo = cfl) : (hi = cfl; break)
    end
    if isfinite(hi)
        for _ in 1:5
            m = (lo + hi) / 2; stable(m) ? (lo = m) : (hi = m)
        end
    end
    push!(cfls, (; equation=eqid, supplementaryOrder=so, cfl_stable=lo, cfl_unstable=hi))
    cm_log("$(eqid) so=$(so): CFL stable $(lo)")
end
# observed orders (between successive ppw)
ord = Dict{Any,Float64}()
for r in rows
    prev = filter(q -> q.equation == r.equation && q.supplementaryOrder == r.supplementaryOrder &&
        q.scenario == r.scenario && q.n < r.n, rows)
    isempty(prev) && continue
    p = prev[argmax([q.n for q in prev])]
    ord[(r.equation, r.supplementaryOrder, r.scenario, r.n)] = log(p.residual / r.residual) / log(r.n / p.n)
end
OUT = @__DIR__; PF = joinpath(@__DIR__, "..", "paper_figures")
open(joinpath(PF, "table_supplementaryOrder.csv"), "w") do io
    println(io, "equation,scenario,supplementaryOrder,n,ppw,residual,relative_residual,observed_order,phase_velocity_error_axis,cfl_stable")
    for r in rows
        o = get(ord, (r.equation, r.supplementaryOrder, r.scenario, r.n), NaN)
        pe = only(q.relative_phase_velocity_error for q in disp if q.equation == r.equation &&
            q.supplementaryOrder == r.supplementaryOrder && q.direction == "axis" && q.ppw == round(r.ppw))
        cf = only(q.cfl_stable for q in cfls if q.equation == r.equation && q.supplementaryOrder == r.supplementaryOrder)
        println(io, join((r.equation, r.scenario, r.supplementaryOrder, r.n, r.ppw, r.residual, r.relative, o,
            r.scenario == "homogeneous" ? pe : NaN, cf), ","))
    end
end
sci(x) = !isfinite(x) ? "--" : x == 0 ? "0" : (e = floor(Int, log10(abs(x))); @sprintf("\$%.2f\\times10^{%d}\$", x / 10.0^e, e))
open(joinpath(PF, "table_supplementaryOrder.tex"), "w") do io
    println(io, "% generated by helpers/cmame/supplementaryOrder/suppOrder.jl")
    println(io, "\\begin{table}[ht]\\centering\\small")
    println(io, "\\caption{OPT3 (3 points in space and time, hat test functions) with supplementary Taylor order \$s=0\$ (GT98/TG2000 operators) and \$s=2\$: residual RMS$[(Au-\\Gamma f)/\\sum|\\Gamma|]$ of the periodic manufactured solution (no amplitude normalisation) (\$\\Delta t = 0.18\\,\\Delta x/c\$), observed order, relative phase-velocity error along the grid axis (homogeneous, same Courant number) computed with recipes built at \$\\Delta x=1\$ (at the physical \$\\Delta x\$ of the residual columns the \$s=2\$ phase error equals the \$s=0\$ one to \$10^{-3}\$, see Table~\\ref{tab:suppOrderMarch}) and maximum stable Courant number.}")
    println(io, "\\label{tab:suppOrder}")
    println(io, "\\begin{tabular}{llrrrrrr}\\hline")
    println(io, "equation & medium & ppw & residual \$s=0\$ & residual \$s=2\$ & order \$s=0/2\$ & phase err. \$s=0\$ & phase err. \$s=2\$\\\\\\hline")
    for eqid in ("1DsismoTime", "2DacousticTime"), sc in ("homogeneous", "same_wave_phase0")
        for G in (5, 10, 20)
            r0 = only(r for r in rows if r.equation == eqid && r.scenario == sc && r.supplementaryOrder == 0 && round(Int, r.ppw) == round(Int, G * 1.0) ||
                r.equation == eqid && r.scenario == sc && r.supplementaryOrder == 0 && abs(r.ppw - G) < 0.6)
            r2 = only(r for r in rows if r.equation == eqid && r.scenario == sc && r.supplementaryOrder == 2 && abs(r.ppw - G) < 0.6)
            o0 = get(ord, (eqid, 0, sc, r0.n), NaN); o2 = get(ord, (eqid, 2, sc, r2.n), NaN)
            pe(s) = sc == "homogeneous" ? only(q.relative_phase_velocity_error for q in disp if q.equation == eqid &&
                q.supplementaryOrder == s && q.direction == "axis" && q.ppw == G) : NaN
            println(io, (G == 5 ? "$(eqid) & $(sc == "homogeneous" ? "homog." : "heterog.")" : " & "),
                @sprintf(" & %.1f & ", r0.ppw), sci(r0.residual), " & ", sci(r2.residual), " & ",
                (isfinite(o0) ? @sprintf("%.2f/%.2f", o0, o2) : "--"), " & ", sci(pe(0)), " & ", sci(pe(2)), "\\\\")
        end
    end
    println(io, "\\hline\\end{tabular}")
    println(io, "\\par\\smallskip\\footnotesize Max stable Courant number: ",
        join(["$(q.equation) \$s=$(q.supplementaryOrder)\$: " * @sprintf("%.3f", q.cfl_stable) for q in cfls], "; "), ".")
    println(io, "\\end{table}")
end
jldsave(joinpath(OUT, "suppOrder.jld2"); rows, disp, cfls)
println("\nresiduals"); for r in rows; @printf("%-16s so=%d %-18s ppw %5.1f  residual %.3e  order %s\n", r.equation, r.supplementaryOrder, r.scenario, r.ppw, r.residual, string(round(get(ord, (r.equation, r.supplementaryOrder, r.scenario, r.n), NaN), digits=2))); end
println("\ndispersion"); for q in disp; @printf("%-16s so=%d %-9s ppw %4.1f  phase-velocity error %.3e\n", q.equation, q.supplementaryOrder, q.direction, q.ppw, q.relative_phase_velocity_error); end
println("\ncfl"); for q in cfls; println(q); end
