#!/usr/bin/env julia
# helpers/cmame/supplementaryOrder/suppOrderMarch.jl  (Claude-authored, 16 Dec 2026; no src/ change)
#
# Time-marching complement of suppOrder.jl: OPT3 (3 points in space and time, hat W,
# natural weak form) with supplementaryOrder 0 vs 2, marched on a periodic grid.
#   1DsismoTime    (GT98 operator in the homogeneous case)
#   2DacousticTime (TG2000 operator in the homogeneous case)
# Cases:
#   free     homogeneous, f = 0, exact free plane wave cos(k·x − c|k|t)  -> pure dispersion
#   forced   homogeneous, manufactured forced solution (ω = 0.8 c|k|)
#   hetero   heterogeneous (same_wave_phase0), manufactured forced solution
# Field wave vector (2,1) as in suppOrder.jl; ≈5, 10, 20 points per wavelength;
# dt = 0.18 Δx/c; u at t=0 and t=dt exact; marched for 5 periods of the field wave.
# The t+1 slice is implicit (mass coupling): sparse LU factorised once (static medium).
# Output: absolute RMS of (u_num − u_exact) at the final step, raw (no normalisation).
# Usage: julia --project=. -t auto helpers/cmame/supplementaryOrder/suppOrderMarch.jl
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

function local_mapping(numeric, equation, scenario, x, dx)
    d = equation.space_dimension
    mapping = Dict{Any,Any}()
    for li in eachindex(numeric.offsets)
        p = x .+ dx .* collect(numeric.offsets[li][1:d])
        rho, _ = material_value_gradient(scenario, :rho, p, d)
        mu, _ = material_value_gradient(scenario, :mu, p, d)
        velocity, _ = material_value_gradient(scenario, :velocity, p, d)
        for vi in axes(numeric.lhs_varm, 1)
            s = numeric.lhs_varm[vi, li]; kind = material_kind(s)    # v or Vp; error on an unknown name
            kind in (:rho, :mu, :velocity, :one) || error("local_mapping: no value for the material $(s)")
            mapping[s] = kind === :rho ? rho : kind === :mu ? mu : kind === :velocity ? velocity : 1.0
        end
    end
    return mapping
end

# exact solution / force at (x, t)
function exact_uf(equation, scenario, case, x, t)
    if case == :free
        k = collect(FIELD_WAVE[1:equation.space_dimension]); c = characteristic_speed(equation)
        return cos(dot(k, x) - c * norm(k) * t), 0.0
    end
    u, f = manufactured(equation, scenario, vcat(x, t))
    return u[1], f[1]
end
omega_of(equation, case) = (k = norm(collect(FIELD_WAVE[1:equation.space_dimension]));
    c = characteristic_speed(equation); case == :free ? c * k : 0.8 * c * k)

function march(numeric, equation, scenario, case, n, dx, dt)
    d = equation.space_dimension
    N = n^d; LI = LinearIndices(ntuple(_ -> n, d)); CI = CartesianIndices(ntuple(_ -> n, d))
    coords = [collect((Tuple(CI[p]) .- 1) .* dx) for p in 1:N]
    I = Dict(τ => Int[] for τ in -1:1); J = Dict(τ => Int[] for τ in -1:1); V = Dict(τ => Float64[] for τ in -1:1)
    gI = Dict(τ => Int[] for τ in -1:1); gJ = Dict(τ => Int[] for τ in -1:1); gV = Dict(τ => Float64[] for τ in -1:1)
    gam = [evaluate_coefficient(numeric.rhs[li, 1, 1, 1], Dict{Any,Any}()) for li in eachindex(numeric.offsets)]
    for p in 1:N
        mapping = local_mapping(numeric, equation, scenario, coords[p], dx)
        for li in eachindex(numeric.offsets)
            off = numeric.offsets[li]; τ = off[end]
            q = LI[CartesianIndex(ntuple(j -> mod(CI[p][j] - 1 + off[j], n) + 1, d))]
            a = evaluate_coefficient(numeric.lhs[li, 1, 1, 1], mapping)
            push!(I[τ], p); push!(J[τ], q); push!(V[τ], a)
            push!(gI[τ], p); push!(gJ[τ], q); push!(gV[τ], gam[li])
        end
    end
    M = Dict(τ => sparse(I[τ], J[τ], V[τ], N, N) for τ in -1:1)
    G = Dict(τ => sparse(gI[τ], gJ[τ], gV[τ], N, N) for τ in -1:1)
    F = lu(M[1])
    ω = omega_of(equation, case)
    nsteps = round(Int, 5 * (2pi / ω) / dt)
    uf(t) = (v = [exact_uf(equation, scenario, case, coords[p], t) for p in 1:N]; (first.(v), last.(v)))
    um, fm = uf(0.0); u0, f0 = uf(dt)
    for s in 1:nsteps-1               # computes u at step s+1
        _, fp = uf((s + 1) * dt)
        rhs = G[1] * fp + G[0] * f0 + G[-1] * fm - M[0] * u0 - M[-1] * um
        up = F \ rhs
        um, u0 = u0, up; fm, f0 = f0, fp
    end
    ue, _ = uf(nsteps * dt)
    err = u0 .- ue
    return sqrt(sum(abs2, err) / N), maximum(abs, err), nsteps
end

rows = NamedTuple[]
cases = (("free", "homogeneous"), ("forced", "homogeneous"), ("hetero", "same_wave_phase0"))
for eqid in ("1DsismoTime", "2DacousticTime"), so in (0, 2)
    equation = cm_equation(eqid); c = characteristic_speed(equation)
    k = norm(collect(FIELD_WAVE[1:equation.space_dimension]))
    for G in (5, 10, 20)
        n = round(Int, G * k); dx = 2pi / n; dt = CFL_RUN * dx / c
        numeric = so_recipe(equation, so, dx, dt)
        for (case, sc) in cases
            t = @elapsed (rms, mx, ns) = march(numeric, equation, cm_scenario(sc), Symbol(case), n, dx, dt)
            push!(rows, (; equation=eqid, supplementaryOrder=so, case, n, ppw=n / k, nsteps=ns, rms, maxerr=mx, seconds=t))
            cm_log(@sprintf("%s so=%d %-6s ppw=%5.1f steps=%d rms %.3e max %.3e (%.1fs)", eqid, so, case, n / k, ns, rms, mx, t))
        end
    end
end

ordr(r) = (prev = filter(q -> q.equation == r.equation && q.supplementaryOrder == r.supplementaryOrder &&
    q.case == r.case && q.n < r.n, rows); isempty(prev) ? NaN :
    (p = prev[argmax([q.n for q in prev])]; log(p.rms / r.rms) / log(r.n / p.n)))

OUT = @__DIR__; PF = joinpath(@__DIR__, "..", "paper_figures")
open(joinpath(PF, "table_supplementaryOrder_march.csv"), "w") do io
    println(io, "equation,case,supplementaryOrder,n,ppw,nsteps,rms_error,max_error,observed_order")
    for r in rows
        println(io, join((r.equation, r.case, r.supplementaryOrder, r.n, r.ppw, r.nsteps, r.rms, r.maxerr, ordr(r)), ","))
    end
end
sci(x) = !isfinite(x) ? "--" : x == 0 ? "0" : (e = floor(Int, log10(abs(x))); @sprintf("\$%.2f\\times10^{%d}\$", x / 10.0^e, e))
open(joinpath(PF, "table_supplementaryOrder_march.tex"), "w") do io
    println(io, "% generated by helpers/cmame/supplementaryOrder/suppOrderMarch.jl")
    println(io, "\\begin{table}[ht]\\centering\\small")
    println(io, "\\caption{OPT3 marched in time on a periodic grid with supplementary Taylor order \$s=0\$ (GT98/TG2000 operators) and \$s=2\$: absolute RMS error of \$u\$ after 5 periods (\$\\Delta t=0.18\\,\\Delta x/c\$, exact \$u\$ at the first two steps, no amplitude normalisation). free: homogeneous free plane wave (pure dispersion); forced: homogeneous manufactured solution; hetero.: heterogeneous manufactured solution. Order: observed order between successive resolutions.}")
    println(io, "\\label{tab:suppOrderMarch}")
    println(io, "\\begin{tabular}{llrrrrr}\\hline")
    println(io, "equation & case & ppw & error \$s=0\$ & error \$s=2\$ & ratio \$s=2/s=0\$ & order \$s=0/2\$\\\\\\hline")
    for eqid in ("1DsismoTime", "2DacousticTime"), (case, _) in cases
        for (i, G) in enumerate((5, 10, 20))
            r0 = only(r for r in rows if r.equation == eqid && r.case == case && r.supplementaryOrder == 0 && abs(r.ppw - G) < 0.6)
            r2 = only(r for r in rows if r.equation == eqid && r.case == case && r.supplementaryOrder == 2 && abs(r.ppw - G) < 0.6)
            o0, o2 = ordr(r0), ordr(r2)
            println(io, (i == 1 ? "$(eqid) & $(case == "hetero" ? "hetero." : case)" : " & "),
                @sprintf(" & %.1f & ", r0.ppw), sci(r0.rms), " & ", sci(r2.rms), " & ", @sprintf("%.2f", r2.rms / r0.rms), " & ",
                (isfinite(o0) ? @sprintf("%.2f/%.2f", o0, o2) : "--"), "\\\\")
        end
    end
    println(io, "\\hline\\end{tabular}")
    println(io, "\\end{table}")
end
jldsave(joinpath(OUT, "suppOrderMarch.jld2"); rows)
println("\nmarch"); for r in rows
    @printf("%-16s so=%d %-6s ppw %5.1f steps %4d  rms %.3e  max %.3e  order %s\n", r.equation, r.supplementaryOrder,
        r.case, r.ppw, r.nsteps, r.rms, r.maxerr, string(round(ordr(r), digits=2)))
end
