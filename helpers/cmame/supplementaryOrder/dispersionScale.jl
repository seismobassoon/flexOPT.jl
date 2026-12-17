#!/usr/bin/env julia
# helpers/cmame/supplementaryOrder/dispersionScale.jl  (Claude-authored, 16 Dec 2026; no src/ change)
#
# Does the OPT3 recipe with supplementaryOrder = 2 depend on the absolute grid spacing?
# Relative phase-velocity error (von Neumann, homogeneous, Courant 0.18) of recipes built at
# Δx = 1, Δx = 2π/40 (the 20-ppw grid of suppOrder.jl / suppOrderMarch.jl) and Δx = 0.01,
# for supplementaryOrder 0 and 2. For s = 0 the result does not depend on Δx; see README.
# Usage: julia --project=. helpers/cmame/supplementaryOrder/dispersionScale.jl
include(joinpath(@__DIR__, "..", "cmame_common.jl"))
using Printf

cm_equation(id) = only(filter(e -> e.equation == id, EQUATIONS))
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

rows = NamedTuple[]
for eqid in ("1DsismoTime", "2DacousticTime")
    equation = cm_equation(eqid); c = characteristic_speed(equation); d = equation.space_dimension
    dirs = d == 1 ? [("axis", [1.0])] : [("axis", [1.0, 0.0]), ("diagonal", [1, 1] ./ sqrt(2))]
    for (dxname, dx) in (("1", 1.0), ("2pi/40", 2pi / 40), ("0.01", 0.01)), so in (0, 2)
        dt = CFL_RUN * dx / c
        nm = try
            so_recipe(equation, so, dx, dt)
        catch err
            # 2-D, Δx = 0.01 (s = 0 and s = 2): the Float64 hierarchical inverse trips its own constraint
            # check (src/motorsOPT/others.jl, "hierarchical Taylor constraints were not preserved").
            msg = sprint(showerror, err); println("$(eqid) dx=$(dxname) so=$(so): recipe failed: ", first(msg, 120))
            continue
        end
        m = homogeneous_mapping(nm, equation)
        for (dname, u) in dirs, G in (5.0, 10.0, 20.0)
            θ = 2pi / G
            ex = c * θ / dx * dt
            e = physical_root(amplification_roots(nm, equation, θ .* u, m), ex) / ex - 1
            push!(rows, (; equation=eqid, dx=dxname, supplementaryOrder=so, direction=dname, ppw=G, phase_error=e))
            @printf("%-15s dx=%-7s so=%d %-8s ppw %4.1f  phase-velocity error % .4e\n", eqid, dxname, so, dname, G, e)
        end
    end
end
open(joinpath(@__DIR__, "dispersionScale.csv"), "w") do io
    println(io, "equation,dx,supplementaryOrder,direction,ppw,relative_phase_velocity_error")
    for r in rows; println(io, join((r.equation, r.dx, r.supplementaryOrder, r.direction, r.ppw, r.phase_error), ",")); end
end
