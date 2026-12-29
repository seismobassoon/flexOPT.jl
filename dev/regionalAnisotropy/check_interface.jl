# Steady state across a tilted interface between two axes, against the exact solution.
# usage: julia check_interface.jl points "flags;flags;..." G...     flags among visco, variable, surface, same (comma separated, or none)
include(joinpath(@__DIR__, "env.jl")); include(joinpath(@__DIR__, "cases.jl"))
Gs = parse.(Float64, ARGS[3:end])
points = parse(Int, ARGS[1]); k = kernels(points); Random.seed!(4); starts = [randn(ComplexF64, 6) for _ in 1:3]; slow = (0.1, 0.22, 0.35)
for name in split(ARGS[2], ";")
    flags = split(name, ","); has(f) = f in flags; errors = zeros(3, length(Gs))
    for (g, G) in enumerate(Gs)
        t = @elapsed begin
            b = build(k, G; visco=has("visco"), variable=has("variable"), surface=has("surface"), same=has("same"))
            S, Sx = harmonicOperator(b.sys, exp(im * ω * b.dt), b.free); F = lu(S)
            for c in 1:3
                e = exactOwn(b, slow[c], starts[c]); x = F \ -(Sx * e[b.fixed])
                errors[c, g] = norm(x - e[b.free]) / norm(e[b.free])
            end
        end
        @printf("OPT%d %-22s G = %2.0f: errors %s  (%.0f s, %.1f GB)\n", points, name, G, join([@sprintf("%.2e", v) for v in errors[:, g]], "  "), t, Sys.maxrss() / 1e9); flush(stdout)
        GC.gc()
    end
    length(Gs) > 1 && println("  orders: ", join([@sprintf("%.2f", log(errors[c, end-1] / errors[c, end]) / log(Gs[end] / Gs[end-1])) for c in 1:3], "  "))
end
