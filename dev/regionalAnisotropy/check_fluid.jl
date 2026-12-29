# Steady state of a fluid against the anisotropic solid, tilted plane, 1-D, 2-D or 3-D, against the exact solution.
# usage: julia check_fluid.jl dim points "flags;flags;..." G...   flags: above | below (the fluid), visco, variable, surface, w2 | w3 | w4 (degree of the
# continuation at the fluid-solid surface), q2 | q3 (at the other surfaces), r3.5 | r4.5 | r5.5, s3 (radius and width of the fit), sym (symmetric matrices). ENV SIZE
include(joinpath(@__DIR__, "env.jl")); include(joinpath(@__DIR__, "fluid_cases.jl"))
dim, points = parse.(Int, ARGS[1:2]); Gs = parse.(Float64, ARGS[4:end]); k = kernels(points, dim); Random.seed!(4); starts = [randn(ComplexF64, 4) for _ in 1:3]; slow = dim == 1 ? (0.0, 0.0, 0.0) : (0.1, 0.22, 0.35)
size_ = parse(Float64, get(ENV, "SIZE", dim == 3 ? "1" : "2"))
for name in split(ARGS[3], ";")
    has(f) = f in split(name, ","); last_ = nothing; degree(c, d) = (i = findfirst(f -> has("$c$f"), 2:4); i === nothing ? d : i + 1)
    opt = RegionalAnisotropy.Options(γ=parse(Float64, get(ENV, "GAMMA", "10")), q=degree("q", 2), qWet=degree("w", points == 5 ? 3 : 2), rWet=has("r3.5") ? 3.5 : has("r5.5") ? 5.5 : has("r4.5") || points == 5 ? 4.5 : 3.5, sigma=has("s3") ? 3.0 : 2.0)
    for G in Gs
        t = @elapsed begin
            b = buildFluid(k, G; above=!has("below"), visco=has("visco"), variable=has("variable"), surface=has("surface"), size_, opt, sym=has("sym"))
            S, Sx = harmonicOperator(b.sys, exp(im * ω * b.dt), b.free); F = lu(S); act = b.fixed
            Nf = setdiff(1:3length(b.own), b.free); at = indexin(b.fixed, Nf)
            E = [(e = exactFluid(b, slow[c], starts[c]); errorsOf(b, F \ -(Sx[:, at] * e[b.fixed]), e)) for c in 1:3]
        end
        order = last_ === nothing ? "" : @sprintf("  order u %.1f, φ %.1f", ntuple(i -> log(maximum(e[i] for e in last_[2]) / maximum(e[i] for e in E)) / log(G / last_[1]), 2)...)
        @printf("%d-D OPT%d %-28s G = %2.0f: u %s   φ %s%s  (%.0f s)\n", dim, points, name, G, join([@sprintf("%.2e", e[1]) for e in E], " "), join([@sprintf("%.2e", e[2]) for e in E], " "), order, t); flush(stdout)
        last_ = (G, E); GC.gc()
    end
end
