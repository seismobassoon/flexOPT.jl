# Growth of the elastic free march, from the eigenvalues: with K₋ = K₊, A z + B = 0, z = λ + 1/λ; stable if every z is real, in [-2, 2].
# Printed: growth rate log|λ| per unit of time (× Vs/h: per node crossed), and how many modes grow faster than 1e-6.
# usage: julia fluid_stability.jl dim points G "flags;..."    flags as in check_fluid.jl, plus sym | symK | symC, r<radius>, s<sigma>, g<γ>
include(joinpath(@__DIR__, "env.jl")); include(joinpath(@__DIR__, "fluid_cases.jl"))
BLAS.set_num_threads(Threads.nthreads())
dim, points = parse.(Int, ARGS[1:2]); G = parse(Float64, ARGS[3]); k = kernels(points, dim)
for name in split(ARGS[4], ";")
    has(f) = f in split(name, ","); num(c, d) = (i = findfirst(f -> startswith(f, c) && tryparse(Float64, f[2:end]) !== nothing, split(name, ",")); i === nothing ? d : parse(Float64, split(name, ",")[i][2:end]))
    b = buildFluid(k, G; above=!has("below"), variable=has("variable"), surface=has("surface"), size_=num("n", 2.0), margin=points,
        opt=RegionalAnisotropy.Options(q=Int(num("q", 2)), qWet=Int(num("w", points == 5 ? 3 : 2)), rWet=num("r", points == 5 ? 4.5 : 3.5), sigma=num("s", 2.0), γ=num("g", 10.0)), sym=has("sym"))
    X = b.sys.X[:, b.free]; on(K) = Matrix(transpose(X) * (K * X)); K = b.sys.blocks[1]
    # to see where the growth comes from: symK only the blocks, symC only the coupling (sym: everything, `symmetrised`)
    Nown = length(b.own); wet = [b.sys.regions[b.sys.owner[b.own[mod1(q, Nown)]]].fluid for q in b.free]; A0, B0 = on(K[3]), on(K[2]); dry = .!wet
    if has("symK"); for r in (wet, dry), Y in (A0, B0); Y[r, r] = (Y[r, r] + Y[r, r]') / 2; end; end
    if has("symC")
        # solid: -C (1,-2,1) φ;  fluid: + Cᵀ (stiffness weights) u
        C = -(A0[dry, wet]); a = sum(A0[wet, dry] .* C') / sum(abs2, C); m = sum(B0[wet, dry] .* C') / sum(abs2, C)
        A0[wet, dry] = a .* C'; B0[wet, dry] = m .* C'
    end
    sym = norm(on(K[1] - K[3])) / norm(on(K[3])); t = @elapsed z = eigvals(-(A0 \ B0))
    λ = [(l = (v + sqrt(complex(v^2 - 4))) / 2; log(max(abs(l), 1 / abs(l)))) for v in complex.(z)] .* (b.h / Vs / b.dt)
    q = sortperm(λ; rev=true)[1:4]; freq = [abs(acos(clamp(real(z[i]) / 2, -1, 1))) / b.dt * b.h / Vs for i in q]
    @printf("%d-D OPT%d %-26s n=%d K₋≠K₊ %.0e growth × h/Vs %s at ωh/Vs %s, %d growing (%.0f s)\n", dim, points, name, length(z), sym,
        join([@sprintf("%.1e", max(λ[i], 0)) for i in q], " "), join([@sprintf("%.1f", f) for f in freq], " "), count(>(1e-6), λ), t); flush(stdout)
end
