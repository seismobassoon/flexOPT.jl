# Matrix-free operator with a fluid region against the assembled one, then its march against the steady state.
# usage: julia check_fluid_matrixfree.jl points "flags;..." [Float32]      flags as in check_fluid.jl. ENV TOL
const PROPORTIONAL = true
include(joinpath(@__DIR__, "env.jl")); include(joinpath(@__DIR__, "fluid_cases.jl"))
include(joinpath(ROOT, "helpers", "regionalMatrixFree.jl")); using .RegionalMatrixFree
points = parse(Int, ARGS[1]); T = "Float32" in ARGS ? Float32 : Float64; k = kernels(points); tols = parse.(Float64, split(get(ENV, "TOL", T == Float32 ? "1e-6" : "1e-12,1e-6"), ","))
for name in split(ARGS[2], ";")
    has(f) = f in split(name, ",")
    b = buildFluid(k, 6.0; above=!has("below"), visco=has("visco"), variable=has("variable"), surface=has("surface"), margin=5); sys = b.sys; Random.seed!(3); L = length(sys.β); s_ = b.s
    f = [b.variable ? 1 + 0.15 * sin(3.0d / Vs) : 1.0 for d in b.dist]; q = [profile(b.solid, d, b.variable) for d in b.dist]; g(i) = [s_ * v[i] for v in q]; e_ = b.solid.d[1]
    D = b.visco ? map(v -> s_ * v / weights[1] .* f, e_) : nothing
    S_ = TIConstants(b.solid.axis; A=g(1), C=g(2), F=g(3), L=g(4), N=g(5), ρ=[density(b.solid, d, b.variable) for d in b.dist], D)
    F_ = fluidConstants(κ=[s_ * fluidModulus(b.fluid, d, b.variable) for d in b.dist], ρ=[fluidDensity(b.fluid, d, b.variable) for d in b.dist])
    op = matrixFreeOperator(k, b.above ? [F_, S_] : [S_, F_], sys.surfaces, b.visco ? rates2 .* b.dt : Float64[], collect(weights); shape=size(b.x), imposed=b.imposed, opt=sys.opt, T)
    n = size(sys.X, 2); act = activeUnknowns(sys); u = zeros(n); u[act] = randn(length(act)); x = toDevice(op, u); y = similar(x)
    A = sys.blocks[1][3]; for l in 1:L; A = A - sys.β[l] * sys.blocks[l+1][3]; end
    B = sum(sys.blocks[1]); for l in 1:L; B = B - sys.β[l] * sum(sys.blocks[l+1]); end
    Nown = length(b.own); wet = [sys.regions[sys.owner[b.own[mod1(q, Nown)]]].fluid for q in b.free]
    err(M, which) = (e = sys.X' * (M * (sys.X * u)); v = toOwn(op, applyS!(y, op, x; which)); maximum(norm((v-e)[b.free][m]) / norm(e[b.free][m]) for m in (wet, .!wet)))
    @printf("OPT%d %s %-28s product: K₊+M %.1e, Ks %.1e\n", points, T, name, err(A, :A), err(B, :S)); flush(stdout)
    λ = exp(im * ω * b.dt); S, Sx, X, _ = harmonicOperator(sys, λ, b.free); gl = RegionalAnisotropy.memoryFactors(sys, λ)
    v = zeros(ComplexF64, n); v[b.fixed] = exactFluid(b, 0.22, randn(ComplexF64, 4))[b.fixed]; v[b.free] = S \ -(Sx * v[setdiff(1:n, b.free)])
    U = X * v; NP = length(sys.owner); LI = LinearIndices(sys.owner)
    function onSlots(factor)
        d = reshape(Array(toDevice(op, real.(factor .* v))), 3, :)
        for (q, (s, J, _)) in enumerate(op.sys.ghosts), f in 1:3; d[f, prod(op.N)+q] = real(factor * U[(s-1)*3NP+(f-1)*NP+LI[J]]); end
        r = similar(x); copyto!(r, vec(d)); r
    end
    for tol in tols
        start = (onSlots(1 / λ), onSlots(1), [onSlots(q) for q in gl]); worst = zeros(2); steps = round(Int, 2 / b.dt)
        t = @elapsed m = matrixFreeMarch(op, steps; start, fixedValues=n -> onSlots(λ^n), tol, each=(n, z) -> (d = (toOwn(op, z)-real(v * λ^n))[b.free] ./ abs(λ)^n;
            for (i, m) in enumerate((.!wet, wet)); worst[i] = max(worst[i], norm(d[m]) / norm(v[b.free][m])); end))
        @printf("     march, tolerance %.0e, %d steps, against the steady state: u %.1e, φ %.1e; %.1f iterations per step (at most %d), %.0f s\n", tol, steps, worst..., sum(m.iterations) / steps, maximum(m.iterations), t); flush(stdout)
    end
end
