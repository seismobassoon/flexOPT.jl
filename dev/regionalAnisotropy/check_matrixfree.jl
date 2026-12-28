# Matrix-free operator against the assembled one, then its march against the steady state. D^l = y_l D.
# usage: julia check_matrixfree.jl points "flags;..." [Float32] [degree]
const PROPORTIONAL = true
include(joinpath(@__DIR__, "env.jl")); include(joinpath(@__DIR__, "cases.jl"))
include(joinpath(ROOT, "helpers", "regionalMatrixFree.jl")); using .RegionalMatrixFree; const MF = RegionalMatrixFree
points = parse(Int, ARGS[1]); G = 6.0; T = "Float32" in ARGS ? Float32 : Float64; degree = parse(Int, get(filter(a -> tryparse(Int, a) !== nothing, ARGS), 2, "-1"))
k = kernels(points); tols = parse.(Float64, split(get(ENV, "TOL", T == Float32 ? "1e-7" : "1e-12"), ","))
function matrixFree(b; T=T, degree=degree, kw...)
    f = [b.variable ? 1 + 0.15 * sin(3.0d / Vs) : 1.0 for d in b.dist]; y = weights[1]; r_ = b.s
    function constants(r)
        q = [profile(r, d, b.variable) for d in b.dist]; g(i) = [r_ * v[i] for v in q]; e = r.d[1]
        D = b.visco ? (A=r_ * e.A / y .* f, C=r_ * e.C / y .* f, F=r_ * e.F / y .* f, L=r_ * e.L / y .* f, N=r_ * e.N / y .* f) : nothing
        TIConstants(r.axis; A=g(1), C=g(2), F=g(3), L=g(4), N=g(5), ρ=[density(r, d, b.variable) for d in b.dist], D)
    end
    matrixFreeOperator(k, [constants(upper), constants(lower)], b.sys.surfaces, b.visco ? rates2 .* b.dt : Float64[], collect(weights); shape=size(b.x), imposed=b.imposed, opt=b.sys.opt, T, degree, kw...)
end
for name in split(ARGS[2], ";")
    has(f) = f in split(name, ",")
    b = build(k, G; visco=has("visco"), variable=has("variable"), surface=has("surface"), margin=5); sys = b.sys; Random.seed!(3)
    op = matrixFree(b); L = length(sys.β)
    u = randn(size(sys.X, 2)); x = toDevice(op, u); y = similar(x)
    A = sys.blocks[1][3]; for l in 1:L; A = A - sys.β[l] * sys.blocks[l+1][3]; end
    B = sum(sys.blocks[1]); for l in 1:L; B = B - sys.β[l] * sum(sys.blocks[l+1]); end
    err(M, which) = (e = sys.X' * (M * (sys.X * u)); v = toOwn(op, applyS!(y, op, x; which)); norm((v-e)[b.free]) / norm(e[b.free]))
    e1, e2 = err(A, :A), err(B, :S); applyS!(y, op, x); t = @elapsed for _ in 1:20; applyS!(y, op, x); end
    @printf("OPT%d %s degree %d %-24s product: K₊+M %.1e, Ks %.1e; %.2f ms\n", points, T, degree, name, e1, e2, 50t); flush(stdout)
    λ = exp(im * ω * b.dt); S, Sx, X, _ = harmonicOperator(sys, λ, b.free); g = RegionalAnisotropy.memoryFactors(sys, λ)
    v = zeros(ComplexF64, size(X, 2)); v[b.fixed] = exactOwn(b, 0.22, randn(ComplexF64, 6))[b.fixed]; v[b.free] = S \ -(Sx * v[b.fixed])
    # steady state on the slots, continued nodes included (exact continuation at this frequency)
    U = X * v; NP = length(sys.owner); LI = LinearIndices(sys.owner)
    function onSlots(factor)
        d = reshape(Array(toDevice(op, real.(factor .* v))), 3, :)
        for (q, (s, J, _)) in enumerate(op.sys.ghosts), f in 1:3; d[f, prod(op.N)+q] = real(factor * U[(s-1)*3NP+(f-1)*NP+LI[J]]); end
        r = similar(x); copyto!(r, vec(d)); r
    end
    for tol in tols
    start = (onSlots(1 / λ), onSlots(1), [onSlots(q) for q in g]); worst = Ref(0.0); steps = round(Int, 2 / b.dt); ref = norm(v)
    t = @elapsed m = matrixFreeMarch(op, steps; start, fixedValues=n -> onSlots(λ^n), tol, each=(n, z) -> (worst[] = max(worst[], norm(toOwn(op, z) - real(v * λ^n)) / ref / abs(λ)^n)))
    @printf("     march, tolerance %.0e, %d steps, against the steady state: %.1e; %.1f iterations per step (at most %d), %.0f s\n", tol, steps, worst[], sum(m.iterations) / steps, maximum(m.iterations), t); flush(stdout)
    end
end
