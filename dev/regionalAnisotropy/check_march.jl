# Time march against the steady state: started and driven at the sides by the solution of `harmonicOperator`, it must follow
# it to round-off (elastic or viscoelastic); then a long free march for stability. usage: julia check_march.jl points "flags;..." [free steps]
include(joinpath(@__DIR__, "env.jl")); include(joinpath(@__DIR__, "cases.jl"))
points = parse(Int, ARGS[1]); G = 6.0; nFree = length(ARGS) > 2 ? parse(Int, ARGS[3]) : 3000; k = kernels(points)
for name in split(ARGS[2], ";")
    flags = split(name, ","); has(f) = f in flags
    b = build(k, G; visco=has("visco"), variable=has("variable"), surface=has("surface"), margin=9); sys = b.sys; λ = exp(im * ω * b.dt)
    S, Sx, X, _ = harmonicOperator(sys, λ, b.free); Random.seed!(3)
    u = zeros(ComplexF64, size(X, 2)); u[b.fixed] = exactOwn(b, 0.22, randn(ComplexF64, 6))[b.fixed]; u[b.free] = S \ -(Sx * u[b.fixed])
    U = X * u; g = RegionalAnisotropy.memoryFactors(sys, λ); L = length(g); Nown = length(sys.ownNodes); LI = LinearIndices(sys.owner)
    rank = zeros(Int, length(LI)); rank[sys.ownNodes] .= 1:Nown
    p = [L == 0 ? zeros(ComplexF64, size(c.Q, 1)) : RegionalAnisotropy.harmonicP(c, g, sys.β) * u[[rank[LI[J]] + (f - 1) * Nown for f in 1:3 for J in c.pts]] for (_, _, _, c) in sys.ghosts]
    start = (real(U / λ), real(U), [real(q * U / λ) for q in g], [real(q * U) for q in g], real.(p), [real.(q .* p) for q in g])
    period = round(Int, 1 / b.dt); worst = Ref(0.0)
    t = @elapsed regionalMarch(sys, 4period; solve=A -> (F = lu(A); r -> F \ r), start, fixed=b.fixed, fixedValues=n -> real(u[b.fixed] * λ^n),
        each=(n, v) -> (e = real(U * λ^n); worst[] = max(worst[], norm(v - e) / norm(real(U)) / abs(λ)^n)))
    @printf("OPT%d %-22s march of 4 periods (%d steps) against the steady state: %.1e (%.0f s)\n", points, name, 4period, worst[], t); flush(stdout)
    own = onOwnNodes(sys)[b.free]; v0 = zeros(size(X, 1)); r0 = zeros(size(X, 2)); r0[b.free] .= randn(length(b.free)); v0 .= sys.X * r0; amp = Float64[]
    small = [zeros(size(c.Q, 1)) for (_, _, _, c) in sys.ghosts]; w = [zero(v0) for _ in 1:L]
    regionalMarch(sys, nFree; solve=A -> (F = lu(A); r -> F \ r), start=(v0, copy(v0), w, w, small, [small for _ in 1:L]), fixed=b.fixed, fixedValues=n -> 0.0,
        each=(n, v) -> n % (nFree ÷ 6) == 0 && (push!(amp, norm(v[own])); @printf("     free march, step %d: |u| = %.3e\n", n, amp[end]); flush(stdout)))
end
