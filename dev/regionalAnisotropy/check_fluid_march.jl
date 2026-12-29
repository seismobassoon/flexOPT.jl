# Time march of the fluid-solid system: 4 periods against its steady state, then a long free march from random values.
# usage: julia check_fluid_march.jl dim points "flags;..." [free steps] [G]      flags as in check_fluid.jl
include(joinpath(@__DIR__, "env.jl")); include(joinpath(@__DIR__, "fluid_cases.jl"))
dim, points = parse.(Int, ARGS[1:2]); nFree = length(ARGS) > 3 ? parse(Int, ARGS[4]) : 3000; G = length(ARGS) > 4 ? parse(Float64, ARGS[5]) : 6.0; k = kernels(points, dim)
for name in split(ARGS[3], ";")
    has(f) = f in split(name, ","); degree(c, d) = (i = findfirst(f -> has("$c$f"), 2:4); i === nothing ? d : i + 1)
    b = buildFluid(k, G; above=!has("below"), visco=has("visco"), variable=has("variable"), surface=has("surface"), size_=dim == 3 ? 1.0 : 2.0,
        opt=RegionalAnisotropy.Options(q=degree("q", 2), qWet=degree("w", points == 5 ? 3 : 2), rWet=points == 5 ? 4.5 : 3.5), sym=has("sym"))
    sys = b.sys; λ = exp(im * ω * b.dt); S, Sx, X, _ = harmonicOperator(sys, λ, b.free); Random.seed!(3); n = size(X, 2)
    u = zeros(ComplexF64, n); u[b.fixed] = exactFluid(b, dim == 1 ? 0.0 : 0.22, randn(ComplexF64, 4))[b.fixed]
    others = setdiff(1:n, b.free); u[b.free] = S \ -(Sx * u[others])
    U = X * u; g = RegionalAnisotropy.memoryFactors(sys, λ); L = length(g); Nown = length(sys.ownNodes); LI = LinearIndices(sys.owner)
    rank = zeros(Int, length(LI)); rank[sys.ownNodes] .= 1:Nown
    p = [L == 0 ? zeros(ComplexF64, size(c.Q, 1)) : RegionalAnisotropy.harmonicP(c, g, sys.β) * u[[rank[LI[J]] + (f - 1) * Nown for f in 1:3 for J in c.pts]] for (_, _, _, c) in sys.ghosts]
    start = (real(U / λ), real(U), [real(q * U / λ) for q in g], [real(q * U) for q in g], real.(p), [real.(q .* p) for q in g])
    period = round(Int, 1 / b.dt); worst = Ref(0.0); solve(A) = (F = lu(A); r -> F \ r)
    t = @elapsed regionalMarch(sys, 4period; solve, start, fixed=b.fixed, fixedValues=n -> real(u[b.fixed] * λ^n),
        each=(n, v) -> (e = real(U * λ^n); worst[] = max(worst[], norm(v - e) / norm(real(U)) / abs(λ)^n)))
    @printf("%d-D OPT%d %-28s march of 4 periods (%d steps) against the steady state: %.1e (%.0f s)\n", dim, points, name, 4period, worst[], t); flush(stdout)
    wet = [sys.regions[sys.owner[sys.ownNodes[mod1(q, Nown)]]].fluid for q in b.free]; place = onOwnNodes(sys)[b.free]; solid, fluid = place[.!wet], place[wet]
    r0 = zeros(n); r0[b.free] .= randn(length(b.free)); r0[b.free[wet]] .*= b.fluid.ρ * b.fluid.c / b.h / 6; v0 = sys.X * r0
    small() = [zeros(size(c.Q, 1)) for (_, _, _, c) in sys.ghosts]; w() = [zero(v0) for _ in 1:L]; last2 = [copy(v0), copy(v0)]; amp = String[]
    regionalMarch(sys, nFree; solve, start=(v0, copy(v0), w(), w(), small(), [small() for _ in 1:L]), fixed=b.fixed, fixedValues=n -> 0.0, each=(n, v) -> begin
        n % (nFree ÷ 6) == 0 && push!(amp, @sprintf("%.2e/%.2e", norm(v[solid]), norm((v.-2 .* last2[2].+last2[1])[fluid])))
        last2[1], last2[2] = last2[2], v
    end)
    println("     free march, every $(nFree ÷ 6) steps, |u| in the solid / |p| in the fluid: ", join(amp, "  ")); flush(stdout)
end
