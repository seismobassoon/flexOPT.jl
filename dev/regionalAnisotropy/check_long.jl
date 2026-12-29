# Free march from noise with a free surface and two interfaces (`fluids`: ocean, two solids, liquid core). usage: julia check_long.jl points visco|elastic steps [tolerance] [Float64] [fluids]
include(joinpath(@__DIR__, "layered.jl"))
points, visco, steps = parse(Int, ARGS[1]), ARGS[2] == "visco", parse(Int, ARGS[3]); tol = length(ARGS) > 3 && tryparse(Float64, ARGS[4]) !== nothing ? parse(Float64, ARGS[4]) : 1e-6
T = "Float64" in ARGS ? Float64 : Float32
op = layered(kernels(points), (20, 20, 44); visco, T, fluids="fluids" in ARGS); Random.seed!(1)
own = op.sys.ownNodes; v = zeros(3length(own)); act = activeUnknowns(op.sys); v[act] = randn(length(act)); f = Array(op.free)
x = toDevice(op, v); x .*= repeat(f; inner=3)[1:3length(f)] |> z -> [z; zeros(T, length(x) - length(z))]
RegionalMatrixFree.continue!(op, x); zero_ = [zero(x) for _ in op.y]; t0 = time()
liquid = [r.fluid for r in op.sys.regions]; o = zeros(Int, op.N); o[CartesianIndices(op.n).+CartesianIndex(op.h, op.h, op.h)] .= op.sys.owner; wet = [q > 0 && liquid[q] for q in vec(o)]
old = [copy(x), copy(x)]                            # |u| in the solids; in the fluids |p| = |second difference of φ|
n(z) = (a = reshape(view(z, 1:3length(f)), 3, :); norm(a[:, .!wet]))
pressure(z) = norm(reshape(view(z .- 2 .* old[2] .+ old[1], 1:3length(f)), 3, :)[1, wet])
m = matrixFreeMarch(op, steps; start=(x, copy(x), zero_), tol, each=(q, u) -> ((q in (20, 100, 500) || q % (steps ÷ 8) == 0) && (@printf("OPT%d %s %s step %6d: |u| = %.3e, |p| = %.3e (%.0f s)\n", points, ARGS[2], T, q, n(u), pressure(u), time() - t0); flush(stdout)); old[1] .= old[2]; old[2] .= u))
@printf("iterations per step %.1f, at most %d\n", sum(m.iterations) / steps, maximum(m.iterations))
