# Free march from noise with a free surface and two interfaces. usage: julia check_long.jl points visco|elastic steps [tolerance] [Float64]
include(joinpath(@__DIR__, "layered.jl"))
points, visco, steps = parse(Int, ARGS[1]), ARGS[2] == "visco", parse(Int, ARGS[3]); tol = length(ARGS) > 3 ? parse(Float64, ARGS[4]) : 1e-6
T = "Float64" in ARGS ? Float64 : Float32
op = layered(kernels(points), (20, 20, 44); visco, T); Random.seed!(1)
own = op.sys.ownNodes; v = randn(3length(own)); f = Array(op.free)
x = toDevice(op, v); x .*= repeat(f; inner=3)[1:3length(f)] |> z -> [z; zeros(T, length(x) - length(z))]
RegionalMatrixFree.continue!(op, x); zero_ = [zero(x) for _ in op.y]; t0 = time()
n(z) = norm(view(z, 1:3length(f)))
m = matrixFreeMarch(op, steps; start=(x, copy(x), zero_), tol, each=(q, u) -> (q in (20, 100, 500) || q % (steps ÷ 8) == 0) && (@printf("OPT%d %s %s step %6d: |u| = %.3e (%.0f s)\n", points, ARGS[2], T, q, n(u), time() - t0); flush(stdout)))
@printf("iterations per step %.1f, at most %d\n", sum(m.iterations) / steps, maximum(m.iterations))
