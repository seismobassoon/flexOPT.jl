# Time and memory of the matrix-free march. usage: julia cost_matrixfree.jl points n1 n2 n3 visco|elastic [steps]
include(joinpath(@__DIR__, "layered.jl")); const MF = RegionalMatrixFree
points = parse(Int, ARGS[1]); shape = Tuple(parse.(Int, ARGS[2:4])); visco = ARGS[5] == "visco"; steps = length(ARGS) > 5 ? parse(Int, ARGS[6]) : 10
k = kernels(points); layered(k, (16, 16, 44); visco)                                            # compilation
t = @elapsed op = layered(k, shape; visco)
columns = 3 * (shape[1] - 8) * (shape[2] - 8); b = bytesOf(op); Mb = (b.rows + b.continuation) / columns
@printf("build %.0f s = %.1f ms per column and surface; stored blocks %.0f kB per column and surface; medium %.0f B per node\n", t, 1e3t / columns, Mb / 1e3, b.medium / prod(op.N))
x = toDevice(op, randn(3length(op.sys.ownNodes))); y = zero(x)
MF.applyS!(y, op, x); tv = @elapsed for _ in 1:5; MF.applyK!(y, op, x, :A); end; ta = @elapsed for _ in 1:5; MF.applyS!(y, op, x); end
tb = @elapsed for _ in 1:5; MF.bandK!(y, op, x, op.KA); end; inner = count(c -> 0 < c < 0x80, Array(op.code))
@printf("one product %.1f ms, of which inner nodes %.1f ms (%.2f M nodes/s), stored blocks %.1f ms\n", 200ta, 200(tv - tb), 5inner / (tv - tb) / 1e6, 200(ta - tv + tb))
c = CartesianIndex(shape[1] ÷ 2, shape[2] ÷ 2, round(Int, 0.6shape[3])); ricker(q) = (a = (q - 30) / 10; (1 - 2a^2) * exp(-a^2))
source = (node=c, direction=(0.2, 0.3, 1.0), values=[ricker(q + l - 2) for q in 1:steps, l in 1:3])
matrixFreeMarch(op, 1; source, tol=1e-6); t = @elapsed m = matrixFreeMarch(op, steps; source, tol=1e-6)
@printf("march: %.0f ms per step, %.1f iterations per step, %.3f M nodes·steps/s; largest |u| %.2e\n", 1e3t / steps, sum(m.iterations) / steps, prod(shape) * steps / t / 1e6, maximum(abs, m.u))
