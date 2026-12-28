# Time marches with the anisotropic free surface (helpers/anisotropicFreeSurface.jl), implicit.
# 1. tilted plane: starts from the exact Rayleigh wave, imposed near the box sides; error after 4 periods;
# 2. closed body (disk or ball), all free surface, random start: growth over a long run.
# usage: julia check_surface_march.jl 2D|3D [plane|body|both] [elastic|visco|both] [G values]
include(joinpath(@__DIR__, "env.jl"))
include(joinpath(@__DIR__, "..", "..", "helpers", "anisotropicFreeSurface.jl"))
using Random
const DIM = length(ARGS) > 0 ? ARGS[1] : "2D"; const N = DIM == "2D" ? 2 : 3
const PART = length(ARGS) > 1 ? ARGS[2] : "both"
const MEDIA = get(Dict("elastic" => (false,), "visco" => (true,)), length(ARGS) > 2 ? ARGS[3] : "both", (false, true))
const Gs = length(ARGS) > 3 ? parse.(Float64, ARGS[4:end]) : (N == 2 ? [8.0, 16.0] : [6.0])
include(joinpath(@__DIR__, "surfaceCases.jl"))
luSolver(S) = (F = lu(S); b -> F \ b)
const axis = N == 2 ? (sind(50), 0.0, cosd(50)) : (0.3, 0.5, 0.81)

for visco in MEDIA, G in (PART == "body" ? Float64[] : Gs)
    b = build(G, axis, visco); sys = b.sys; m = sys.map
    waves = rayleigh(b.cω, tangent); all_ = onNodes(waves, vec(b.position)); own = onNodes(waves, b.position[m.ownIndex])
    x0 = ntuple(i -> (sys.shape[1] + 1) / 2 + 0.137i, N)
    at(t) = exp(im * ω * t)
    low(l) = ratesPhys[l] / (im * ω + ratesPhys[l])
    gradient = reduce(vcat, [sum(gradientOf(d, k) * exp(-im * sum(k .* (b.h .* (g.xb .- x0)))) for (d, k) in waves) * b.h for g in m.ghosts])
    start = (real(all_ .* at(-b.dt)), real(all_), [real(low(l) .* all_ .* at(-b.dt)) for l in 1:sys.L],
        [real(low(l) .* all_) for l in 1:sys.L], [real(low(l) .* gradient) for l in 1:sys.L])
    steps = round(Int, 4 / b.dt)
    t = @elapsed u = anisotropicMarch(sys, steps; solve=luSolver, start, fixed=b.fixed, fixedValues=n -> real(own[b.fixed] .* at(n * b.dt)))
    # norm of the difference with the exact field at the final time, free nodes only
    rows = [p + (f - 1) * sys.Np for f in 1:N for p in m.ownIndex][b.free]
    exact = real(own .* at(steps * b.dt))[b.free]
    @printf("%s %s Rayleigh march, G = %.0f, %d steps (%.0f s): error %.3e\n", DIM, visco ? "viscoelastic" : "elastic", G, steps, t, norm(u[rows] .- exact) / norm(exact))
    flush(stdout)
end

R = N == 2 ? 14.0 : 5.0; n = 2ceil(Int, R + 6) + 1; shape = ntuple(_ -> n, N); centre = ntuple(i -> (n + 1) / 2 + 0.137i, N)
φ(p) = sqrt(sum(abs2, p .- centre)) - R
foot(p) = (r = sqrt(sum(abs2, p .- centre)); nn = (p .- centre) ./ max(r, 1e-9); (centre .+ R .* nn, nn, r - R))
for visco in (PART == "plane" ? () : MEDIA)
    dtc = 0.3 / Vp; s = dtc^2                        # h = 1
    c = tiVoigt(base..., axis); D = visco ? [tiVoigt(r..., axis) for r in relax] : Matrix{Float64}[]
    rates = visco ? relaxationRates(2, 0.01, 0.1) .* dtc : Float64[]
    ls = flexOPT.levelSetFromFunction(p -> φ(Tuple(p)), ntuple(_ -> collect(1.0:n), N))
    sys = anisotropicSystem(m -> tiAssemble(recipe, m), scheme, ls, fill(c * s, shape), [fill(d * s, shape) for d in D], rates, ones(shape), ch.vars;
        foot, stiffnessAt=_ -> c * s, relaxationAt=[(_ -> d * s) for d in D])
    Random.seed!(1); nOwn = size(sys.map.E, 2); u0 = sys.map.E * randn(nOwn)
    z() = zeros(length(u0)); start = (u0, copy(u0), [z() for _ in 1:sys.L], [z() for _ in 1:sys.L], [zeros(size(sys.map.G, 1)) for _ in 1:sys.L])
    steps = round(Int, 1000 / Vs / dtc); marks = Float64[]; global peak = 0.0
    own = [p + (f - 1) * sys.Np for f in 1:N for p in sys.map.ownIndex]
    # rigid motions are free: only the strain-carrying part is meaningful, so the rigid part is projected out
    pos = [Tuple(CartesianIndices(shape)[p]) .- centre for p in sys.map.ownIndex]; np = length(pos)
    rigid = zeros(N * np, N + N * (N - 1) ÷ 2)
    for f in 1:N; rigid[(f-1)*np+1:f*np, f] .= 1; end
    global col = N
    for a in 1:N, b in a+1:N; global col += 1; rigid[(a-1)*np+1:a*np, col] .= [q[b] for q in pos]; rigid[(b-1)*np+1:b*np, col] .= [-q[a] for q in pos]; end
    Qr = Matrix(qr(rigid).Q)
    t = @elapsed anisotropicMarch(sys, steps; solve=luSolver, start, each=(k, u) -> begin
        v = u[own]; global peak = max(peak, norm(v - Qr * (Qr' * v)))
        k % (steps ÷ 8) == 0 && (push!(marks, peak); global peak = 0.0)
    end)
    @printf("%s %s free %s, R = %.0f, %d ghosts, %d steps = 1000 h/Vs (%.0f s)\n   largest |u| (rigid motion removed) in 8 windows, start %.2e: %s\n",
        DIM, visco ? "viscoelastic" : "elastic", N == 2 ? "disk" : "ball", R, length(sys.map.ghosts), steps, t, norm(u0[own]), join([@sprintf("%.2e", v) for v in marks], " "))
    flush(stdout)
end
