# Explicit march with the anisotropic free surface: predictor of dev/cutCells/spaiPredictor.jl (near27
# inside, local sparse inverse within `band` cells of the surface) on the 3-D tilted plane and the ball.
# With OPT3 the 27-point predictor is the operator itself, inverted approximately by Jacobi sweeps.
# The tensor of the implicit system is C - Σ β_l D^l: attenuation does not change its structure.
# usage: julia check_predictor.jl [elastic|visco]
include(joinpath(@__DIR__, "env.jl"))
include(joinpath(@__DIR__, "..", "..", "helpers", "anisotropicFreeSurface.jl"))
include(joinpath(@__DIR__, "..", "cutCells", "spaiPredictor.jl"))
const N = 3; const visco = length(ARGS) > 0 && ARGS[1] == "visco"
include(joinpath(@__DIR__, "surfaceCases.jl"))
const axis = (0.3, 0.5, 0.81)

b = build(6.0, axis, visco); sys = b.sys; m = sys.map; Nown = length(m.ownIndex)
freeNodes = filter(<=(Nown), b.free); Ns = length(freeNodes); CI = CartesianIndices(sys.shape)
nodes = [Tuple(CI[m.ownIndex[k]]) for k in freeNodes]
x0 = ntuple(i -> (sys.shape[1] + 1) / 2 + 0.137i, N); dist = [sum(normal .* (p .- x0)) for p in nodes]
A = sys.S[b.free, b.free]                                             # both sides field-major
pm = [k + (f - 1) * Ns for k in 1:Ns for f in 1:N]; Apm = A[pm, :]    # equations node by node, as spaiPredictor.jl
centre, diagonal = zeros(N, N, Ns), zeros(N, N, Ns)
for (i, j, v) in zip(findnz(Apm)...)
    k, e = fldmod1(i, N); f, q = fldmod1(j, Ns)
    centre[e, f, k] += v; q == k && (diagonal[e, f, k] += v)
end
inverse(B) = (C = similar(B); for k in axes(B, 3); C[:, :, k] = inv(B[:, :, k]); end; C)
C, D = inverse(centre), inverse(diagonal)
@printf("tilted plane, %d free nodes, %s\n", Ns, visco ? "viscoelastic" : "elastic")
for s in 0:2
    @printf("  no local inverse, %d sweeps: rho = %.3f\n", s, spaiRho(hybridPredictor(C, D, Apm, nothing, falses(Ns), s, Ns, N), Apm, N * Ns; its=150)[1])
end
const waves = rayleigh(b.cω, tangent); const all_ = onNodes(waves, vec(b.position)); const own = onNodes(waves, b.position[m.ownIndex])
at(t) = exp(im * ω * t); low(l) = ratesPhys[l] / (im * ω + ratesPhys[l])
gradient = reduce(vcat, [sum(gradientOf(d, k) * exp(-im * sum(k .* (b.h .* (g.xb .- x0)))) for (d, k) in waves) * b.h for g in m.ghosts])
start = (real(all_ .* at(-b.dt)), real(all_), [real(low(l) .* all_ .* at(-b.dt)) for l in 1:sys.L],
    [real(low(l) .* all_) for l in 1:sys.L], [real(low(l) .* gradient) for l in 1:sys.L])
steps = round(Int, 4 / b.dt); rows = [p + (f - 1) * sys.Np for f in 1:N for p in m.ownIndex][b.free]
exact = real(own .* at(steps * b.dt))[b.free]
march(solve) = anisotropicMarch(sys, steps; solve, start, fixed=b.fixed, fixedValues=n -> real(own[b.fixed] .* at(n * b.dt)))[rows]
implicit = march(S -> (F = lu(S); r -> F \ r)); @printf("  implicit: error against the exact wave %.3e\n", norm(implicit - exact) / norm(exact))
for bw in (2.0, 3.0)
    Q, isBand = spaiMatrix(Apm, nodes, dist, Ns, N, bw, 1)
    for s in 0:2
        apply! = hybridPredictor(C, D, Apm, Q, isBand, s, Ns, N)
        @printf("      %d sweeps: rho = %.3f", s, spaiRho(apply!, Apm, N * Ns; its=150)[1])
        for corrections in (1, 2, 4)
            explicit = march(_ -> r -> begin
                rp = r[pm]; x = zeros(N * Ns); y = zeros(N * Ns); apply!(x, rp)
                for _ in 1:corrections; apply!(y, rp .- Apm * x); x .+= y; end
                x
            end)
            @printf(";  %d corrections: %.1e of implicit", corrections, norm(explicit - implicit) / norm(implicit))
        end
        println(); flush(stdout)
    end
end
