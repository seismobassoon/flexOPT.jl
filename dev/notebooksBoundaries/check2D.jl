# dev/notebooksBoundaries/check2D.jl -- check of helpers/ghostFreeSurface.jl in 2-D
#   julia -t4 --project=. dev/notebooksBoundaries/check2D.jl
# Homogeneous half-space (vp 6000, vs 3464, ρ 2700), force near a free plane tilted by θ on the same grid.
# The θ = 0 run (surface on the nodes) is the reference; the traces are rotated back, raw amplitudes.
# ENV: SCHEME=OPT3|OPT5, CASES="0:0,20:0" (tilt in degrees : offset of the surface from the nodes, in cells; the
# first one is the reference), DUR (Δx/vs, march length), HALF (half-width in cells), RES (1 = 12 points per S
# wavelength at f0; source, depths and receivers scale with it), STRONG=1 (collocation recipe), CERJAN=1 (padding)
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(@__DIR__, "..", "cutCells", "env.jl"))
include(joinpath(@__DIR__, "..", "..", "helpers", "ghostFreeSurface.jl"))
using LinearAlgebra, Printf
const vp, vs = 6000.0, 3464.0
scheme = get(ENV, "SCHEME", "OPT3"); strong = get(ENV, "STRONG", "0") == "1"
h = 500.0; dt = 0.2h / (sqrt(2) * vp); half = parse(Int, get(ENV, "HALF", "50"))
duration = parse(Float64, get(ENV, "DUR", "60")) * h / vs
p3 = Dict{String,Any}("famousEquationType" => "2DsismoTimeIsoHeteroSingleForce", "Δ" => (1.0, 1.0, 1.0),
    "orderBtime" => 1, "orderBspace" => 1, "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => 2,
    "variationalForm" => :weak, "taylor_inverse_mode" => :weak_operator_optimized,
    "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "recipe_backend" => backend)
parameters = schemeParameters(p3, scheme)
if strong
    parameters = merge(parameters, Dict{String,Any}("orderBspace" => -1, "orderBtime" => -1,
        "supplementaryOrder" => 0, "variationalForm" => :strong))
end
recipe = cachedRecipe(parameters, "elastic2D_$(scheme)$(strong ? "_strong" : "")")
res = parse(Int, get(ENV, "RES", "1")); H = res * h                          # H = length unit of the experiment
f0 = vs / (12H); ricker(t) = (a = π * f0 * (t - 1.2 / f0); (1 - 2a^2) * exp(-a^2))
x = collect(-half:half) .* h; z = collect(-half:half) .* h
function run((θ, offset))
    n = (-sind(θ), cosd(θ)); τ = (cosd(θ), sind(θ))
    models = [ones(length(x), length(z)), fill((vp^2 - 2vs^2) * (dt / h)^2, length(x), length(z)), fill(vs^2 * (dt / h)^2, length(x), length(z))]
    φ(a, b) = a * n[1] + b * n[2] - offset * h
    cerjan = get(ENV, "CERJAN", "0") == "1" ? flexOPT.CerjanBoundarySpec((20, 20), (20, 0); damping=0.0053) : nothing
    pad = cerjan === nothing ? (0, 0) : cerjan.lower
    tb = @elapsed s = ghostFreeSurface(recipe, parameters, models, φ, (x, z); strong, cerjan)
    steps = ceil(Int, duration / dt); LI = LinearIndices(Tuple(s.spaceShape))
    src = (offset * h - 8H) .* n; f = zeros(s.NforcePoints, s.NForceField, steps + 2); w = Dict()
    for I in CartesianIndices((length(x), length(z)))
        r = hypot(x[I[1]] - src[1], z[I[2]] - src[2]); r < 5H && (w[I + CartesianIndex(pad)] = exp(-(r / H)^2 / 2))
    end
    tot = sum(values(w))
    for (I, v) in w, c in 1:2; f[LI[I], c, :] .+= v / tot * n[c] .* ricker.(((1:steps+2) .- 2) .* dt); end
    tm = @elapsed r = propagateLinearSystem(s, steps, dt; sourceFull=f, output_stride=8res, blowup_limit=1e8)
    peak = [maximum(abs, view(r.history, :, :, :, k)) for k in axes(r.history, 4)]
    @printf("θ = %4.1f offset %.2f  self-check %.1e  %d cut, %d ghosts  build %.1f s  march %.1f s  stopped %s  max|u| by quarter %s\n",
        θ, offset, s.selfCheck, length(s.cutNodes), length(s.ghostNodes), tb, tm, r.stopped_early, join([@sprintf("%.2f", maximum(q)) for q in Iterators.partition(peak, cld(length(peak), 4))], " "))
    # cubic interpolation at receivers given in the frame of the surface
    lag(t) = [prod((t - m) / (l - m) for m in -1:2 if m != l) for l in -1:2]
    map([(12H, -1H), (20H, -1H), (12H, -6H), (-15H, -10H)]) do (a, b)
        q = a .* τ .+ (b + offset * h) .* n; fi, fk = (q[1] - x[1]) / h + pad[1], (q[2] - z[1]) / h + pad[2]
        i, k = floor(Int, fi), floor(Int, fk); wi, wk = lag(fi - i), lag(fk - k)
        U = [sum(wi[l] * wk[m] .* r.history[i+l-1, k+m-1, c, :] for l in 1:4, m in 1:4) for c in 1:2]
        (U[1] .* τ[1] .+ U[2] .* τ[2], U[1] .* n[1] .+ U[2] .* n[2])
    end
end
cases = [Tuple(parse.(Float64, split(c, ":"))) for c in split(get(ENV, "CASES", "0:0,20:0"), ",")]
traces = run.(cases)
T = min(length(traces[1][1][1]), floor(Int, (1.2 / f0 + 60H / vp) / (8res * dt)))           # before the grid edges return
for (case, trace) in zip(cases[2:end], traces[2:end])
    d = [sqrt(sum(sum(abs2, a[c][1:T] .- b[c][1:T]) for c in 1:2) / sum(sum(abs2, b[c][1:T]) for c in 1:2)) for (a, b) in zip(trace, traces[1])]
    @printf("θ = %4.1f offset %.2f: raw difference with the reference at the receivers: %s %%\n", case..., join([@sprintf("%.2f", 100v) for v in d], " "))
end
