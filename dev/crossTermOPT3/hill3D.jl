# dev/crossTermOPT3/hill3D.jl   (Claude-authored, Jan 2027)
#   FLEXOPT_PKG=1 FLEXOPT_3D_DX=500 julia -t4 --project=. dev/crossTermOPT3/hill3D.jl
#
# Gaussian hill of the 3-D benchmark (CMAME_3D_SET=ph, dev/cutCells/geometryCases3D.jl) with helpers/cellOPT3.jl against
# SPECFEM3D: same source, receivers, box and error measure as helpers/cmame/paper_figures/make_ph3D.jl. No absorbing layer:
# the comparison stops before the first possible return from the sides.
# ENV: FLEXOPT_3D_DX (m), CROSS="0,1" (none: nothing runs), REUSE=1 (compare the traces already in outputs/), CFL (0.3), Q (the same for λ and μ; none: elastic), REFERENCE (the .jld2 of specfem3DCases.jl).
# With Q the reference is the elastic SPECFEM3D record too, continued to complex frequencies (`attenuate`): in a homogeneous
# body whose moduli all become m(ω) M, u(ω) = G(ω / √m) R(ω) / m, with G R the elastic record and R the Ricker.
# Writes outputs/hill3D_dx<m>_cross<0|1>[_Q<Q>].jld2
ENV["CMAME_3D_SET"] = "ph"
using flexOPT, LinearAlgebra, SparseArrays, Printf, JLD2, Statistics
const root = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(root, "dev", "cutCells", "geometryCases3D.jl"))
for f in ("cellOPT3.jl", "ghostFreeSurface.jl", "transverseIsotropy.jl"); include(joinpath(root, "helpers", f)); end
const h = GC3.dx; const Q = parse(Float64, get(ENV, "Q", "Inf")); const case = "hill3D"
const dt0 = parse(Float64, get(ENV, "CFL", "0.3")) * h / GC3.vp; const steps = ceil(Int, GC3.duration / dt0); const dt = GC3.duration / steps
const g = case3DGrid(case; padding=0); const axes3 = (g.x, g.y, g.z); const surface = case3DSurface(case); φ(x, y, z) = z - surface(x, y)
const band = (0.2, 2.5); const rates = isfinite(Q) ? TransverseIsotropy.relaxationRates(3, band...) : Float64[]
const y = isfinite(Q) ? TransverseIsotropy.relaxationWeights(Q, rates, band...) : Float64[]
"Cubic Lagrange weights of the 64 nodes around the point p: [(node, weight)]."
function around(p)
    L = LinearIndices(map(length, axes3))
    i0, w = ntuple(2) do pass
        ntuple(3) do d
            s = (p[d] - axes3[d][1]) / h + 1; i = floor(Int, s + 1e-9) - 1
            pass == 1 ? i : [prod((s - (i + b)) / (a - b) for b in 0:3 if b != a) for a in 0:3]
        end
    end
    [(L[i0[1]+a, i0[2]+b, i0[3]+c], w[1][a+1] * w[2][b+1] * w[3][c+1]) for a in 0:3 for b in 0:3 for c in 0:3]
end
outputFile(cross) = joinpath(@__DIR__, "outputs", "hill3D_dx$(round(Int, h))_cross$(Int(cross))$(isfinite(Q) ? "_Q$(round(Int, Q))" : "").jld2")
function run(cross)
    n = map(length, axes3); o = ones(n); λ, μ = GC3.vp^2 - 2GC3.vs^2, GC3.vs^2         # divided by ρ
    began = time()
    s = CellOPT3.system((o, λ .* o, μ .* o), φ, axes3; cross, relaxation=[(q * λ .* o, q * μ .* o) for q in y],
        foot=(p, h) -> _ghostFootPoint(φ, p, h))
    N, L = s.Np, LinearIndices(n); f = zeros(3N)
    for (i, j, k, w) in case3DSourceWeights(case, axes3...), c in 1:3
        f[L[i, j, k]+(c-1)*N] = GC3.force / GC3.rho / h^3 * w * case3DForce(case)[c]
    end
    f = s.force(f); built = time() - began
    receivers = case3DReceivers(case); keysOf = ["$(l)_$(i)" for l in ("deep", "shallow") for i in 1:9]
    # one line of the map (own unknowns -> value at the receiver, field() included) per receiver and component
    St = [(s.field, around(receivers[Symbol(split(k, "_")[1])][parse(Int, split(k, "_")[2])].r)) for k in keysOf]
    traces = Dict(k => zeros(steps + 1, 3) for k in keysOf)
    began = time()
    r = CellOPT3.march(s, dt, steps; rates, source=m -> m < 0 ? nothing : gc3Ricker(m * dt) .* f, tol=1e-8, each=(m, x) -> begin
        u = s.field(x); for (k, (_, nodes)) in zip(keysOf, St), c in 1:3; traces[k][m+1, c] = sum(w * u[q+(c-1)*N] for (q, w) in nodes); end
    end)
    @printf("HILL dx %g cross %d Q %g: %.2f M unknowns, %d steps, built %.0f s, march %.0f s, at most %d iterations, memory %.1f GB\n", h, cross, Q,
        size(s.K, 1) / 1e6, steps, built, time() - began, r.iterations, Sys.maxrss() / 2^30)
    times = dt .* (0:steps)
    mkpath(dirname(outputFile(cross))); jldsave(outputFile(cross); times=collect(times), traces)
    times, traces
end
"End of the comparison at a receiver: first possible return from the sides or the bottom."
function windowEnd(r)
    s = case3DSource(case); b = [(g.x[1], 1), (g.x[end], 1), (g.y[1], 2), (g.y[end], 2), (g.z[1], 3)]
    far = minimum(norm([d == e ? 2v - r[d] : r[d] for d in 1:3] .- s) for (v, e) in b)
    min(GC3.duration, far / GC3.vp + gc3Delay() - 1 / gc3Frequency())
end
function errors(times, traces, R)
    at(t, v, x) = (k = clamp(searchsortedlast(t, x), 1, length(t) - 1); w = (x - t[k]) / (t[k+1] - t[k]); x < t[1] ? 0.0 : (1 - w) * v[k] + w * v[k+1])
    map(("deep", "shallow")) do l
        mean(1:9) do i
            I = findall(<=(min(windowEnd(case3DReceivers(case)[Symbol(l)][i].r), R["times"][end])), times); T = R["traces"]["$(l)_$i"]
            ref = hcat([[at(R["times"], getproperty(T, c), t) for t in times[I]] for c in (:u1, :u2, :un)]...)
            100norm(traces["$(l)_$i"][I, :] - ref) / norm(ref)
        end
    end
end
"Viscoelastic record from the elastic one (correspondence principle), at the times t."
function attenuate(times, v, t; fmax=4.5, period=24.0)
    δ = times[2] - times[1]; out = zeros(length(t))
    ricker(ω) = ω^2 * exp(-ω^2 / (2π * gc3Frequency())^2) * cis(-ω * gc3Delay())
    for j in 1:floor(Int, fmax * period)
        ω = 2π * j / period + 0im; m = 1 - sum(y[l] * rates[l] / (rates[l] + im * ω) for l in eachindex(rates)); ωe = ω / sqrt(m)
        u = δ * sum(v[q] * cis(-ωe * times[q]) for q in eachindex(v)) * ricker(ω) / ricker(ωe) / m
        out .+= 2 / period .* real.(u .* cis.(ω .* t))
    end
    out
end
function viscoelastic(R)
    I = 1:10:length(R["times"]); T = 0:0.01:GC3.duration
    c(v) = attenuate(R["times"][I], v[I], T)
    Dict("times" => collect(T), "traces" => Dict(k => (; u1=c(r.u1), u2=c(r.u2), un=c(r.un)) for (k, r) in R["traces"]))
end
reference = get(ENV, "REFERENCE", joinpath(root, "dev", "cutCells", "outputs", "references", "specfem3d_hill3D_el500m_np8_ph.jld2"))
const expected = !isfile(reference) ? nothing : isfinite(Q) ? viscoelastic(load(reference)) : load(reference)
for cross in filter(in(("0", "1")), split(get(ENV, "CROSS", "0,1"), ","))
    old = outputFile(cross == "1")
    times, traces = get(ENV, "REUSE", "0") == "1" && isfile(old) ? load(old, "times", "traces") : run(cross == "1")
    expected === nothing || @printf("HILL dx %g cross %s: difference with SPECFEM3D%s %.2f %% (4 km deep), %.2f %% (1 km deep)\n", h, cross,
        isfinite(Q) ? " + attenuation, Q = $Q:" : "", errors(times, traces, expected)...)
    flush(stdout)
end
