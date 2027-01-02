# dev/crossTermOPT3/interfaceCells.jl [case ...]   (Claude-authored, Jan 2027)
#   FLEXOPT_PKG=1 julia --project=. dev/crossTermOPT3/interfaceCells.jl
#
# The interface conditions of helpers/cellOPT3Interfaces.jl against the exact oblique S wave of interface.jl, flat or sloping interface.
# 2-D box of 2.6 wavelengths, exact values imposed on its outer nodes, raw relative L2 error inside (displacement of the solids, χ of the water).
# ENV: RELAX=1 (solid under water viscoelastic: moduli times 0.95 + 0.03i at this frequency), CLEAR, PENALTY (options of `coupled`), POINTS (nodes per shortest S wavelength), SLOPES="degrees:offset in cells,..."
include(joinpath(@__DIR__, "interface.jl")); include(joinpath(@__DIR__, "..", "..", "helpers", "cellOPT3Interfaces.jl"))
function boxErrors(below, above, points, slope, offset, cross)
    slow = minimum(v for v in (below[3], above[3]) if v > 0); ω = 2π / points * slow * (1 + 0.03im); kx = real(ω) / below[3] * sind(25)
    water = above[3] == 0; margin = 6; half = ceil(Int, 1.3points) + margin; x = collect(-half:half) .* 1.0; n = length(x)
    along, up = (cosd(slope), sind(slope)), (-sind(slope), cosd(slope)); φ(a, b) = a * up[1] + b * up[2] - offset
    relax = get(ENV, "RELAX", "0") == "1" && water; d = 0.05 - 0.03im; lower = exact(relax ? (below[1], below[2] * sqrt(1 - d), below[3] * sqrt(1 - d)) : below, above, ω, kx)
    # each side continued analytically beyond Γ (only used at the nodes of that side)
    at(side, a, b) = (local q = φ(a, b); local l = a * along[1] + b * along[2]; local v = lower(side == 1 ? min(q, -1e-12) : max(q, 1e-12)) .* cis(kx * l); (v[1] * along[1] + v[2] * up[1], v[1] * along[2] + v[2] * up[2]))
    o = ones(n, n); solid((ρ, p, s)) = (ρ .* o, ρ * (p^2 - 2s^2) .* o, ρ * s^2 .* o)
    bodies = Any[(; kind=:solid, material=solid(below), level=φ), water ? (; kind=:water, material=(above[1] .* o, above[1] * above[2]^2 .* o), level=(a, b) -> -φ(a, b)) :
        (; kind=:solid, material=solid(above), level=(a, b) -> -φ(a, b))]
    relax && (bodies[1] = (; bodies[1]..., relaxation=[solid(below)[2:3]]))
    s = CellOPT3.coupled((x, x), bodies, [(1, 2, φ)]; cross, clear=parse(Int, get(ENV, "CLEAR", "1")), penalty=parse(Float64, get(ENV, "PENALTY", "10")))
    u(side) = (local v = [at(side, a, b) for a in x, b in x]; [vec(first.(v)); vec(last.(v))])
    q = sqrt(ω^2 / above[2]^2 - kx^2 + 0im)                                     # water: χ = ρ u_z / (i q)
    chi = water ? [(z = max(φ(a, b), 1e-12); above[1] * lower(z)[2] / (im * q) * cis(kx * (a * along[1] + b * along[2]))) for a in x, b in x][:] : nothing
    full = Any[u(1), water ? chi : u(2)]; ex = s.unknown(full)
    edge = [min(i, j, n + 1 - i, n + 1 - j) <= margin for i in 1:n, j in 1:n]; fixed = vcat([(e = vec(edge)[vec(w)]; k == 2 && water ? e : [e; e]) for (k, w) in enumerate(s.own)]...)
    A = s.K - ω^2 * s.M; relax && (A -= d * s.Kl[1]); free = .!fixed; v = ComplexF64.(ex); v[free] = -(lu(A[free, free]) \ (A[free, fixed] * v[fixed])); w = s.fields(v)
    map(1:2) do b
        keep = vec(s.own[b] .& .!edge); length(full[b]) > n^2 && (keep = [keep; keep]); 100norm(w[b][keep] - full[b][keep]) / norm(full[b][keep])
    end
end
if abspath(PROGRAM_FILE) == @__FILE__()
    counts = Tuple(parse.(Int, split(get(ENV, "POINTS", "10,20,40"), ",")))
    slopes = [Tuple(parse.(Float64, split(q, ":"))) for q in split(get(ENV, "SLOPES", "0:0,0:0.5,7:0.3,20:0"), ",")]
    for (name, (below, above)) in cases, (slope, offset) in slopes, cross in (false, true)
        isempty(ARGS) || name in ARGS || continue
        e = [boxErrors(below, above, p, slope, offset, cross) for p in counts]; f(b) = join([@sprintf("%7.3f", q[b]) for q in e], " ")
        @printf("CONTACT %-11s slope %4.1f offset %.2f cross %d: below %s %% (order %.1f), above %s %% (order %.1f)\n", name, slope, offset, cross,
            f(1), log2(e[end-1][1] / e[end][1]), f(2), log2(e[end-1][2] / e[end][2])); flush(stdout)
    end
end
