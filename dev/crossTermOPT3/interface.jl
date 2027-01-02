# dev/crossTermOPT3/interface.jl   (Claude-authored, Jan 2027)
#   FLEXOPT_PKG=1 julia --project=. dev/crossTermOPT3/interface.jl [case ...]        (ENV POINTS="10,20,40,80")
#
# Does the error converge across a jump? Oblique S wave from below on a horizontal interface, solid-solid or solid-water, exact
# solution (incident, reflected and transmitted waves, slightly complex ω: no resonance of the box). The field is e^{i k x} times a
# function of z, so one column of nodes is enough. Exact values on the outer rows, raw relative L2 error inside.
# Interface at `offset` cells above a row of nodes. Materials are the values at the nodes, no interface condition (no Nitsche);
# `half`: a node on the interface takes the mean of the two sides. Compared: rows of src/ (S), symmetrised (Y), cell form (C), without and with (+) the cross terms.
using Printf
include(joinpath(@__DIR__, "opt3.jl"))
include(joinpath(@__DIR__, "..", "..", "helpers", "cellOPT3.jl"))
const X = flexOPT.CrossTermOPT3
"Exact displacement (x = 0) as a function of z, interface at z = 0; media (ρ, Vp, Vs), Vs = 0: water (above only)."
function exact(below, above, ω, kx)
    vertical(v) = sqrt(ω^2 / v^2 - kx^2 + 0im)
    wave(m, type, up) = (v = type == :P ? m[2] : m[3]; q = up * vertical(v); k = ω / v; (q, type == :P ? (kx / k, q / k) : (-q / k, kx / k)))
    function column(m, (q, u))                            # ux, uz, σzz, σxz at z = 0
        μ = m[1] * m[3]^2; λ = m[1] * m[2]^2 - 2μ
        [u[1], u[2], im * (λ * (kx * u[1] + q * u[2]) + 2μ * q * u[2]), im * μ * (q * u[1] + kx * u[2])]
    end
    incident = wave(below, :S, 1); down = [wave(below, :P, -1), wave(below, :S, -1)]
    upward = above[3] == 0 ? [wave(above, :P, 1)] : [wave(above, :P, 1), wave(above, :S, 1)]
    A = hcat([-column(below, w) for w in down]..., [column(above, w) for w in upward]...); rhs = column(below, incident)
    rows = above[3] == 0 ? [2, 3, 4] : 1:4; c = A[rows, :] \ rhs[rows]
    sumOf(list, z) = reduce(.+, [a .* u .* exp(im * q * z) for (a, (q, u)) in list])
    z -> z < 0 ? sumOf([(1.0, incident); collect(zip(c[1:2], down))], z) : sumOf(collect(zip(c[3:end], upward)), z)
end
"Relative error for `points` nodes per shortest S wavelength."
function errorsOf(below, above, points, offset, half, rec)
    slow = minimum(v for v in (below[3], above[3]) if v > 0); ω = 2π / points * slow * (1 + 0.03im)         # h = 1
    kx = real(ω) / below[3] * sind(25); u = exact(below, above, ω, kx); reach = ceil(Int, 1.3points); margin = 4
    z = collect(-reach-margin:reach+margin) .- offset; nz = length(z); nx = 7; centre = 4
    at(z) = abs(z) < 1e-9 && half ? (below[1] + above[1], below[1] * below[2]^2 + above[1] * above[2]^2, below[1] * below[3]^2 + above[1] * above[3]^2) ./ 2 :
        (m = z < 0 ? below : above; (m[1], m[1] * m[2]^2, m[1] * m[3]^2))
    ρ, P, μ = ([at(q)[i] for _ in 1:nx, q in z] for i in 1:3); m = (ρ, P .- 2μ, μ); L = LinearIndices((nx, nz)); N = nx * nz
    bloch(A) = sum(A[[L[centre, k] + (c - 1) * N for c in 1:2 for k in 1:nz], [L[i, k] + (c - 1) * N for c in 1:2 for k in 1:nz]] .* cis(kx * (i - centre)) for i in 2:6)
    column = [(p - 1) * 2 + f for f in 1:2 for p in 1:N]
    src = opt3Matrices(rec, m); C = X.correction(m, (1.0, 1.0)); St = bloch(sparse(C.S')[column, column])
    cell = [CellOPT3.system(m, nothing, (collect(1.0:nx), collect(1.0:nz)); cross) for cross in (false, true)]
    sym(A) = (A + sparse(A')) ./ 2
    pairs = [(src.K, src.M, false), (src.K + C.K, src.M + C.M, true), (sym(src.K), sym(src.M), false), (sym(src.K) + C.K, sym(src.M) + C.M, true)]
    list = [[(bloch(K[column, column]), bloch(M[column, column]), c) for (K, M, c) in pairs]; [(bloch(cell[1].K), bloch(cell[1].M), false), (bloch(cell[2].K), bloch(cell[2].M), true)]]
    ex = (v = u.(z); [first.(v); last.(v)]); inner = [k + (c - 1) * nz for c in 1:2 for k in margin+1:nz-margin]; outer = setdiff(1:2nz, inner)
    fluid = above[3] == 0 ? [k for k in inner if k <= nz && z[k] >= -1e-9] : Int[]       # ux slips at the contact: not compared within one cell of it
    fluid = filter(k -> abs(z[k]) < 1.01, fluid); measured = setdiff(inner, fluid)
    map(list) do (K, M, corrected)
        A = K - ω^2 * M; v = copy(ex); corrected && for _ in 1:15; v = ex - St * v; end
        v[inner] = -(Matrix(A[inner, inner]) \ (A[inner, outer] * v[outer])); w = corrected ? v + St * v : v
        100norm(w[measured] - ex[measured]) / norm(ex[measured])
    end
end
cases = ["solid-solid" => ((1.0, 1.732, 1.0), (0.8, 1.3, 0.6)), "strong jump" => ((2.7, 1.732, 1.0), (1.8, 0.5, 0.115)), "soft-water" => ((1.8, 1.7, 0.4), (1.0, 1.5, 0.0)),
    "rock-water" => ((2.7, 1.732, 1.0), (1.0, 0.43, 0.0)), "no jump" => ((1.0, 1.732, 1.0), (1.0, 1.732, 1.0))]
if abspath(PROGRAM_FILE) == @__FILE__()
rec = opt3Recipe((1.0, 1.0)); counts = Tuple(parse.(Int, split(get(ENV, "POINTS", "10,20,40,80"), ",")))
for (name, (below, above)) in cases, (offset, half) in ((0.0, false), (0.0, true), (0.5, false), (0.25, false))
    isempty(ARGS) || name in ARGS || continue
    e = [errorsOf(below, above, p, offset, half, rec) for p in counts]
    for (j, scheme) in enumerate(("S ", "S+", "Y ", "Y+", "C ", "C+"))
        v = [q[j] for q in e]
        @printf("INTERFACE %-11s offset %.2f%-5s %s %s %%   last order %.1f\n", name, offset, half ? " half" : "", scheme, join([@sprintf("%8.3f", q) for q in v], " "), log2(v[end-1] / v[end]))
    end
    flush(stdout)
end
end
