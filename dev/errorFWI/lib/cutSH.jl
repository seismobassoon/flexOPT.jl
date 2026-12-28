# SH with a traction-free surface that cuts the grid (sea floor: the water carries no SH wave).
#   freeSim(D, φ, μ, ρ, scheme): rows of cut nodes = flexOPT.cutCellRows (weak form over the solid part of each cell), ghosts
#   μ ∂u/∂n = 0 = flexOPT.ghostMapScalar, transposed test = flexOPT.ghostReduce: the default path of src/cutCells, called and not changed.
#   There is none for CONV: CutCellScheme refuses strong forms and collocated test functions.
# φ(x, z) ≤ 0 in the solid, a signed distance (lengths in coarse cells). Unknowns: solid nodes that are not on the box edge.
using StaticArrays
const CUT_SCHEMES = Dict{Symbol,Any}()
cutScheme(s) = get!(() -> flexOPT.CutCellScheme(efParams("lab2D_SH_div", s, (1.0, 1.0, 0.5))), CUT_SCHEMES, s)
gradφ(φ, x, z; e=1e-4) = ((φ(x + e, z) - φ(x - e, z)) / 2e, (φ(x, z + e) - φ(x, z - e)) / 2e)
function footPoint(φ, p)
    q = p; for _ in 1:8; g = gradφ(φ, q...); v = φ(q...) / (g[1]^2 + g[2]^2); q = (q[1] - v * g[1], q[2] - v * g[2]); end
    g = gradφ(φ, q...); l = hypot(g...); n = (g[1] / l, g[2] / l); return q, n, (p[1] - q[1]) * n[1] + (p[2] - q[2]) * n[2]
end
"Disc without the term list of buildEntries (28 GB for OPT5), and its matrices (t+1, t, t-1), array by array (recipes affine in ρ, μ)."
lightDisc(d, S::Setup, h; C=0.4) = (dt = C * h; g = LabGrid(round(Int, S.Lx / h) + 1, round(Int, S.Lz / h) + 1, 1); Disc(d, g, Entry[], h, dt, round(Int, S.T / dt) + 1, g.nx * g.nz))
_addShift!(v::Matrix{Float64}, c::Float64, A::Matrix{Float64}, a::Int, b::Int) = (n1 = size(v, 1); n2 = size(v, 2); for j in 2:n2-1, i in 2:n1-1; v[i, j] += c * A[clamp(i + a, 1, n1), clamp(j + b, 1, n2)]; end)
function _pushRows!(I::Vector{Int}, J::Vector{Int}, V::Vector{Float64}, v::Matrix{Float64}, a::Int, b::Int)
    n1, n2 = size(v); for j in 2:n2-1, i in 2:n1-1; (1 <= i + a <= n1 && 1 <= j + b <= n2) || continue; push!(I, i + (j - 1) * n1); push!(J, i + a + (j + b - 1) * n1); push!(V, v[i, j]); end
end
function lightMatrices(D::Disc, m)
    n1, n2 = D.g.nx, D.g.nz; out = [(Int[], Int[], Float64[]) for _ in 1:3]
    for e in D.d["lhs"]; o = e["offset"]; v = zeros(n1, n2)
        for t in e["terms"]; length(t["m"]) == 1 && t["m"][1][3] == 1 || error("recipe not affine"); b, q, _ = t["m"][1]; A = m[b]
            _addShift!(v, Float64(t["c"]), A, Int(q[1]), Int(q[2])); end
        _pushRows!(out[2-Int(o[3])]..., v, Int(o[1]), Int(o[2]))
    end
    return [sparse(x..., D.n, D.n) for x in out]
end
function lightSim(D::Disc, μ; ρ=1.0)
    M = lightMatrices(D, scaled(D, μ; ρ)); r = edgeRows(D.g, 1); M[1] += sparse(r, r, ones(length(r)), D.n, D.n); return TimeSim(D.g, Entry[], D.n, M..., lu(M[1]), D.nt, D.dt)
end
struct CutSim; Ap; A0; Am; F; E; mask::Vector{Float64}; free::Vector{Int}; nt::Int; dt::Float64; check::Float64; ncut::Int; end
"μ, ρ: grids already EXTENDED into the water (only their solid part counts)."
function freeSim(D::Disc, φ, μ, ρ, s::Symbol; fit=flexOPT.GhostFit(), factor=true)
    n1, n2 = D.g.nx, D.g.nz; ax = ((0:n1-1) .* D.h, (0:n2-1) .* D.h); sc = cutScheme(s); m = scaled(D, μ; ρ); mods = [m["ρ"], m["μ"]]
    ls = flexOPT.levelSetFromFunction(r -> φ(r[1], r[2]), collect.(ax)); geom = flexOPT.CutCellGeometry(ls; maxDegree=sc.maxDegree)
    solid = Matrix(flexOPT.sideMask(geom.levelSet)); cut = [I for I in flexOPT.cutNodes(geom) if all(2 .<= Tuple(I) .<= (n1 - 1, n2 - 1))]
    stub = (spaceShape=(n1, n2), NpointsSpace=n1 * n2, NField=1, NForceField=1, timePointsUsedForOneStep=3)
    M = lightMatrices(D, m); cs = 1 / D.d["ΣΓraw"]
    probe = CartesianIndex(n1 ÷ 2, 3n2 ÷ 4); R = flexOPT._cutCellRowsWithMoments(sc, _ -> flexOPT._sMoments(flexOPT.fullCellMoments(2, sc.maxDegree)), [probe], mods, stub)
    kp = LinearIndices((n1, n2))[probe]; v = zeros(D.n); for (c, x) in R.A[kp]; v[c] += cs * x; end; chk = maximum(abs, v .- Vector(M[1][kp, :])) / maximum(abs, v)
    R = flexOPT.cutCellRows(sc, geom, cut, mods, stub); I3 = [Int[] for _ in 1:3]; J3 = [Int[] for _ in 1:3]; V3 = [Float64[] for _ in 1:3]; keep = ones(D.n)
    for (r, es) in R.A; keep[r] = 0; for (c, x) in es; push!(I3[1], r); push!(J3[1], c); push!(V3[1], cs * x); end; end
    for (r, es) in R.L, (c, x) in es; t = c > D.n ? 2 : 3; push!(I3[t], r); push!(J3[t], mod1(c, D.n)); push!(V3[t], cs * x); end
    M = [Diagonal(keep) * M[t] + sparse(I3[t], J3[t], V3[t], D.n, D.n) for t in 1:3]
    E, own = flexOPT.ghostMapScalar(collect.(ax), solid, p -> footPoint(φ, p); fit); mask = flexOPT.supportRowMask(geom)
    edge = Set(edgeRows(D.g, 1)); sel = findall(k -> !(k in edge), own); mask[collect(edge)] .= 0; E = E[:, sel]; free = own[sel]
    A = [flexOPT.ghostReduce(M[t], E, mask, 1) for t in 1:3]
    return CutSim(A[1], A[2], A[3], factor ? lu(A[1]) : nothing, E, mask, free, D.nt, D.dt, chk, length(cut))
end
"March; src as given by gammaSource (volume Γ: source further than a stencil from the surface)."
function marchCut(T::CutSim, src, rec; nt=T.nt, u0=nothing)
    n = length(T.free); um, u = zeros(n), u0 === nothing ? zeros(n) : u0; tr = zeros(length(rec), nt); pos = Dict(k => i for (i, k) in enumerate(T.free)); ir = [pos[r] for r in rec]; g = Float64[]
    P = isempty(src) ? spzeros(n, 0) : T.E' * sparse([k for (k, _) in src], 1:length(src), [T.mask[k] for (k, _) in src], size(T.E, 1), length(src)); b = zeros(n)
    for it in 2:nt-1
        mul!(b, T.A0, u, -1.0, 0.0); mul!(b, T.Am, um, -1.0, 1.0); isempty(src) || mul!(b, P, [w[it] for (_, w) in src], 1.0, 1.0)
        up = T.F \ b; um, u = u, up; tr[:, it+1] = u[ir]; push!(g, norm(u - um)); g[end] < 1e10 || return tr, g
    end
    return tr, g
end
