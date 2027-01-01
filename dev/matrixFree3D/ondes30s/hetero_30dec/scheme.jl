# dev/matrixFree3D/hetero/scheme.jl  (Claude, 22 Dec 2026)
# Fixed coefficient tables of the uncut 3-D row, for a material that varies in x, y and z.
# The row is linear in the nodal material m = (ρ, λ, μ) of its stencil:
#     row[e; f, q, t] = Σ_{q1, v} W[q1, v, e, f, q, t] m_v(q1)
# W is read from the blocks of flexOPT.CutCellScheme (same weak form, taylor_inverse_mode and time
# stencil as dev/cutCells/run3D.jl, full cells): the general row construction with one unit nodal
# material at a time. Nothing of src/ is modified.
#   julia --project=dev/matrixFree3D/hetero/env   (own env folder: caches stay in hetero/env/data)
flexopt_root = abspath(joinpath(@__DIR__, "..", "..", ".."))
ENV["FLEXOPT_CPU_RECIPE"] = "1"
include(joinpath(flexopt_root, "dev", "cutCells", "env.jl"))
using LinearAlgebra, Printf, JLD2

function schemeParams(scheme)
    p = Dict{String,Any}(
        "famousEquationType" => "3DsismoTimeIsoHeteroForce",
        "Δ" => (1.0, 1.0, 1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1,
        "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => 2,
        "variationalForm" => DEFAULT_FORM[], "taylor_inverse_mode" => :weak_operator_optimized,
        "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
        "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
        "recipe_backend" => backend)
    schemeParameters(p, scheme)
end

"W[q1, v, e, f, q, t] (q1, q: linear in the (n,n,n) space stencil), offsets; R[e, c, q, t] (force)."
function buildTables(scheme)
    s = flexOPT.CutCellScheme(schemeParams(scheme))
    fullS = flexOPT._sMoments(flexOPT.fullCellMoments(3, s.maxDegree))
    ν = CartesianIndex(Tuple(s.ν[1:3]))
    n = s.pointsShape[1]; T = s.pointsShape[4]
    off = vec([CartesianIndex(i, j, k) - ν for i in 1:n, j in 1:n, k in 1:n])
    qOf = Dict(o => q for (q, o) in enumerate(off))
    pq = [qOf[CartesianIndex(Tuple(Int.(p[1:3]))) - ν] for p in s.pointsIndices]
    pt = [Int(p[4]) for p in s.pointsIndices]
    nq = length(off); W = zeros(nq, 3, 3, 3, nq, T); R = zeros(3, 3, nq, T)
    for (b, isR) in vcat([(b, false) for b in s.lhs], [(s.rhs, true)])
        P, L = size(b.C, 1), size(b.C, 2); Lm = L * size(b.C, 3); Lc = L * size(b.Cc, 3)
        entries = flexOPT._blockEntries(b, 3)
        cells = CartesianIndices(Tuple(length(o) for o in b.cellOffsets))
        tab = flexOPT._spatialTable(b, Dict(K => fullS for K in cells), cells)
        C = reshape(b.C, P, Lm); Cc = reshape(b.Cc, P, Lc); S = zeros(Lc, Lm)
        one1 = [[1.0] for _ in 1:3]; nv = isR ? 1 : 3
        for iα in eachindex(b.alphaNodes)
            en = entries[iα]; isempty(en.rows) && continue
            fill!(S, 0); flexOPT._accumulateS!(S, en.rows, en.cols, en.factors, en.spatial, tab)
            out = Cc * S * C'                                 # (material point, field point)
            f, e = b.alphaField[iα], b.alphaExpr[iα]
            for v in 1:nv
                unit = isR ? one1 : [[v == w ? 1.0 : 0.0] for w in 1:3]
                w = flexOPT._nodeValue(b.alphaNodes[iα], b.vars, unit, 1, min(length(b.vars), 3), Dict{Any,Float64}(), iα, b)
                w == 0 && continue
                for p2 in 1:P, p1 in 1:P
                    isR ? (R[e, f, pq[p2], pt[p2]] += out[p1, p2] * w) :
                          (W[pq[p1], v, e, f, pq[p2], pt[p2]] += out[p1, p2] * w)
                end
            end
        end
    end
    (W=W, R=R, off=off, n=n, T=T, scheme=s)
end
