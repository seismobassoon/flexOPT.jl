# helpers/cellOPT3Interfaces.jl -- Claude-authored, January 2027 (src/ is not modified)
#
# Several bodies for helpers/cellOPT3.jl (include it first), 2-D and 3-D, each with its own unknowns up to the interface and its own smooth
# material, in cut cells:
#   solid | solid  welded, symmetric Nitsche on Γ: K stays symmetric;
#   solid | water  displacement in the solid, potential χ in the water (ρ u = ∇χ, p = -χ̈): u·n and σ·n = -p n are the natural
#                  conditions, no penalty, free slip. Same system as flexOPT.uChiSystem (src/cutCells/ghostBoundaries.jl).
# Γ is the zero set of φ, linear in the Kuhn simplices, as in the volume moments of src/cutCells. Nodes beyond Γ are extrapolated
# (least squares, degree 2), on both sides of the products. Free surface of a solid: ghosts σ·n = 0. Of the water: χ = 0 on a row of nodes.

using LinearAlgebra, SparseArrays, StaticArrays, Main.flexOPT
@eval CellOPT3 using StaticArrays

@eval CellOPT3 begin

"Pieces of {φ = 0} in a cell (corner values φc): [(point y in the cell, weight, unit normal towards φ > 0)], h = 1."
function surfacePoints(φc::AbstractArray{<:Real,D}) where {D}
    out = Tuple{SVector{D,Float64},Float64,SVector{D,Float64}}[]
    (all(<=(0), φc) || all(>(0), φc)) && return out
    line = ((0.5, 4 / 9), (0.5 - sqrt(0.15), 5 / 18), (0.5 + sqrt(0.15), 5 / 18))                                  # Gauss, degree 5
    a1, a2 = (6 - sqrt(15)) / 21, (6 + sqrt(15)) / 21; w1, w2 = (155 - sqrt(15)) / 1200, (155 + sqrt(15)) / 1200     # triangle, degree 5
    triangle = ((1 / 3, 1 / 3, 0.225), (a1, a1, w1), (1 - 2a1, a1, w1), (a1, 1 - 2a1, w1), (a2, a2, w2), (1 - 2a2, a2, w2), (a2, 1 - 2a2, w2))
    for verts in flexOPT.kuhnSimplices(D)
        V = [SVector{D,Float64}(v) for v in verts]; f = [Float64(φc[CartesianIndex(v .+ 1)]) for v in verts]
        inside = findall(<=(0), f); outside = findall(>(0), f); (isempty(inside) || isempty(outside)) && continue
        grad = SMatrix{D,D}(reduce(hcat, [V[i+1] - V[1] for i in 1:D])') \ SVector{D}([f[i+1] - f[1] for i in 1:D]); nn = grad / norm(grad)
        X0 = [V[i] + f[i] / (f[i] - f[o]) * (V[o] - V[i]) for i in inside for o in outside]
        if D == 2
            len = norm(X0[2] - X0[1]); for (t, w) in line; push!(out, (X0[1] + t * (X0[2] - X0[1]), len * w, nn)); end
        else
            for tri in (length(X0) == 3 ? ((1, 2, 3),) : ((1, 2, 3), (2, 3, 4)))          # four points: order a-c, a-d, b-c, b-d
                A, B, C = X0[tri[1]], X0[tri[2]], X0[tri[3]]; area = norm(cross(B - A, C - A)) / 2
                for (a, b, w) in triangle; push!(out, (A + a * (B - A) + b * (C - A), area * w, nn)); end
            end
        end
    end
    filter(q -> q[2] > 1e-14, out)
end
shapes(y::SVector{D}) where {D} = [prod(c[d] == 1 ? y[d] : 1 - y[d] for d in 1:D) for c in CartesianIndices(ntuple(_ -> 0:1, D))][:]
slopes(y::SVector{D}, e) where {D} = [(c[e] == 1 ? 1.0 : -1.0) * prod((c[d] == 1 ? y[d] : 1 - y[d] for d in 1:D if d != e); init=1.0) for c in CartesianIndices(ntuple(_ -> 0:1, D))][:]

"Extrapolation of one scalar from the nodes `own` to the other nodes of `needed`: Np × Np matrix, identity on `own`."
function extrapolation(own::AbstractArray{Bool,D}, needed; degree=2, radius=3.5, sigma=1.5) where {D}
    L = LinearIndices(own); I, J, V = Int[], Int[], Float64[]; R = ceil(Int, radius)
    exps = [Tuple(e) for e in CartesianIndices(ntuple(_ -> 0:degree, D)) if sum(Tuple(e)) <= degree]
    for c in CartesianIndices(own)
        own[c] && (push!(I, L[c]); push!(J, L[c]); push!(V, 1.0); continue); needed[c] || continue
        # fit around the nearest own node
        near = [o for o in CartesianIndices(ntuple(_ -> -3:3, D)) if checkbounds(Bool, own, c + o) && own[c+o]]
        isempty(near) && continue
        foot = near[argmin([sum(abs2, Tuple(o)) for o in near])]
        pts = [foot + o for o in CartesianIndices(ntuple(_ -> -R:R, D)) if sum(abs2, Tuple(o)) <= radius^2 && checkbounds(Bool, own, c + foot + o) && own[c+foot+o]]
        w = [exp(-sum(abs2, Tuple(p - foot)) / (2sigma^2)) for p in pts]
        A = [w[i] * prod(float(pts[i][d])^e[d] for d in 1:D) for i in eachindex(pts), e in exps]
        row = pinv(A)[1, :] .* w                                                      # value at the node itself: constant term
        append!(I, fill(L[c], length(pts))); append!(J, [L[c+p] for p in pts]); append!(V, row)
    end
    sparse(I, J, V, length(own), length(own))
end

"""
    coupled(axes, bodies, contacts; cross=true, penalty=10, clear=1) -> NamedTuple for `march`

`bodies`: list of `(kind=:solid, material=(ρ, λ, μ), level=φ)` or `(kind=:water, material=(ρ, κ), level=φ)`; nodal arrays, smooth beyond the
body; φ(x...) <= 0 inside. Solid, optional: `free=φ0` with `foot` (free surface, as `system`; `level` must include it: max(φ, φ0)), `relaxation` (not at a welded contact).
Water, optional: `surface`, nodes where χ = 0 (Bool array). `contacts`: list of `(a, b, φ)`, body a in φ <= 0, b in φ > 0, a solid.
Result: as `system`, for the stacked unknowns; `range[b]`: those of body b; `fields(x)`: displacement or χ of each body at all nodes;
No cross terms within `clear` cells of a contact: closer, the unknown differs from the displacement there by h², and the error becomes of order 1.
`unknown([u or χ of each body])`; `force(b, f)`: right-hand side of a force density f in the solid b.
"""
function coupled(axes::NTuple{D,AbstractVector}, bodies, contacts; cross::Bool=true, penalty=10.0, clear=1, snap=1e-3, fit=flexOPT.GhostFit()) where {D}
    h = Float64(axes[1][2] - axes[1][1]); n = map(length, axes); Np = prod(n); t = CellTables(ntuple(_ -> h, D)); L = LinearIndices(n)
    corners = vec(collect(CartesianIndices(ntuple(_ -> 0:1, D)))); nc = length(corners)
    value(φ, p) = (v = φ(p...); abs(v) < snap * h ? 0.0 : Float64(v))
    for (a, b, _) in contacts; bodies[a].kind == :solid || throw(ArgumentError("the first body of a contact is a solid")); end
    any(c -> bodies[c[2]].kind == :solid && any(r -> haskey(bodies[r], :relaxation), c[1:2]), contacts) &&
        throw(ArgumentError("attenuation at a welded contact is not written: the traction of Nitsche would lack its relaxed part"))
    parts = map(bodies) do body
        level = flexOPT.levelSetFromFunction(p -> value(body.level, p), collect.(axes)); cells = Cells(flexOPT.CutCellGeometry(level; maxDegree=2))
        own = level.φ .<= 0; crossed = falses(size(cells.state)); needed = falses(n); for c in CartesianIndices(cells.state), o in corners; cells.state[c] != 0 && (needed[c+o] = true); end
        for (a, b, φ) in contacts                                 # both sides are needed in every cell that Γ crosses
            (bodies[a] === body || bodies[b] === body) || continue
            f = [value(φ, ntuple(d -> axes[d][c[d]], D)) for c in CartesianIndices(n)]
            for c in CartesianIndices(cells.state); v = [f[c+o] for o in corners]; any(<=(0), v) && any(>(0), v) && (crossed[c] = true; needed[c.+corners] .= true); end
        end
        X1 = extrapolation(own, needed)
        if body.kind == :water
            keep = copy(own); haskey(body, :surface) && (keep .&= .!body.surface); pick = L[keep]; E = X1[:, pick]; ρ, κ = body.material
            M = assemble((c, ids, T) -> fill(T(0, 0) ./ meanOf(κ, ids), 1, 1), t, cells; components=1)
            K = assemble((c, ids, T) -> fill(sum(T(d, d) for d in 1:D) ./ meanOf(ρ, ids), 1, 1), t, cells; components=1)
            return (; E, M, K, Kl=[], G=M, S=spzeros(Np, Np), pick, components=1, own, cells)
        end
        ρ, λ, μ = body.material; E = blockdiag(ntuple(_ -> X1, D)...); pick = vcat([L[own] .+ (f - 1) * Np for f in 1:D]...); E = E[:, pick]
        if haskey(body, :free)                                    # ghosts of the free surface where it is the nearest boundary
            others = [φ for (a, b, φ) in contacts if bodies[a] === body || bodies[b] === body]
            function foot(p)
                q = Tuple(p); abs(body.free(q...)) > 3 * (fit.band + 1) * h && return nothing
                body.free(q...) > 0 && all(φ -> abs(φ(q...)) > body.free(q...), others) ? body.foot(q, h) : nothing
            end
            at(x) = CartesianIndex(ntuple(d -> clamp(round(Int, (x[d] - axes[d][1]) / h) + 1, 1, n[d]), D))
            Ef, _ = flexOPT.ghostMapElastic(axes, own, foot, x -> (i = at(x); (λ[i], μ[i])); fit)
            ghost = [!own[c] && foot(ntuple(d -> axes[d][c[d]], D)) !== nothing && nnz(Ef[L[c], :]) > 0 for c in CartesianIndices(n)]
            g = Diagonal(Float64.(repeat(vec(ghost), D))); E = dropzeros!(g * Ef + (I - g) * E)
        end
        part = correctedPart((ρ, λ, μ), t.h, cells.state .== 1)
        for c in findall(crossed), o in CartesianIndices(ntuple(_ -> -clear:clear, D)); checkbounds(Bool, part, c + o) && (part[c+o] = 0.0); end
        terms(what, m) = crossTerms(what, (ρ, λ, μ), m, t, cells, part)
        M, K, G = mass(t, cells, ρ), stiffness(t, cells, λ, μ), mass(t, cells, one.(ρ)); S = spzeros(D * Np, D * Np)
        cross && (M += terms(:M, (λ, μ)); K += terms(:K, (λ, μ)); S = terms(:S, (λ, μ)))
        Kl = [stiffness(t, cells, m...) + (cross ? terms(:K, m) : 0I) for m in get(body, :relaxation, [])]
        (; E, M, K, Kl, G, S, pick, components=D, own, cells)
    end
    sizes = [length(p.pick) for p in parts]; ends = cumsum(sizes); range = [e-s+1:e for (e, s) in zip(ends, sizes)]; N = ends[end]
    place(A, a, b) = (i, j, v) = findnz(A) |> q -> sparse(q[1] .+ (first(range[a]) - 1), q[2] .+ (first(range[b]) - 1), q[3], N, N)
    T = [(I + sparse(p.S')) * p.E for p in parts]                 # the interface sees the displacement, not the unknown of the corrected scheme
    M = reduce(+, [place(p.E' * p.M * p.E, b, b) for (b, p) in enumerate(parts)]); K = reduce(+, [place(p.E' * p.K * p.E, b, b) for (b, p) in enumerate(parts)])
    M, K = ((A + sparse(A')) ./ 2 for A in (M, K)); mechanisms = maximum(length(p.Kl) for p in parts)
    Kl = [reduce(+, [place(p.E' * p.Kl[l] * p.E, b, b) for (b, p) in enumerate(parts) if length(p.Kl) >= l]) for l in 1:mechanisms]
    for (a, b, φ) in contacts
        f = [value(φ, ntuple(d -> axes[d][c[d]], D)) for c in CartesianIndices(n)]; water = bodies[b].kind == :water
        Ia, Ja, Va = ([Int[] for _ in 1:3], [Int[] for _ in 1:3], [Float64[] for _ in 1:3])      # blocks aa, ab, bb
        put(k, i, j, v) = (push!(Ia[k], i); push!(Ja[k], j); push!(Va[k], v))
        for c in CartesianIndices(n .- 1)
            points = surfacePoints([f[c+o] for o in CartesianIndices(ntuple(_ -> 0:1, D))]); isempty(points) && continue
            ids = [L[c+o] for o in corners]
            if water
                for (y, w, nn) in points, (i, s) in enumerate(shapes(y)), (j, q) in enumerate(shapes(y)), d in 1:D
                    put(2, ids[i] + (d - 1) * Np, ids[j], w / h * s * q * nn[d])      # per unit volume, like K and M
                end
                continue
            end
            m = [(meanOf(bodies[r].material[2], ids), meanOf(bodies[r].material[3], ids)) for r in (a, b)]; stiff = [l + 2u for (l, u) in m]
            share = (stiff[2], stiff[1]) ./ sum(stiff)            # the softer side gives the traction
            γn, γt = penalty * stiff[1] * share[1], penalty * 2 * m[1][2] * m[2][2] / (m[1][2] + m[2][2])
            J1, T1 = zeros(D, 2D * nc), zeros(D, 2D * nc)
            block = zeros(2D * nc, 2D * nc)
            for (y, w, nn) in points
                s = shapes(y); g = [slopes(y, e) for e in 1:D]; J1 .= 0; T1 .= 0
                for r in 1:2, k in 1:D, q in 1:nc                 # displacement k of node q of side r
                    col = (r - 1) * D * nc + (k - 1) * nc + q; J1[k, col] = (r == 1 ? 1 : -1) * s[q]; l0, m0 = m[r]
                    for i in 1:D
                        T1[i, col] = share[r] * (l0 * nn[i] * g[k][q] + m0 * nn[k] * g[i][q] + (i == k ? m0 * sum(nn[e] * g[e][q] for e in 1:D) : 0.0))
                    end
                end
                P = γt * I + (γn - γt) * nn * nn'
                block .+= (w / h^2) .* (J1' * P * J1 .- T1' * J1 .- J1' * T1)
            end
            at2(r, k, q) = ids[q] + (k - 1) * Np
            for r in 1:2, r2 in r:2, k in 1:D, k2 in 1:D, q in 1:nc, q2 in 1:nc
                put(r == 1 ? (r2 == 1 ? 1 : 2) : 3, at2(r, k, q), at2(r2, k2, q2), block[(r-1)*D*nc+(k-1)*nc+q, (r2-1)*D*nc+(k2-1)*nc+q2])
            end
        end
        rows(r) = parts[r].components * Np
        B = [sparse(Ia[k], Ja[k], Va[k], rows(k == 3 ? b : a), rows(k == 1 ? a : b)) for k in 1:3]
        ab = T[a]' * B[2] * T[b]
        if water
            M -= place(ab, a, b); K += place(sparse(ab'), b, a)
        else
            K += place(T[a]' * B[1] * T[a], a, a) + place(T[b]' * B[3] * T[b], b, b) + place(ab, a, b) + place(sparse(ab'), b, a)
        end
    end
    fields(x) = [T[b] * x[range[b]] for b in eachindex(parts)]
    function unknown(us)
        vcat(map(zip(parts, us)) do (p, u)
            v = copy(u); for _ in 1:12; v .= u .- p.S' * v; end; v[p.pick]
        end...)
    end
    force(b, g) = (out = zeros(N); p = parts[b]; out[range[b]] = p.E' * (p.G * (g .+ p.S * g)); out)
    (; M, K, Kl, range, fields, unknown, force, own=[p.own for p in parts], cells=[p.cells for p in parts], symmetric=all(c -> bodies[c[2]].kind != :water, contacts), n, Np, h)
end

end
