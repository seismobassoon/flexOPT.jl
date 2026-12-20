# src/cutCells/ghostBoundaries.jl -- boundary and interface conditions of cut-cell OPT operators
# imposed through GHOST node values built with the exact normals (2-D), and the fluid–solid coupling
# by line integrals on Γ (N. Fuji's choice "B + C", Dec 2026; prototypes and checks in dev/cutCells:
# diskEigen.jl, interfaceUP.jl, README "20 Dec 2026").
#
# Why: the cut-cell rows (cutCellRows) integrate the weak form over the material part of each test
# support, but their stencils still read nodes on the other side of Γ. Filling those nodes by a
# column-wise polynomial extrapolation (sliverAggregation, extension = :cubic) gives an operator whose
# near-surface part is not symmetric: OPT5 grows at 0.24 vs/Δx on a disk and 0.08 on a plane. Here
# every node of the other side within `band` cells of Γ gets a ghost value
#
#     u_ghost(x_I) = P(x_I),  P = degree-q polynomial, Gaussian-weighted least squares on own-side nodes
#                    around the foot point x_b (|x − x_b| ≤ radius, weights exp(−(r/σ)²)), constrained AT x_b
#                    by the boundary condition written with the exact normal n(x_b):
#                    σ(P)·n = 0 (elastic free surface / fluid side of the solid), ∂P/∂n = 0 (scalar field,
#                    fluid side seen from the fluid),
#
# i.e. a sparse extension map E (all nodes ← own unknowns). The rows are reduced with the SAME map on
# the test side ("transposed test": the residual of a ghost node is distributed back to the own nodes
# that define it), A_red = Eᵀ D R E, D = rows whose test support touches the own side. Checks (OPT5,
# R = 14 free disk): growth 6.2e-4 vs/Δx, LU march of 1000 Δx/vs bounded, 100 free-disk modes median
# error 7.5e-4.
#
# Fluid–solid (u in the solid, displacement potential χ in the fluid, u_f = ∇χ, p = −ρ_f χ̈): each side
# keeps its own equation and materials, the coupling is the pair of weak-form line integrals
#     solid rows:  −ρ_f ∮ w (χ̈) n_s ds      (σ·n = −p n)
#     fluid rows:  −c_f² ∮ q u·n_f ds        (∂χ/∂n_f = u·n_f, n_f = −n_s)
# both built from ONE matrix Hn[c][I, J] = ∮ ŵ_I ŵ_J n_s,c ds (bilinear hats) applied to the ghost-
# extended fields, so that the two coupling blocks are exact transposes (energy conserving).
# One χ field per connected fluid region (each with its own ghosts): two regions closer than a stencil
# would otherwise share ghost nodes. χ is defined up to one constant per region (projectRegionMeans!).

"""
    GhostFit(; q = 2, sigma = 2.0, radius = 3.5, band = 5.0)

Parameters of the ghost polynomials, in cells: degree `q`, Gaussian weight width `sigma`, fit radius
`radius` around the foot point, ghosts on other-side nodes with distance to Γ ≤ `band`.
`band` = 5: provisional default, no consensus yet; tunable via FLEXOPT_GHOST_BAND (with 3, OPT5 is not exact near Γ).
"""
Base.@kwdef struct GhostFit
    q::Int = 2
    sigma::Float64 = 2.0
    radius::Float64 = 3.5
    band::Float64 = parse(Float64, get(ENV, "FLEXOPT_GHOST_BAND", "5"))   # provisional default, no consensus yet; tunable via FLEXOPT_GHOST_BAND
end

_ghostExponents(q) = [(a, d - a) for d in 0:q for a in d:-1:0]
_gMono(p, xb, ex) = [(p[1] - xb[1])^e[1] * (p[2] - xb[2])^e[2] for e in ex]
_gDx(p, xb, ex) = [e[1] == 0 ? 0.0 : e[1] * (p[1] - xb[1])^(e[1] - 1) * (p[2] - xb[2])^e[2] for e in ex]
_gDz(p, xb, ex) = [e[2] == 0 ? 0.0 : e[2] * (p[1] - xb[1])^e[1] * (p[2] - xb[2])^(e[2] - 1) for e in ex]

"own-side nodes within `radius` (cells) of the foot point xb (cell units), from a local window"
function _ghostFitNodes(own::AbstractMatrix{Bool}, xc, xb, radius)
    n1, n2 = size(own); r = ceil(Int, radius) + 1
    i0 = round(Int, xb[1]); k0 = round(Int, xb[2])
    pts = CartesianIndex{2}[]
    for i in max(1, i0 - r):min(n1, i0 + r), k in max(1, k0 - r):min(n2, k0 + r)
        own[i, k] || continue
        hypot(xc(CartesianIndex(i, k))[1] - xb[1], xc(CartesianIndex(i, k))[2] - xb[2]) <= radius && push!(pts, CartesianIndex(i, k))
    end
    return pts
end

"""
    ghostMapElastic(axes, own, foot, lame; fit = GhostFit()) -> (E, ownIndex)

Extension map of a 2-D elastic displacement field with the traction-free condition σ·n = 0 on Γ.
`own[i, k]`: the node carries unknowns of this field. `foot(x)` (x = physical coordinates of a node
that is not own) returns `(xb, n, d)`: foot point on Γ, unit normal, distance to Γ (physical units),
or `nothing` (no ghost). `lame(xb)` returns `(λ, μ)` of the own side at the foot point (any scaling).
`E` is (2Np × 2Nown), rows in column ordering `node + (component − 1) Np`, columns
`k + (component − 1) Nown` with `k` the rank of the own node (`ownIndex[k]` = its linear index).
"""
function ghostMapElastic(axes::NTuple{2,AbstractVector}, own::AbstractMatrix{Bool}, foot, lame; fit::GhostFit = GhostFit())
    shape = size(own); Np = prod(shape); h = (axes[1][2] - axes[1][1], axes[2][2] - axes[2][1])
    CI = CartesianIndices(shape); LI = LinearIndices(shape)
    ownIndex = [LI[I] for I in CI if own[I]]; Nown = length(ownIndex)
    rank = zeros(Int, Np); rank[ownIndex] .= 1:Nown
    xc(I) = ((axes[1][I[1]] - axes[1][1]) / h[1] + 1, (axes[2][I[2]] - axes[2][1]) / h[2] + 1)      # cell units = index
    ex = _ghostExponents(fit.q); nb = length(ex)
    Ei, Ej, Ev = Int[], Int[], Float64[]
    for (k, lp) in enumerate(ownIndex), f in 1:2
        push!(Ei, lp + (f - 1) * Np); push!(Ej, k + (f - 1) * Nown); push!(Ev, 1.0)
    end
    for I in CI
        own[I] && continue
        fb = foot((axes[1][I[1]], axes[2][I[2]])); fb === nothing && continue
        xbP, nn, d = fb
        abs(d) / h[1] <= fit.band || continue
        any(isnan, xbP) && continue
        xb = ((xbP[1] - axes[1][1]) / h[1] + 1, (xbP[2] - axes[2][1]) / h[2] + 1)
        pts = _ghostFitNodes(own, xc, xb, fit.radius)
        length(pts) < 3 && continue
        lam, mu = lame(xbP)
        V = reduce(vcat, [_gMono(xc(J), xb, ex)' for J in pts])
        w = [exp(-(hypot(xc(J)[1] - xb[1], xc(J)[2] - xb[2]) / fit.sigma)^2) for J in pts]
        Vb = [V zeros(size(V)); zeros(size(V)) V]; Wb = Diagonal(sqrt.(vcat(w, w)))
        gx, gz = _gDx(xb, xb, ex), _gDz(xb, xb, ex)
        C = [vcat((lam + 2mu) * nn[1] .* gx .+ mu * nn[2] .* gz, lam * nn[1] .* gz .+ mu * nn[2] .* gx)';
             vcat(mu * nn[1] .* gz .+ lam * nn[2] .* gx, mu * nn[1] .* gx .+ (lam + 2mu) * nn[2] .* gz)']
        Z = nullspace(C); S = Z * pinv(Wb * Vb * Z) * Wb
        np = length(pts)
        for f in 1:2
            e = f == 1 ? vcat(_gMono(xc(I), xb, ex), zeros(nb)) : vcat(zeros(nb), _gMono(xc(I), xb, ex))
            row = e' * S
            for j in eachindex(row)
                J = pts[mod1(j, np)]; fs = (j - 1) ÷ np + 1
                abs(row[j]) > 1e-14 && (push!(Ei, LI[I] + (f - 1) * Np); push!(Ej, rank[LI[J]] + (fs - 1) * Nown); push!(Ev, row[j]))
            end
        end
    end
    return sparse(Ei, Ej, Ev, 2Np, 2Nown), ownIndex
end

# ---- 3-D (20 Dec 2026, N. Fuji: "porter les fantômes σ·n = 0 en 3D"): same construction, exact normals,
# monomials of total degree ≤ q in (x, y, z), traction t_i = λ (∇·u) n_i + μ Σ_j (∂_j u_i + ∂_i u_j) n_j.
_ghostExponents3(q) = [(a, b, d - a - b) for d in 0:q for a in d:-1:0 for b in (d - a):-1:0]
_gMono3(p, xb, ex) = [(p[1] - xb[1])^e[1] * (p[2] - xb[2])^e[2] * (p[3] - xb[3])^e[3] for e in ex]
function _gD3(p, xb, ex, j)
    [e[j] == 0 ? 0.0 : e[j] * prod((p[i] - xb[i])^(i == j ? e[i] - 1 : e[i]) for i in 1:3) for e in ex]
end

"other-side nodes within Chebyshev distance `r` of an own node (candidates for a ghost)"
function _ghostCandidates(own::AbstractArray{Bool,3}, r::Int)
    m = copy(own); n = size(own)
    for _ in 1:r
        m2 = copy(m)
        for I in CartesianIndices(n)
            m[I] && continue
            for o in CartesianIndices((-1:1, -1:1, -1:1))
                J = I + o; checkbounds(Bool, m, J) && m[J] && (m2[I] = true; break)
            end
        end
        m = m2
    end
    [I for I in CartesianIndices(n) if m[I] && !own[I]]
end

"""
    ghostMapElastic(axes::NTuple{3}, own::AbstractArray{Bool,3}, foot, lame; fit = GhostFit()) -> (E, ownIndex)

3-D version: `foot(x)` with x = (x, y, z) returns `(xb, n, d)` (or `nothing`); `E` is (3Np × 3Nown),
rows `node + (c − 1) Np`, columns `k + (c − 1) Nown`. Threaded over the ghost nodes.
"""
function ghostMapElastic(axes::NTuple{3,AbstractVector}, own::AbstractArray{Bool,3}, foot, lame; fit::GhostFit = GhostFit())
    shape = size(own); Np = prod(shape); h = ntuple(d -> axes[d][2] - axes[d][1], 3)
    CI = CartesianIndices(shape); LI = LinearIndices(shape)
    ownIndex = [LI[I] for I in CI if own[I]]; Nown = length(ownIndex)
    rank = zeros(Int, Np); rank[ownIndex] .= 1:Nown
    ex = _ghostExponents3(fit.q); nb = length(ex)
    cand = _ghostCandidates(own, ceil(Int, fit.band) + 1)
    nT = Threads.nthreads()
    chunks = collect(Iterators.partition(eachindex(cand), max(1, cld(length(cand), 4nT))))
    parts = [(Int[], Int[], Float64[]) for _ in chunks]
    R = ceil(Int, fit.radius) + 1
    Threads.@threads for c in eachindex(chunks)
        pI, pJ, pV = parts[c]
        for ic in chunks[c]
            I = cand[ic]
            fb = foot(ntuple(d -> axes[d][I[d]], 3)); fb === nothing && continue
            xbP, nn, d = fb
            abs(d) / h[1] <= fit.band || continue
            any(isnan, xbP) && continue
            xb = ntuple(c -> (xbP[c] - axes[c][1]) / h[c] + 1, 3)          # cell units = index
            c0 = round.(Int, xb)
            pts = CartesianIndex{3}[]
            for k in max(1, c0[3] - R):min(shape[3], c0[3] + R), j in max(1, c0[2] - R):min(shape[2], c0[2] + R),
                    i in max(1, c0[1] - R):min(shape[1], c0[1] + R)
                own[i, j, k] || continue
                sqrt((i - xb[1])^2 + (j - xb[2])^2 + (k - xb[3])^2) <= fit.radius && push!(pts, CartesianIndex(i, j, k))
            end
            length(pts) < nb && continue
            lam, mu = lame(xbP)
            V = reduce(vcat, [_gMono3(Tuple(J), xb, ex)' for J in pts])
            w = [exp(-(sqrt(sum(abs2, Tuple(J) .- xb)) / fit.sigma)^2) for J in pts]
            Z0 = zeros(size(V))
            Vb = [V Z0 Z0; Z0 V Z0; Z0 Z0 V]; Wb = Diagonal(sqrt.(vcat(w, w, w)))
            g = [_gD3(xb, xb, ex, j) for j in 1:3]
            C = zeros(3, 3nb)
            for i in 1:3, a in 1:3
                blk = lam * nn[i] .* g[a] .+ mu * nn[a] .* g[i]
                a == i && (blk = blk .+ mu .* sum(nn[j] .* g[j] for j in 1:3))
                C[i, (a - 1) * nb + 1:a * nb] .= blk
            end
            Z = nullspace(C); S = Z * pinv(Wb * Vb * Z) * Wb
            np = length(pts); m = _gMono3(Tuple(I), xb, ex)
            for f in 1:3
                e = zeros(3nb); e[(f - 1) * nb + 1:f * nb] .= m
                row = e' * S
                for jj in eachindex(row)
                    J = pts[mod1(jj, np)]; fs = (jj - 1) ÷ np + 1
                    abs(row[jj]) > 1e-14 && (push!(pI, LI[I] + (f - 1) * Np); push!(pJ, rank[LI[J]] + (fs - 1) * Nown); push!(pV, row[jj]))
                end
            end
        end
    end
    Ei = reduce(vcat, [p[1] for p in parts]); Ej = reduce(vcat, [p[2] for p in parts]); Ev = reduce(vcat, [p[3] for p in parts])
    for (k, lp) in enumerate(ownIndex), f in 1:3
        push!(Ei, lp + (f - 1) * Np); push!(Ej, k + (f - 1) * Nown); push!(Ev, 1.0)
    end
    return sparse(Ei, Ej, Ev, 3Np, 3Nown), ownIndex
end

"""
    ghostMapScalar(axes, own, foot; fit = GhostFit(), unknownOf = nothing) -> (E, ownIndex)

Extension map of a 2-D scalar field with ∂u/∂n = 0 on Γ (same arguments as `ghostMapElastic`).
`E` is (Np × Nown). With `unknownOf` (a vector over all nodes giving the global unknown number, 0 if
none) the columns are those global numbers instead (several regions sharing one unknown vector).
"""
function ghostMapScalar(axes::NTuple{2,AbstractVector}, own::AbstractMatrix{Bool}, foot; fit::GhostFit = GhostFit(),
                        unknownOf = nothing, nUnknowns = 0)
    shape = size(own); Np = prod(shape); h = (axes[1][2] - axes[1][1], axes[2][2] - axes[2][1])
    CI = CartesianIndices(shape); LI = LinearIndices(shape)
    ownIndex = [LI[I] for I in CI if own[I]]
    if unknownOf === nothing
        unknownOf = zeros(Int, Np); unknownOf[ownIndex] .= 1:length(ownIndex); nUnknowns = length(ownIndex)
    end
    xc(I) = ((axes[1][I[1]] - axes[1][1]) / h[1] + 1, (axes[2][I[2]] - axes[2][1]) / h[2] + 1)
    ex = _ghostExponents(fit.q)
    Pi, Pj, Pv = Int[], Int[], Float64[]
    for lp in ownIndex; push!(Pi, lp); push!(Pj, unknownOf[lp]); push!(Pv, 1.0); end
    for I in CI
        own[I] && continue
        fb = foot((axes[1][I[1]], axes[2][I[2]])); fb === nothing && continue
        xbP, nn, d = fb
        abs(d) / h[1] <= fit.band || continue
        any(isnan, xbP) && continue
        xb = ((xbP[1] - axes[1][1]) / h[1] + 1, (xbP[2] - axes[2][1]) / h[2] + 1)
        pts = _ghostFitNodes(own, xc, xb, fit.radius)
        length(pts) < 2 && continue
        V = reduce(vcat, [_gMono(xc(J), xb, ex)' for J in pts])
        Wb = Diagonal(sqrt.([exp(-(hypot(xc(J)[1] - xb[1], xc(J)[2] - xb[2]) / fit.sigma)^2) for J in pts]))
        C = (nn[1] .* _gDx(xb, xb, ex) .+ nn[2] .* _gDz(xb, xb, ex))'
        Z = nullspace(C); S = Z * pinv(Wb * V * Z) * Wb
        row = _gMono(xc(I), xb, ex)' * S
        for j in eachindex(row)
            abs(row[j]) > 1e-14 && (push!(Pi, LI[I]); push!(Pj, unknownOf[LI[pts[j]]]); push!(Pv, row[j]))
        end
    end
    return sparse(Pi, Pj, Pv, Np, nUnknowns), ownIndex
end

"""
    supportRowMask(geom::CutCellGeometry{N}; side = :minus) -> Vector{Float64}

1 for every node whose test support (cells at offsets −1:0) holds part of `side` (cut or full cells),
0 otherwise; node order = linear index.
"""
function supportRowMask(geom::CutCellGeometry{N}; side::Symbol = :minus) where {N}
    want = side === :minus ? Int8(1) : Int8(0)
    nn = size(geom.levelSet.φ); m = zeros(nn)
    for I in CartesianIndices(nn)
        for o in CartesianIndices(ntuple(_ -> -1:0, N))     # (a `for I, o` double loop would `break` out of both)
            c = I + o; checkbounds(Bool, geom.state, c) || continue
            st = geom.state[c]; (st == 2 || st == want) && (m[I] = 1.0; break)
        end
    end
    return vec(m)
end

"""
    ghostReduce(M, E, rowMask, NF) -> E' D P M E

Reduce an operator block `M` (rows in residual ordering `(node − 1) NF + f`, columns in column
ordering `node + (f − 1) Np`, as prepareLinearSystem / installRows give them) with the extension map
`E` on both sides; `rowMask` (per node) selects the rows whose test support touches the own side.
"""
function ghostReduce(M::AbstractMatrix, E::AbstractMatrix, rowMask::AbstractVector, NF::Int)
    Np = length(rowMask)
    if NF == 1
        return E' * (Diagonal(rowMask) * M) * E
    end
    P = sparse([lp + (f - 1) * Np for lp in 1:Np for f in 1:NF], [(lp - 1) * NF + f for lp in 1:Np for f in 1:NF],
               ones(NF * Np), NF * Np, NF * Np)
    D = Diagonal(repeat(rowMask, NF))
    return E' * (D * (P * M)) * E
end

"""
    ghostReducedSystem(prepared, E, rowMask, NF) -> (A, L1, L2)

`ghostReduce` of the three time blocks of a 3-level system A uⁿ⁺¹ + L₁ uⁿ⁻¹ + L₂ uⁿ = f
(`prepared.A_unknown`, `prepared.L_known` = [L₁ | L₂]).
"""
function ghostReducedSystem(prepared, E, rowMask, NF)
    N = size(prepared.A_unknown, 2)
    return (ghostReduce(prepared.A_unknown, E, rowMask, NF),
            ghostReduce(prepared.L_known[:, 1:N], E, rowMask, NF),
            ghostReduce(prepared.L_known[:, N+1:2N], E, rowMask, NF))
end

"""
    rowWeights(prepared, prepared0, NF, node) -> (c, a, b)

Normalisation of the rows of a 3-level OPT system, measured at an interior `node` (linear index):
`c` = Σ_j of the mass-only row (prepared0: same recipe, stiffness materials zero) = c ∫w ρ, and the
time weights (a, b, a) of the stiffness (a + b + a = 1; 1/12, 10/12, 1/12 for OPT).
"""
function rowWeights(prepared, prepared0, NF, node; axes = nothing)
    r = (node - 1) * NF + 1
    N = size(prepared.A_unknown, 2); Np = N ÷ NF
    A0 = prepared0.A_unknown; L0 = prepared0.L_known
    c = sum(A0[r, :])
    a = prepared.A_unknown[r, :] - A0[r, :]; b = prepared.L_known[r, N+1:2N] - L0[r, N+1:2N]
    f = zeros(N)
    nx = axes === nothing ? round(Int, sqrt(Np)) : length(axes[1])
    for lp in 1:Np; i = mod1(lp, nx); f[lp] = Float64(i)^2; end
    ka, kb = dot(a, f), dot(b, f)
    return c, ka / (2ka + kb), kb / (2ka + kb)
end

"""
    interfaceHatMatrix(axes, points, normals, ds) -> Hn (2Np × Np)

Hn = [HnX; HnZ], Hn_c[I, J] = Σ_k ŵ_I(x_k) ŵ_J(x_k) n_c(x_k) ds_k: the quadrature of ∮ ŵ_I ŵ_J n_c ds
on Γ (points x_k, unit normals n_k, lengths ds_k), ŵ = bilinear hat of the node (support one cell).
Rows in column ordering (component c, node I).
"""
function interfaceHatMatrix(axes::NTuple{2,AbstractVector}, points, normals, ds)
    n1, n2 = length(axes[1]), length(axes[2]); Np = n1 * n2
    h = (axes[1][2] - axes[1][1], axes[2][2] - axes[2][1])
    LI = LinearIndices((n1, n2))
    Hi, Hj, Hx, Hz = Int[], Int[], Float64[], Float64[]
    hat(t) = max(0.0, 1 - abs(t))
    for (k, p) in enumerate(points)
        i0 = clamp(floor(Int, (p[1] - axes[1][1]) / h[1]) + 1, 1, n1 - 1)
        k0 = clamp(floor(Int, (p[2] - axes[2][1]) / h[2]) + 1, 1, n2 - 1)
        nodes = [(LI[i0 + a, k0 + b], hat((p[1] - axes[1][i0 + a]) / h[1]) * hat((p[2] - axes[2][k0 + b]) / h[2])) for a in 0:1 for b in 0:1]
        nk = normals[k]
        for (Ia, wa) in nodes, (Ib, wb) in nodes
            push!(Hi, Ia); push!(Hj, Ib); push!(Hx, wa * wb * nk[1] * ds[k]); push!(Hz, wa * wb * nk[2] * ds[k])
        end
    end
    return [sparse(Hi, Hj, Hx, Np, Np); sparse(Hi, Hj, Hz, Np, Np)]
end

"""
    circleQuadrature(centre, R, nθ; outward = true) -> (points, normals, ds)

Midpoint quadrature of a circle; normals point away from the centre (`outward`) or towards it.
"""
function circleQuadrature(centre, R, nθ::Int; outward::Bool = true)
    s = outward ? 1.0 : -1.0
    θs = [2π * (k + 0.5) / nθ for k in 0:nθ-1]
    pts = [(centre[1] + R * cos(θ), centre[2] + R * sin(θ)) for θ in θs]
    nrm = [(s * cos(θ), s * sin(θ)) for θ in θs]
    return pts, nrm, fill(2π * R / nθ, nθ)
end

"""
    uChiSystem(solid, fluid, couplings; dt) -> (A, L1, L2)

Coupled 3-level system for unknowns [u_s (2Ns); χ (Nf)].
`solid = (A, L1, L2)` reduced elastic blocks (rows normalised by c_E, materials scaled by Δt²);
`fluid = (A, L1, L2, aP, bP)` reduced acoustic blocks for χ and their stiffness time weights;
`couplings` = vector of `(Hn, EE, EP, cE, cP, rhoCol, c2Row)` per fluid region: Hn from
`interfaceHatMatrix` with normals pointing OUT OF THE SOLID (into the fluid), the elastic and scalar
extension maps, the row normalisations c_E, c_P, the fluid density per fluid unknown (columns) and c_f²
per fluid unknown (rows). Solid rows get −c_E ρ_f ∮ w (Δ²χ) n_s, fluid rows get −c_P c_f² Δt² ∮ q u·n_f
with the stiffness weights (aP, bP, aP).
"""
function uChiSystem(solid, fluid, couplings; dt::Real)
    AE, LE1, LE2 = solid
    AP, LP1, LP2, aP, bP = fluid
    n2s = size(AE, 1); nf = size(AP, 1)
    CE = spzeros(n2s, nf); CP = spzeros(nf, n2s)
    for (Hn, EE, EP, cE, cP, rhoCol, c2Row) in couplings
        CE += (-cE) .* (EE' * (Hn * EP)) * Diagonal(rhoCol)
        CP += Diagonal((-cP * dt^2) .* c2Row) * (EP' * (-(Hn') * EE))
    end
    A = [AE CE; aP .* CP AP]
    L1 = [LE1 CE; aP .* CP LP1]
    L2 = [LE2 (-2) .* CE; bP .* CP LP2]
    return A, L1, L2
end

"""
    projectRegionMeans!(xc, xn, groups)

χ is defined up to a constant per fluid region: shift the two stored levels of each region (index
vectors `groups` into the unknown vector) by the mean of the new level. Differences, hence u and
p = −ρ_f χ̈, are unchanged.
"""
function projectRegionMeans!(xc, xn, groups)
    for g in groups
        isempty(g) && continue
        μ = sum(@view xn[g]) / length(g)
        @views xn[g] .-= μ; @views xc[g] .-= μ
    end
    return nothing
end
