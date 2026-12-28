# helpers/anisotropicFreeSurface.jl -- Claude-authored, December 2026 (src/ is not modified)
#
# Cut-cell free surface σ·n = 0 for the anisotropic entries, elastic and viscoelastic, 2-D and 3-D.
# Same construction as src/cutCells/ghostBoundaries.jl (ghost polynomials with the exact normal, test
# side transposed), with two changes:
#   * the traction uses the 6×6 stiffness at the foot point instead of (λ, μ);
#   * viscoelastic: σ = C:ε(u) - Σ D^l:ε(w^l). w^l is the low-passed displacement at every node, ghosts
#     included, so the memory part of the traction needs only the low-passed GRADIENT of the ghost
#     polynomial at the foot point: one small tensor per ghost and mechanism.
#
# The memory equation needs no recipe of its own. On three levels it is, at every node, the trapezoidal
# rule w⁺ = α w + β (u⁺ + u), and the stiffness of D^l is that of the ELASTIC recipe with ρ = 0, C = D^l.
# The march therefore has the size of the elastic one, and in 3-D only the elastic recipe is built.
#
# Everything on the grid Δ = 1: moduli × (Δt/h)², rates × Δt. Needs flexOPT and TransverseIsotropy loaded.

using LinearAlgebra, SparseArrays

const _ANISO_VOIGT = [1 6 5; 6 2 4; 5 4 3]
_anisoAxes(N) = N == 2 ? (1, 3) : (1, 2, 3)

"Traction operator: t_i = Σ_{k,l} C_ijkl n_j ∂_l u_k, as a matrix acting on vec(∂_l u_k) (l fastest)."
function tractionMatrix(c, n)
    ax = _anisoAxes(length(n)); N = length(n)
    M = zeros(eltype(c), N, N * N)
    for i in 1:N, k in 1:N, l in 1:N, j in 1:N
        M[i, l+(k-1)*N] += c[_ANISO_VOIGT[ax[i], ax[j]], _ANISO_VOIGT[ax[k], ax[l]]] * n[j]
    end
    return M
end

_exponents(N, q) = [Tuple(I) .- 1 for I in CartesianIndices(ntuple(_ -> q + 1, N)) if sum(Tuple(I) .- 1) <= q]

"""
    ghostMapAnisotropic(own, foot, stiffness; fit=flexOPT.GhostFit()) -> NamedTuple

`own`: nodes carrying unknowns. `foot(x)` (x in cell units, node (1,1,..) at (1.0, 1.0, ..)) returns
`(xb, n, d)` or `nothing`. `stiffness(xb)` is the 6×6 instantaneous stiffness C - Σ β_l D^l.
With τ the known traction of each ghost (zero in an elastic medium):

    u_all = E u_own + B τ,        ∇P(foot) = G u_own + H τ.

Components are the outer index everywhere: node + (c-1) Np; ghost quantities are stored ghost by ghost.
"""
function ghostMapAnisotropic(own::AbstractArray{Bool,N}, foot, stiffness; fit=flexOPT.GhostFit()) where {N}
    shape = size(own); Np = length(own); LI = LinearIndices(shape)
    ownIndex = findall(vec(own)); Nown = length(ownIndex)
    rank = zeros(Int, Np); rank[ownIndex] .= 1:Nown
    ex = _exponents(N, fit.q); nb = length(ex)
    mono(p) = [prod(p .^ e) for e in ex]
    derivative = [Float64(e == ntuple(i -> Int(i == j), N)) for j in 1:N, e in ex]     # ∂_j at the foot point
    grad = kron(Matrix(I, N, N), derivative)                                           # vec(∂_l u_k) of the coefficients
    ghosts = NamedTuple[]
    for J in CartesianIndices(shape)
        own[J] && continue
        fb = foot(Float64.(Tuple(J))); fb === nothing && continue
        xb, n, d = fb
        abs(d) <= fit.band && push!(ghosts, (node=J, xb=xb, n=n))
    end
    Ng = length(ghosts); results = Vector{Any}(undef, Ng)
    R = ceil(Int, fit.radius) + 1
    Threads.@threads for g in 1:Ng
        J, xb, n = ghosts[g]
        c0 = round.(Int, xb)
        window = CartesianIndices(ntuple(i -> max(1, c0[i] - R):min(shape[i], c0[i] + R), N))
        pts = [K for K in window if own[K] && sqrt(sum(abs2, Tuple(K) .- xb)) <= fit.radius]
        if length(pts) < nb
            results[g] = nothing; continue
        end
        V = reduce(vcat, [mono(Tuple(K) .- xb)' for K in pts])
        w = [exp(-sum(abs2, Tuple(K) .- xb) / (2fit.sigma^2)) for K in pts]            # sqrt of the src weights
        WV = kron(Matrix(I, N, N), w .* V)
        T = tractionMatrix(stiffness(xb), n) * grad
        scale = norm(T); T ./= scale
        Z = nullspace(T)
        S = Z * pinv(WV * Z) * Diagonal(repeat(w, N))
        c1 = pinv(T) ./ scale                                                          # particular solution, traction τ
        c1 -= Z * (pinv(WV * Z) * (WV * c1))
        m = kron(Matrix(I, N, N), mono(Tuple(J) .- xb)')
        columns = [rank[LI[K]] + (f - 1) * Nown for f in 1:N for K in pts]
        results[g] = (columns=columns, E=m * S, B=m * c1, G=grad * S, H=grad * c1)
    end
    kept = findall(!isnothing, results); ng = length(kept)
    triplets() = (Int[], Int[], Float64[])
    add!(t, i, j, v) = (push!(t[1], i); push!(t[2], j); push!(t[3], v))
    tE, tB, tG, tH = triplets(), triplets(), triplets(), triplets()
    for (k, p) in enumerate(ownIndex), f in 1:N
        add!(tE, p + (f - 1) * Np, k + (f - 1) * Nown, 1.0)
    end
    for (g, q) in enumerate(kept)
        r = results[q]; p = LI[ghosts[q].node]
        for (jj, col) in enumerate(r.columns)
            for f in 1:N; add!(tE, p + (f - 1) * Np, col, r.E[f, jj]); end
            for a in 1:N*N; add!(tG, a + (g - 1) * N * N, col, r.G[a, jj]); end
        end
        for i in 1:N
            for f in 1:N; add!(tB, p + (f - 1) * Np, i + (g - 1) * N, r.B[f, i]); end
            for a in 1:N*N; add!(tH, a + (g - 1) * N * N, i + (g - 1) * N, r.H[a, i]); end
        end
    end
    return (E=sparse(tE..., N * Np, N * Nown), B=sparse(tB..., N * Np, N * ng),
        G=sparse(tG..., N * N * ng, N * Nown), H=sparse(tH..., N * N * ng, N * ng),
        ghosts=ghosts[kept], ownIndex=ownIndex, dropped=Ng - ng)
end

"""
    anisotropicSystem(assemble, scheme, ls, stiffness, relaxation, rates, density, vars; foot, fit)

Reduced system of a medium cut by the free surface {φ = 0} of the level set `ls` (`nothing`: no surface).
`assemble(models)` returns the prepared 3-level elastic system (`tiAssemble`), `scheme` the matching
`flexOPT.CutCellScheme`; `stiffness` and `relaxation[l]` are arrays of 6×6 matrices extended over the
void, `rates` the ω_l Δt; `stiffnessAt(xb)`, `relaxationAt[l](xb)` give them at a foot point.
"""
function anisotropicSystem(assemble, scheme, ls, stiffness, relaxation, rates, density, vars;
        foot=nothing, stiffnessAt=nothing, relaxationAt=[], fit=flexOPT.GhostFit())
    shape = size(density); N = length(shape); Np = length(density); L = length(rates)
    α = [(1 - r / 2) / (1 + r / 2) for r in rates]; β = [(r / 2) / (1 + r / 2) for r in rates]
    materials = [TransverseIsotropy.anisotropicModels(vars, stiffness, density)]
    for D in relaxation
        push!(materials, TransverseIsotropy.anisotropicModels(vars, D, zero(density)))
    end
    if ls === nothing
        own = trues(shape); mask = ones(Np); geom = nothing
    else
        geom = flexOPT.CutCellGeometry(ls; maxDegree=scheme.maxDegree)
        own = flexOPT.sideMask(geom.levelSet); mask = flexOPT.supportRowMask(geom; side=:minus)
    end
    order = sparse([p + (f - 1) * Np for p in 1:Np for f in 1:N], [(p - 1) * N + f for p in 1:Np for f in 1:N], 1.0)
    keep = Diagonal(repeat(mask, N)) * order
    selfCheck = 0.0; force = nothing
    blocks = map(enumerate(materials)) do (q, models)
        prepared = assemble(models)
        if geom !== nothing
            cut = flexOPT.cutNodes(geom)
            if q == 1
                centre = CartesianIndex(shape .÷ 2)
                selfCheck = maximum(values(flexOPT.cutCellSelfCheck(scheme, prepared, models, centre)))
            end
            prepared = flexOPT.installRows(prepared, flexOPT.cutCellRows(scheme, geom, cut, models, prepared))
        end
        q == 1 && (force = keep * prepared.R_force)
        n = N * Np
        (keep * prepared.L_known[:, 1:n], keep * prepared.L_known[:, n+1:2n], keep * prepared.A_unknown)
    end
    if ls === nothing
        map_ = (E=sparse(1.0I, N * Np, N * Np), B=spzeros(N * Np, 0), G=spzeros(0, N * Np), H=spzeros(0, 0),
            ghosts=[], ownIndex=collect(1:Np), dropped=0)
    else
        instantaneous(xb) = stiffnessAt(xb) - sum(β[l] * relaxationAt[l](xb) for l in 1:L; init=zeros(6, 6))
        map_ = ghostMapAnisotropic(own, foot, instantaneous; fit)
    end
    tractions = [blockdiag([sparse(tractionMatrix(relaxationAt[l](g.xb), g.n)) for g in map_.ghosts]...)
                 for l in 1:L if !isempty(map_.ghosts)]
    isempty(map_.ghosts) && (tractions = [spzeros(0, 0) for _ in 1:L])
    A = blocks[1][3]
    for l in 1:L; A = A - β[l] * blocks[l+1][3]; end
    Et = sparse(map_.E')
    reduced = [map(K -> dropzeros!(Et * K), b) for b in blocks]        # rows of the own unknowns only
    return (; N, Np, L, α, β, blocks=reduced, force=Et * force, map=map_, tractions, S=dropzeros!(Et * A * map_.E), selfCheck, own, shape)
end

"Steady-state operator of the march at e^{iωt}, λ = e^{iωΔt}: S_ω and the map u_all = E_ω u_own."
function harmonicOperator(sys, λ)
    γ = [sys.β[l] * (λ + 1) / (λ - sys.α[l]) for l in 1:sys.L]
    m = sys.map; E = complex(m.E)
    if sys.L > 0 && !isempty(m.ghosts)
        M = sum((sys.α[l] * γ[l] + sys.β[l]) / λ * sys.tractions[l] for l in 1:sys.L)
        X = M * m.H
        N = sys.N; ng = length(m.ghosts)
        inverse = blockdiag([sparse(inv(I - Matrix(X[(g-1)*N+1:g*N, (g-1)*N+1:g*N]))) for g in 1:ng]...)
        E = E + m.B * (inverse * (M * m.G))
    end
    level(b) = λ * b[3] + b[2] + b[1] / λ
    K = level(sys.blocks[1])
    for l in 1:sys.L; K = K - γ[l] * level(sys.blocks[l+1]); end
    return K * E, E
end

"""
    anisotropicMarch(sys, steps; solve, start, fixed, fixedValues, source, each)

Implicit march. `solve(S_ff)` returns a function b -> x. `start = (u⁻, u⁰, w⁻, w⁰, e⁰)`: fields at all
nodes (vectors of w and of the ghost memories, one per mechanism); zero by default. `fixed`: own unknowns
imposed by `fixedValues(n)`. `source(n)` = force vector over the three levels, or `nothing`.
"""
function anisotropicMarch(sys, steps; solve, start=nothing, fixed=Int[], fixedValues=nothing, source=nothing, each=nothing)
    L, m = sys.L, sys.map; nAll = size(m.E, 1); nOwn = size(m.E, 2); nG = size(m.G, 1)
    if start === nothing
        z() = zeros(nAll); start = (z(), z(), [z() for _ in 1:L], [z() for _ in 1:L], [zeros(nG) for _ in 1:L])
    end
    uo, un, wo, wn, e = copy(start[1]), copy(start[2]), deepcopy(start[3]), deepcopy(start[4]), deepcopy(start[5])
    own = [p + (f - 1) * sys.Np for f in 1:sys.N for p in m.ownIndex]
    free = setdiff(1:nOwn, fixed); solver = solve(sys.S[free, free]); Sfx = sys.S[free, fixed]
    τ = zeros(size(m.H, 2)); g = m.G * un[own]                     # gradient at the start: from the own nodes
    K = sys.blocks
    for step in 1:steps
        τ .= 0
        for l in 1:L; τ .+= sys.tractions[l] * (sys.α[l] .* e[l] .+ sys.β[l] .* g); end
        ug = m.B * τ
        ws = [sys.α[l] .* wn[l] .+ sys.β[l] .* un for l in 1:L]
        r = -(K[1][1] * uo) .- K[1][2] * un .- K[1][3] * ug
        for l in 1:L
            r .+= K[l+1][1] * wo[l] .+ K[l+1][2] * wn[l] .+ K[l+1][3] * (ws[l] .+ sys.β[l] .* ug)
        end
        source === nothing || (r .+= sys.force * source(step))
        x = zeros(nOwn)
        isempty(fixed) || (x[fixed] .= fixedValues(step))
        x[free] .= solver(r[free] .- Sfx * x[fixed])
        up = m.E * x .+ ug; gp = m.G * x .+ m.H * τ
        for l in 1:L
            wo[l] = wn[l]; wn[l] = ws[l] .+ sys.β[l] .* up
            e[l] .= sys.α[l] .* e[l] .+ sys.β[l] .* (gp .+ g)
        end
        uo, un, g = un, up, gp
        each === nothing || each(step, un)
    end
    return un
end
