# application/InverseLab/pluto/InverseLabCore.jl -- the numerical core of the Pluto version of
# flexOPT Lab (M2 "Problème inverse", Jan. 2027). Claude-authored; nothing in src/ is touched.
#
# The operators are the real OPT recipes of flexOPT (helpers/famousOperators.jl), turned into
# monomial lists by helpers/exportRecipeJSON.jl (recipeToDict) and assembled here as sparse
# matrices on a rectangular grid:
#
#   time equations (3 time levels):  A₊ uⁿ⁺¹ + A₀ uⁿ + A₋ uⁿ⁻¹ = sⁿ        (A₊ factorised once)
#   frequency / static:              K u = s
#
# Everything stays exact at the discrete level: the adjoint is the true transpose of the
# space-time system, so the adjoint gradient equals finite differences to round-off.

using SparseArrays, LinearAlgebra

# ------------------------------------------------------------------------------- grid and models
# Boundary condition of each edge: :fixed (u = 0), :free (σ·n = 0, i.e. ∂u/∂n = 0 for the one-field
# equations, by an even ghost node), :absorbing (u = 0 on the edge behind a sponge layer of `pad` cells).
const LAB_BCS = (:fixed, :free, :absorbing)
const LAB_BC_DEFAULT = (top=:fixed, bottom=:absorbing, left=:absorbing, right=:absorbing)
const LabBC = NamedTuple{(:top, :bottom, :left, :right),NTuple{4,Symbol}}
struct LabGrid
    nx::Int
    nz::Int
    pad::Int                      # absorbing layer width (cells), inside nx × nz
    bc::LabBC
end
LabGrid(nx, nz, pad) = LabGrid(Int(nx), Int(nz), Int(pad), LAB_BC_DEFAULT)
function LabGrid(nx, nz, pad, bc::NamedTuple)
    b = merge(LAB_BC_DEFAULT, bc)                    # unspecified edges keep the default
    for v in values(b)
        v in LAB_BCS || error("boundary condition $(v): choose among $(LAB_BCS)")
    end
    LabGrid(Int(nx), Int(nz), Int(pad), LabBC((b.top, b.bottom, b.left, b.right)))
end
labNodes(g::LabGrid) = g.nx * g.nz
labIdx(g::LabGrid, i, j) = i + (j - 1) * g.nx                       # 1-based, i horizontal, j depth
labInside(g::LabGrid, i, j) = 1 <= i <= g.nx && 1 <= j <= g.nz

"Nodes that carry an equation: the interior, plus the nodes of the free edges."
rowRange(g::LabGrid) = ((g.bc.left == :free ? 1 : 2):(g.bc.right == :free ? g.nx : g.nx - 1),
                        (g.bc.top == :free ? 1 : 2):(g.bc.bottom == :free ? g.nz : g.nz - 1))

"Mirror an index across a free edge (even ghost node: u(1 − k) = u(1 + k)); other indices are left as they are."
function mirrorIdx(g::LabGrid, i, j)
    i < 1 && g.bc.left == :free && (i = 2 - i)
    i > g.nx && g.bc.right == :free && (i = 2g.nx - i)
    j < 1 && g.bc.top == :free && (j = 2 - j)
    j > g.nz && g.bc.bottom == :free && (j = 2g.nz - j)
    return i, j
end

"Default background values and the anomaly (variable, factor) for each lab PDE."
const LAB_DEFAULTS = Dict(
    "SH"        => (base=Dict("ρ" => 1.0, "μ" => 0.64), anom=("μ", 1.44), damped=true),
    "GPR"       => (base=Dict("ε" => 1.5, "σ" => 0.02, "ν" => 1.0), anom=("ε", 0.7), damped=true),
    "diffusion" => (base=Dict("c" => 1.0, "K" => 0.1), anom=("K", 2.5), damped=false),
    "advdiff"   => (base=Dict("vx" => 0.3, "vz" => 0.0, "K" => 0.08), anom=("K", 2.5), damped=false),
    "elastic"   => (base=Dict("ρ" => 1.0, "λ" => 0.25, "μ" => 0.3), anom=("μ", 1.3), damped=true),
    "helmholtz" => (base=Dict("ρ" => 1.0, "μ" => 0.64), anom=("μ", 1.44), damped=true),
    "static"    => (base=Dict("λ" => 1.0, "μ" => 1.0), anom=("μ", 0.4), damped=false),
)

"Material model: Dict var => array nx × nz."
function uniformModel(g::LabGrid, pde)
    Dict(k => fill(v, g.nx, g.nz) for (k, v) in LAB_DEFAULTS[pde].base)
end

"Disc anomaly (factor × background) of radius r at (ic, jc)."
function addDisc!(m, g::LabGrid, var, factor; ic=g.nx ÷ 2, jc=round(Int, 0.62g.nz), r=0.16g.nz)
    for j in 1:g.nz, i in 1:g.nx
        (i - ic)^2 + (j - jc)^2 < r^2 && (m[var][i, j] *= factor)
    end
    m
end

# ------------------------------------------------------------------------------- the recipe as entries
# One entry = one (row, column, time offset) coefficient, a polynomial in node material values.
struct Term
    c::Float64
    factors::Vector{Tuple{String,Int,Int}}      # (variable, node index (0 = scalar), power)
end
struct Entry
    row::Int
    col::Int
    toff::Int                                   # -1, 0, +1 for time equations; 0 otherwise
    terms::Vector{Term}
end

isTimeRecipe(d) = any(==("t"), d["coordinates"])
nFields(d) = length(d["fields"])
nExprs(d) = maximum(e["expr"] for e in d["lhs"])

"""
    buildEntries(d, g) -> (entries, ndof)

Rows exist for interior nodes and for the nodes of free edges; the other edge nodes are kept at zero
(Dirichlet rows). On a free edge the stencil reaches a ghost node outside the grid: it is mirrored
inside (even ghost), which gives ∂u/∂n = 0. The matrix is then no longer symmetric on that edge
(the edge row couples twice to its inner neighbour); reciprocity still holds between points that are
not on the free edge. The adjoint stays exact, since it is the transpose of whatever is assembled.
"""
function buildEntries(d, g::LabGrid)
    N = labNodes(g); time = isTimeRecipe(d)
    if any(==(:free), values(g.bc)) && nFields(d) > 1
        error("free surface: available here for the one-field equations only (SH, GPR, diffusion, advdiff, helmholtz). " *
              "For elastic and static, σ·n = 0 mixes λ and μ: flexOPT does it with its ghost boundaries " *
              "(src/cutCells/ghostBoundaries.jl), not this light notebook. Choose u = 0 or absorbing.")
    end
    entries = Entry[]
    irange, jrange = rowRange(g)
    for j in jrange, i in irange, e in d["lhs"]
        off = e["offset"]
        ii, jj = mirrorIdx(g, i + off[1], j + off[2])
        labInside(g, ii, jj) || continue
        toff = time ? off[3] : 0
        row = (e["expr"] - 1) * N + labIdx(g, i, j)
        col = (e["field"] - 1) * N + labIdx(g, ii, jj)
        terms = Term[]
        for t in e["terms"]
            fs = Tuple{String,Int,Int}[]
            for (base, o, p) in t["m"]
                if o === nothing
                    push!(fs, (base, 0, p))
                else
                    mi, mj = mirrorIdx(g, i + o[1], j + o[2])
                    mi = clamp(mi, 1, g.nx); mj = clamp(mj, 1, g.nz)
                    push!(fs, (base, labIdx(g, mi, mj), p))            # materials do not depend on t
                end
            end
            push!(terms, Term(t["c"], fs))
        end
        push!(entries, Entry(row, col, toff, terms))
    end
    return entries, nFields(d) * N
end

termValue(t::Term, m, scal) = t.c * prod((n == 0 ? scal[b] : m[b][n])^p for (b, n, p) in t.factors; init=1.0)
entryValue(e::Entry, m, scal) = sum(termValue(t, m, scal) for t in e.terms)

"Assemble one sparse matrix per time offset (Dict toff => matrix), ndof × ndof."
function labAssemble(entries, ndof, m, scal=Dict{String,Float64}(); T=Float64)
    out = Dict{Int,SparseMatrixCSC{T,Int}}()
    for toff in unique(e.toff for e in entries)
        sel = filter(e -> e.toff == toff, entries)
        out[toff] = sparse([e.row for e in sel], [e.col for e in sel], T[entryValue(e, m, scal) for e in sel], ndof, ndof)
    end
    out
end

# Dirichlet rows for the edge nodes that carry no equation (u = 0 and absorbing edges): identity in the "new" matrix
function edgeRows(g::LabGrid, nf)
    N = labNodes(g); r = Int[]
    irange, jrange = rowRange(g)
    for f in 1:nf, j in 1:g.nz, i in 1:g.nx
        (i in irange && j in jrange) || push!(r, (f - 1) * N + labIdx(g, i, j))
    end
    r
end

"Absorbing profile σ(x) ∈ [0, 1] on the nodes (0 inside, quadratic ramp in the pad of each absorbing edge)."
function spongeProfile(g::LabGrid)
    s = zeros(labNodes(g))
    g.pad > 0 || return s
    for j in 1:g.nz, i in 1:g.nx
        dl = g.bc.left == :absorbing ? max(g.pad - (i - 1), 0) : 0
        dr = g.bc.right == :absorbing ? max(i - (g.nx - g.pad), 0) : 0
        dt = g.bc.top == :absorbing ? max(g.pad - (j - 1), 0) : 0
        db = g.bc.bottom == :absorbing ? max(j - (g.nz - g.pad), 0) : 0
        s[labIdx(g, i, j)] = (min(max(dl, dr, dt, db), g.pad) / g.pad)^2
    end
    s
end

# ------------------------------------------------------------------------------- time stepping
"""
    TimeSim: everything needed to run forward and adjoint for one model.
    `damp` (per dof) is computed once from a reference model and then FROZEN, so that the
    absorbing layer does not depend on the model (otherwise the gradient would pick it up).
"""
struct TimeSim
    g::LabGrid
    entries::Vector{Entry}
    ndof::Int
    Ap::SparseMatrixCSC{Float64,Int}
    A0::SparseMatrixCSC{Float64,Int}
    Am::SparseMatrixCSC{Float64,Int}
    F::Any                                      # factorisation of Ap
    nt::Int
    dt::Float64
end

"Damping per dof from a reference model: σmax · σ(x) · (row sum of A₊) · Δt / 2."
function referenceDamping(d, g::LabGrid, entries, ndof, mref; σmax=0.5)
    A = labAssemble(entries, ndof, mref)
    rs = vec(sum(abs.(A[1]); dims=2))
    sp = repeat(spongeProfile(g), nFields(d))
    return σmax .* sp .* rs .* (d["Δ"][3] / 2)
end

function TimeSim(d, g::LabGrid, entries, ndof, m, damp; nt=400)
    A = labAssemble(entries, ndof, m)
    Ap, A0, Am = A[1], get(A, 0, spzeros(ndof, ndof)), get(A, -1, spzeros(ndof, ndof))
    D = spdiagm(0 => damp)
    Ap = Ap + D; Am = Am - D
    keep = ones(ndof); keep[edgeRows(g, nFields(d))] .= 0      # u = 0 on the edges: identity rows
    Kp, Ke = spdiagm(0 => keep), spdiagm(0 => 1 .- keep)
    Ap = dropzeros(Kp * Ap + Ke); A0 = dropzeros(Kp * A0); Am = dropzeros(Kp * Am)
    TimeSim(g, entries, ndof, Ap, A0, Am, lu(Ap), nt, d["Δ"][3])
end

labRicker(nt, dt, f0; t0=1.2 / f0) = [(1 - 2(π * f0 * (n * dt - t0))^2) * exp(-(π * f0 * (n * dt - t0))^2) for n in 0:nt-1]
labGaussPulse(nt, dt, w; t0=3w) = [exp(-((n * dt - t0) / w)^2) for n in 0:nt-1]

"""
    labForward(S, src; rec=Int[], store=false)

`src` = list of (dof, wavelet) pairs; returns (traces = rec × time, U = ndof × nt if store).
Equation n (n = 2 … nt-1): A₊ U[:, n+1] = s_n − A₀ U[:, n] − A₋ U[:, n-1].
"""
function labForward(S::TimeSim, src; rec=Int[], store=false)
    u_m, u_0 = zeros(S.ndof), zeros(S.ndof)
    U = store ? zeros(S.ndof, S.nt) : zeros(0, 0)
    tr = zeros(length(rec), S.nt)
    b = zeros(S.ndof)
    for n in 2:S.nt-1
        mul!(b, S.A0, u_0); mul!(b, S.Am, u_m, -1.0, -1.0)          # b = −A₀u⁰ − A₋u⁻
        for (k, w) in src; b[k] += w[n]; end
        u_p = S.F \ b
        if n % 25 == 0 && !(maximum(abs, u_p) < 1e10)
            error("the time march blows up at step $(n): this recipe is not stable with Δt = $(S.dt) " *
                  "for these material values (lower the velocity / diffusivity, or use another scheme)")
        end
        u_m, u_0 = u_0, u_p
        store && (U[:, n+1] = u_p)
        tr[:, n+1] = u_p[rec]
    end
    return (traces=tr, U=U)
end

"""
    labAdjoint(S, g_of_k) -> Λ (ndof × nt)

∂J/∂U[:, k] = g_of_k(k) (a vector). Stationarity of the Lagrangian with respect to U[:, k]:
  g_k + A₊ᵀ λ_{k-1} + A₀ᵀ λ_k + A₋ᵀ λ_{k+1} = 0,   λ_n = 0 for n ≥ nt.
"""
function labAdjoint(S::TimeSim, g_of_k)
    Λ = zeros(S.ndof, S.nt)
    ApT, A0T, AmT = transpose(S.F), transpose(S.A0), transpose(S.Am)
    for k in S.nt:-1:3
        b = -g_of_k(k)
        k <= S.nt - 1 && (b .-= A0T * Λ[:, k])
        k <= S.nt - 2 && (b .-= AmT * Λ[:, k+1])
        Λ[:, k-1] = ApT \ b
    end
    Λ
end

"""
    labGradient(S, m, U, Λ, vars) -> Dict var => nx × nz

dJ/dm = Σ_n λ_nᵀ ∂(A₊U_{n+1} + A₀U_n + A₋U_{n-1})/∂m (sum over the recipe entries, exact).
"""
function labGradient(S::TimeSim, m, U, Λ, vars; scal=Dict{String,Float64}())
    g = S.g; G = Dict(v => zeros(g.nx, g.nz) for v in vars)
    edge = Set(edgeRows(g, size(U, 1) ÷ labNodes(g)))
    nt = S.nt
    for e in S.entries
        e.row in edge && continue
        r = e.toff                                    # λ_n pairs with U_{n+toff}
        nlo, nhi = max(2, 1 - r), min(nt - 1, nt - r)
        corr = 0.0
        @inbounds for n in nlo:nhi
            corr += Λ[e.row, n] * U[e.col, n+r]
        end
        corr == 0.0 && continue
        for t in e.terms, (fi, (b, q, p)) in enumerate(t.factors)
            (q == 0 || !(b in vars)) && continue
            dv = t.c * p * m[b][q]^(p - 1)
            for (fj, (b2, q2, p2)) in enumerate(t.factors)
                fj == fi && continue
                dv *= (q2 == 0 ? scal[b2] : m[b2][q2])^p2
            end
            G[b][q] += dv * corr
        end
    end
    G
end

# ------------------------------------------------------------------------------- frequency / static
"Assemble K (complex for helmholtz) with an absorbing layer (frozen from a reference model)."
function freqMatrix(d, g::LabGrid, entries, ndof, m, scal; damp=nothing)
    T = haskey(scal, "ω") ? ComplexF64 : Float64
    K = labAssemble(entries, ndof, m, scal; T=T)[0]
    damp === nothing || (K = K + spdiagm(0 => damp))
    keep = ones(ndof); keep[edgeRows(g, nFields(d))] .= 0
    dropzeros(spdiagm(0 => T.(keep)) * K + spdiagm(0 => T.(1 .- keep)))
end

"im·σ·(mass part of the diagonal): the mass part is K(ω) − K(0) on the diagonal, from a reference model."
function freqDamping(d, g::LabGrid, entries, ndof, mref, ω; σmax=0.6)
    K1 = labAssemble(entries, ndof, mref, Dict("ω" => ω))[0]
    K0 = labAssemble(entries, ndof, mref, Dict("ω" => 0.0))[0]
    M = abs.(diag(K1) .- diag(K0))
    return im .* σmax .* repeat(spongeProfile(g), nFields(d)) .* M
end

"Gradient for K(m) u = s with J = ½ Σ_rec |u|²: Kᵀλ = −conj(u_rec), dJ/dm = Re Σ λᵀ ∂K u."
function freqGradient(entries, edge, m, scal, u, λ, vars, g::LabGrid)
    G = Dict(v => zeros(g.nx, g.nz) for v in vars)
    for e in entries
        e.row in edge && continue
        corr = λ[e.row] * u[e.col]
        for t in e.terms, (fi, (b, q, p)) in enumerate(t.factors)
            (q == 0 || !(b in vars)) && continue
            dv = t.c * p * m[b][q]^(p - 1)
            for (fj, (b2, q2, p2)) in enumerate(t.factors)
                fj == fi && continue
                dv *= (q2 == 0 ? scal[b2] : m[b2][q2])^p2
            end
            G[b][q] += real(dv * corr)
        end
    end
    G
end

# ------------------------------------------------------------------------------- sources
"Source dofs: scalar PDEs a point; elastic/static a vertical force, or (static) an isotropic expansion."
function sourceDofs(d, g::LabGrid, i, j; kind=:point)
    N = labNodes(g)
    if nFields(d) == 1
        return [(labIdx(g, i, j), 1.0)]
    elseif kind == :expansion
        return [(labIdx(g, i + 1, j), 1.0), (labIdx(g, i - 1, j), -1.0), (N + labIdx(g, i, j + 1), 1.0), (N + labIdx(g, i, j - 1), -1.0)]
    else
        return [(N + labIdx(g, i, j), 1.0)]                      # vertical component
    end
end
receiverDof(d, g::LabGrid, i, j) = (nFields(d) == 1 ? 0 : labNodes(g)) + labIdx(g, i, j)
