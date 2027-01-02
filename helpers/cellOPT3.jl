# helpers/cellOPT3.jl -- Claude-authored, January 2027 (src/ is not modified)
#
# Elastic / viscoelastic isotropic OPT3 with fourth-order cross terms and a free surface, 2-D P-SV and 3-D, written as an
# energy cell by cell. In a homogeneous medium it is exactly the OPT3 operator of src/ + flexOPT.CrossTermOPT3. What changes
# is the surface: the energy of a cut cell is integrated over its solid part, and the σ·n = 0 ghosts of
# src/cutCells/ghostBoundaries.jl enter on both sides, EᵀKE and EᵀME. K and M are then symmetric, K >= 0 and M > 0 (in every case
# tested), so the march cannot grow. The cut rows of src/cutCells (not symmetric) grow at high Vp/Vs, with or without the
# cross terms: dev/crossTermOPT3/README.md.
#
# OPT3 on one cell: bilinear shape functions with the weights (1,10,1)/12 in place of (1,4,1)/6, i.e. each average along an axis d
# receives (h_d²/12) ∂_d ⊗ ∂_d. These terms are polynomials, integrated over the solid part like the others.
# One body, smooth material. Across an interface, and always at a contact with water: helpers/cellOPT3Interfaces.jl (same README).
# Needs flexOPT loaded.

module CellOPT3

using LinearAlgebra, SparseArrays, Main.flexOPT
const X = flexOPT.CrossTermOPT3

# ---- polynomials of one cell, y in [0, 1]^D, shape function of corner c: Π (y_d or 1 - y_d)
"Coefficients of 1, y, y² of the product of two factors, each differentiated or not."
function pair1D(ca, da, cb, db)
    f(c, d) = d ? (c == 1 ? (1.0, 0.0) : (-1.0, 0.0)) : (c == 1 ? (0.0, 1.0) : (1.0, -1.0))
    a, b = f(ca, da), f(cb, db)
    (a[1] * b[1], a[1] * b[2] + a[2] * b[1], a[2] * b[2])
end

"T[a, b, moment]: ∫ of Σ_S (1/12)^|S| ∂_S ∂_p N_a ∂_S ∂_q N_b, S among the axes other than p and q (0: no derivative)."
function energyTensor(D, p, q, h)
    corners = vec(collect(CartesianIndices(ntuple(_ -> 0:1, D)))); nc = length(corners)
    T = zeros(nc, nc, 3^D); free = [d for d in 1:D if d != p && d != q]
    scale = (p == 0 ? 1.0 : 1 / h[p]) * (q == 0 ? 1.0 : 1 / h[q])
    for bits in 0:2^length(free)-1
        S = [d for (k, d) in enumerate(free) if (bits >> (k - 1)) & 1 == 1]
        for (a, A) in enumerate(corners), (b, B) in enumerate(corners)
            factors = [pair1D(A[d], d == p || d in S, B[d], d == q || d in S) for d in 1:D]
            for (m, e) in enumerate(CartesianIndices(ntuple(_ -> 1:3, D)))
                T[a, b, m] += scale / 12.0^length(S) * prod(factors[d][e[d]] for d in 1:D)
            end
        end
    end
    T
end
contract(T, m) = dropdims(sum(T .* reshape(m, 1, 1, :); dims=3); dims=3)

struct CellTables{D}
    h::NTuple{D,Float64}; mass::Array{Float64,3}; stiff::Dict{NTuple{2,Int},Array{Float64,3}}
    mass1::Matrix{Float64}; stiff1::Dict{NTuple{2,Int},Matrix{Float64}}          # whole cell
end
function CellTables(h::NTuple{D,Real}) where {D}
    full = [1 / prod(Tuple(e)) for e in CartesianIndices(ntuple(_ -> 1:3, D))]
    mass = energyTensor(D, 0, 0, h); stiff = Dict((p, q) => energyTensor(D, p, q, h) for p in 1:D for q in 1:D)
    CellTables{D}(Float64.(h), mass, stiff, contract(mass, vec(full)), Dict(k => contract(T, vec(full)) for (k, T) in stiff))
end

"Solid part of the cells: `state` 0 void, 1 whole, 2 cut (then `moments[cell]`, tensor degree >= 2)."
struct Cells{D}; n::NTuple{D,Int}; state::Array{Int8,D}; moments::Dict{CartesianIndex{D},Vector{Float64}}; end
wholeCells(n::NTuple{D,Int}) where {D} = Cells{D}(n, ones(Int8, n .- 1), Dict{CartesianIndex{D},Vector{Float64}}())
function Cells(g::flexOPT.CutCellGeometry{D}) where {D}
    Cells{D}(size(g.levelSet.φ), g.state, Dict(c => vec(m[ntuple(_ -> 1:3, D)...]) for (c, m) in g.moments))
end

"""
    assemble(entry, tables, cells; blocks) -> sparse matrix, node + (component - 1) Np

`entry(cell, ids, tensor)` returns the D × D matrix of element matrices (or `nothing`), with `tensor(p, q)` the element matrix of
∂_p ⊗ ∂_q over the solid part of the cell, `tensor(0, 0)` that of the mass.
"""
function assemble(entry, t::CellTables{D}, cells::Cells{D}; components=D) where {D}
    L = LinearIndices(cells.n); Np = length(L); corners = vec(collect(CartesianIndices(ntuple(_ -> 0:1, D)))); nc = length(corners)
    list = findall(!=(0), cells.state); parts = collect(Iterators.partition(list, 4000))
    total, turn = spzeros(components * Np, components * Np), ReentrantLock()            # small parts, added as they come: memory
    Threads.@threads for k in eachindex(parts)
        I, J, V = Int[], Int[], Float64[]
        foreach(v -> sizehint!(v, length(parts[k]) * D^2 * nc^2 ÷ 2), (I, J, V))
        for c in parts[k]
            ids = ntuple(a -> L[c+corners[a]], nc); cut = cells.state[c] == 2
            tensor(p, q) = cut ? contract(p == 0 ? t.mass : t.stiff[(p, q)], cells.moments[c]) : (p == 0 ? t.mass1 : t.stiff1[(p, q)])
            E = entry(c, ids, tensor); E === nothing && continue
            for i in 1:components, l in 1:components
                E[i, l] === nothing && continue
                for b in 1:nc, a in 1:nc
                    v = E[i, l][a, b]; v == 0 && continue
                    push!(I, ids[a] + (i - 1) * Np); push!(J, ids[b] + (l - 1) * Np); push!(V, v)
                end
            end
        end
        piece = sparse(I, J, V, components * Np, components * Np)
        lock(() -> (total += piece), turn)
    end
    total
end

meanOf(v, ids) = sum(v[q] for q in ids) / length(ids)
diagonalBlocks(m, D) = [i == l ? m : nothing for i in 1:D, l in 1:D]

"Isotropic stiffness (λ, μ), values at the nodes (extended over the void)."
stiffness(t::CellTables{D}, cells, λ, μ) where {D} = assemble(t, cells) do c, ids, T
    l, m = meanOf(λ, ids), meanOf(μ, ids); grad = m .* sum(T(d, d) for d in 1:D)
    [l .* T(i, k) .+ m .* T(k, i) .+ (i == k ? grad : zero(grad)) for i in 1:D, k in 1:D]
end
"Mass (same weights as the force when ρ = 1)."
mass(t::CellTables{D}, cells, ρ) where {D} = assemble((c, ids, T) -> diagonalBlocks(meanOf(ρ, ids) .* T(0, 0), D), t, cells)

"""
    system((ρ, λ, μ), φ, axes; cross=true, relaxation=[], foot, snap=1e-3, fit) -> NamedTuple

Reduced system on the solid nodes, {φ <= 0} = solid (`φ = nothing`: no surface), one spacing h. With `relaxation = [(Δλ_l, Δμ_l), ...]`
(nodal arrays) the medium is viscoelastic, σ = C:ε(u) - Σ ΔC_l:ε(w_l), ẇ_l = ω_l (u - w_l).
`M, K, Kl, G` (force weights): per unit volume, unknowns k + (component - 1) n. `E`: all nodes from the unknowns.
`field(ũ)`: displacement at all nodes; `unknown(u)`: its inverse; `force(f)`: right-hand side of a nodal force density.
"""
function system((ρ, λ, μ), φ, axes::NTuple{D,AbstractVector}; cross::Bool=true, relaxation=[], foot=nothing, snap=1e-3,
        fit=flexOPT.GhostFit()) where {D}
    h = Float64(axes[1][2] - axes[1][1]); n = map(length, axes); Np = prod(n); t = CellTables(ntuple(_ -> h, D))
    if φ === nothing
        cells = wholeCells(n); solid = trues(n); E = sparse(1.0I, D * Np, D * Np); own = collect(1:Np)
    else
        level = flexOPT.levelSetFromFunction(p -> (v = φ(p...); abs(v) < snap * h ? 0.0 : v), collect.(axes))
        cells = Cells(flexOPT.CutCellGeometry(level; maxDegree=2)); solid = flexOPT.sideMask(level)
        point(p) = abs(φ(p...)) > 3 * (fit.band + 1) * h ? nothing : foot(Tuple(p), h)
        nearest(x) = CartesianIndex(ntuple(d -> clamp(round(Int, (x[d] - axes[d][1]) / h) + 1, 1, n[d]), D))
        E, own = flexOPT.ghostMapElastic(axes, solid, point, x -> (I = nearest(x); (λ[I], μ[I])); fit)
    end
    part = correctedPart((ρ, λ, μ), ntuple(_ -> h, D), cells.state .== 1)
    reduce2(A) = (B = E' * A * E; dropzeros!((B + sparse(B')) ./ 2))
    M, K, G = mass(t, cells, ρ), stiffness(t, cells, λ, μ), mass(t, cells, one.(ρ))
    S = spzeros(D * Np, D * Np)
    terms(what, moduli) = crossTerms(what, (ρ, λ, μ), moduli, t, cells, part)
    if cross; K += terms(:K, (λ, μ)); M += terms(:M, (λ, μ)); S = terms(:S, (λ, μ)); end
    M, K = reduce2(M), reduce2(K); GC.gc()
    Kl = map(relaxation) do moduli
        A = stiffness(t, cells, moduli...); cross && (A += terms(:K, moduli)); A = reduce2(A); GC.gc(); A
    end
    St = sparse(S'); pick = [p + (f - 1) * Np for f in 1:D for p in own]
    field(x) = (u = E * x; u .+ St * u)
    unknown(u) = (v = copy(u); for _ in 1:12; v .= u .- St * v; end; v[pick])
    Et = sparse(E'); GC.gc()
    (; M, K, Kl, force=f -> Et * (G * (f .+ S * f)), E, own, solid, field, unknown, n, Np, h, cells)
end

"""
    crossTerms(:K | :M | :S, (ρ, λ, μ), (λK, μK), tables, cells, part)

The matrices of flexOPT.CrossTermOPT3, same coefficients (README of dev/crossTermOPT3), with three additions: assembled like the rest
(less memory in 3-D), multiplied by `part[cell]`, and with moduli of K that can be those of one relaxation, α staying that of (λ, μ).
"""
function crossTerms(what, (ρ, λ, μ), (λK, μK), t::CellTables{D}, cells, part) where {D}
    first1 = [X.cellDifference(t.h, (i,)) for i in 1:D]; second(i, o) = X.cellDifference(t.h, (i, o))
    dd = Dict((i, l) => first1[i] * first1[l]' for i in 1:D for l in 1:D)
    dddd = Dict((i, l, o) => second(i, o) * second(l, o)' for i in 1:D for l in 1:D for o in 1:D if o != i && o != l)
    assemble(t, cells) do c, ids, _
        (part[c] == 0 || any(q -> μ[q] <= 1e-6 * λ[q], ids)) && return nothing
        l0, m0 = meanOf(λ, ids), meanOf(μ, ids); α(i, l) = part[c] * X.alpha(l0, m0, t.h[i], t.h[l])
        bK, mK = minimum(q -> λK[q] + μK[q], ids), minimum(q -> μK[q], ids)     # smallest moduli: K stays >= 0
        map(CartesianIndices((D, D))) do I
            i, l = Tuple(I)
            what === :S && return i == l ? nothing : α(i, l) .* dd[(i, l)]
            what === :M && return i == l ? nothing : 2α(i, l) * meanOf(ρ, ids) .* dd[(i, l)]
            others = [o for o in 1:D if o != i && o != l]; isempty(others) && return nothing
            sum((i == l ? 2α(i, o) * bK : bK * (α(i, o) + α(l, o)) + 2mK * α(i, l)) .* dddd[(i, l, o)] for o in others)
        end
    end
end

"""
    correctedPart((ρ, λ, μ), h, whole; contrast=1.25) -> array over the cells

Part of the cross-term correction used in each cell (0 to 1). In 2-D a corrected cell never has a negative mass: 1 in every whole
cell. In 3-D it has one above Vp/Vs = √3 (expansion of the cell, |α| > h²/24): harmless where the neighbours are alike, their sum is
positive, but next to a boundary or a contrast the march explodes. There only the part that keeps the mass of the cell positive is used.
"""
function correctedPart((ρ, λ, μ), h::NTuple{D,Real}, whole::AbstractArray{Bool,D}; contrast=1.25) where {D}
    part = Float64.(whole); D == 2 && return part
    corners = CartesianIndices(ntuple(_ -> 0:1, D)); cells = CartesianIndices(whole)
    r = zeros(size(whole)); big = zeros(size(whole))
    for c in cells
        m = ntuple(k -> sum((ρ, λ, μ)[k][c+o] for o in corners) / 2^D, 3); r[c] = m[1]
        big[c] = maximum(abs(X.alpha(m[2], m[3], h[i], h[l])) * 24 / min(h[i], h[l])^2 for i in 1:D for l in 1:D if i != l)
    end
    near = CartesianIndices(ntuple(_ -> -1:1, D))
    alike(v, c) = (q = extrema(v[c+o] for o in near); q[2] <= contrast * q[1])
    for c in cells
        (!whole[c] || big[c] <= 1) && continue
        all(o -> checkbounds(Bool, whole, c + o) && whole[c+o] && μ[c] > 0, near) && alike(r, c) && alike(big, c) && continue
        part[c] = 1 / big[c]
    end
    part
end

"Conjugate gradients with the diagonal as preconditioner; returns the number of iterations."
function cg!(x, A, b, d, w; tol=1e-10, maxit=500)
    mul!(w.r, A, x); w.r .= b .- w.r; target = tol * norm(b); target == 0 && (x .= 0; return 0)
    w.z .= w.r ./ d; w.p .= w.z; rz = dot(w.r, w.z)
    for it in 1:maxit
        norm(w.r) <= target && return it - 1
        mul!(w.q, A, w.p); a = rz / dot(w.p, w.q); x .+= a .* w.p; w.r .-= a .* w.q
        w.z .= w.r ./ d; new = dot(w.r, w.z); w.p .= w.z .+ (new / rz) .* w.p; rz = new
    end
    error("conjugate gradients: no convergence in $maxit iterations")
end
"Stabilised bi-conjugate gradients, same arguments: coupled with water the system is not symmetric."
function bicgstab!(x, A, b, d, w; tol=1e-10, maxit=500)
    r = similar(b); mul!(r, A, x); r .= b .- r; target = tol * norm(b); target == 0 && (x .= 0; return 0)
    r0 = copy(r); p = copy(r); v = similar(r); s = similar(r); t = similar(r); y = similar(r); z = similar(r); rho = dot(r0, r)
    for it in 1:maxit
        norm(r) <= target && return it - 1
        y .= p ./ d; mul!(v, A, y); a = rho / dot(r0, v); s .= r .- a .* v; z .= s ./ d; mul!(t, A, z); o = dot(t, s) / dot(t, t)
        x .+= a .* y .+ o .* z; r .= s .- o .* t; new = dot(r0, r); p .= r .+ (new / rho) * (a / o) .* (p .- o .* v); rho = new
    end
    error("bi-conjugate gradients: no convergence in $maxit iterations")
end
"Matrix times vector, on all threads (columns read as rows: the transposed matrix is stored)."
struct Sym; A::SparseMatrixCSC{Float64,Int}; end
asRows(A, symmetric) = Sym(symmetric ? A : sparse(A'))
function LinearAlgebra.mul!(y::AbstractVector, S::Sym, x::AbstractVector)
    r, v = rowvals(S.A), nonzeros(S.A)
    Threads.@threads :static for i in axes(S.A, 2)
        s = 0.0; @inbounds @simd for k in nzrange(S.A, i); s += v[k] * x[r[k]]; end; @inbounds y[i] = s
    end
    y
end

"""
    march(s, dt, steps; rates=[], start=(zero, zero), memory=(zero, zero), source=nothing, each, sponge=nothing, tol)

Implicit march, weights (1, 10, 1)/12 on K and on the force. `source(m)`: right-hand side `s.force(f(t_m))` at the time
level m (m = 0 is the start), or `nothing`. `start`: unknowns at the levels -1 and 0,
`memory`: same for the w_l, two lists. `each(m, ũ)` after every step.
`sponge`: factor of the velocity at every unknown (1: none). `rates`: ω_l of the viscoelastic medium.
"""
function march(s, dt, steps; rates=Float64[], start=nothing, memory=nothing, source=nothing, each=nothing, sponge=nothing, tol=1e-10)
    N = size(s.M, 1); L = length(rates); length(s.Kl) == L || throw(ArgumentError("one rate per mechanism"))
    a = [(1 - r * dt / 2) / (1 + r * dt / 2) for r in rates]; b = [(r * dt / 2) / (1 + r * dt / 2) for r in rates]
    A = s.K ./ 12; for l in 1:L; A -= (b[l] / 12) .* s.Kl[l]; L > 1 && GC.gc(); end              # instantaneous stiffness (GC: memory in 3-D)
    symmetric = get(s, :symmetric, true); A = asRows(A + s.M ./ dt^2, symmetric); diagonal = diag(A.A)
    M, K, Kl = asRows(s.M ./ dt^2, symmetric), asRows(s.K, symmetric), Sym.(s.Kl); solve! = symmetric ? cg! : bicgstab!; L > 1 && GC.gc()
    old, now = start === nothing ? (zeros(N), zeros(N)) : copy.(start); new, rhs, x, y = (zeros(N) for _ in 1:4)
    wo, wn = memory === nothing ? ([zeros(N) for _ in 1:L], [zeros(N) for _ in 1:L]) : (copy.(memory[1]), copy.(memory[2]))
    ws = [zeros(N) for _ in 1:L]; work = (; r=zeros(N), z=zeros(N), p=zeros(N), q=zeros(N)); most = 0
    for m in 1:steps
        x .= 2 .* now .- old; mul!(rhs, M, x)
        x .= (10 .* now .+ old) ./ 12; mul!(y, K, x); rhs .-= y
        for l in 1:L
            ws[l] .= a[l] .* wn[l] .+ b[l] .* now
            x .= (ws[l] .+ 10 .* wn[l] .+ wo[l]) ./ 12; mul!(y, Kl[l], x); rhs .+= y
        end
        if source !== nothing
            for (k, w) in ((m, 1), (m - 1, 10), (m - 2, 1)); g = source(k); g === nothing || (rhs .+= (w / 12) .* g); end
        end
        new .= 2 .* now .- old; most = max(most, solve!(new, A, rhs, diagonal, work; tol))
        sponge === nothing || (new .= now .+ sponge .* (new .- now))
        for l in 1:L; wo[l] .= wn[l]; wn[l] .= ws[l] .+ b[l] .* new; end
        old, now, new = now, new, old
        each === nothing || each(m, now)
    end
    (; old, now, iterations=most)
end

end # module
