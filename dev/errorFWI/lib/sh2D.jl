# dev/errorFWI/lib/sh2D.jl -- 2-D SH on top of application/InverseLab/pluto/InverseLabCore.jl
# (included, not modified). What is added here:
#   * grids: physical h, Δt with the recipe made at Δ = (1, 1, 0.5): ρ' = ρ (0.5/Δt)², μ' = μ/h²;
#   * the source goes through Γ (labForward alone injects f on one row);
#   * no sponge: edges are u = 0 at the same physical place on every grid (same exact problem);
#   * linearised fields with many right-hand sides (J̃), error field e, B-spline model basis.
using SparseArrays, LinearAlgebra
include(joinpath(EF_ROOT, "application", "InverseLab", "pluto", "InverseLabCore.jl"))

struct Setup                         # physical set-up, lengths in coarse cells, c0 = 1, ρ = 1
    Lx::Float64; Lz::Float64; f0::Float64; t0::Float64; T::Float64
    src::Vector{NTuple{2,Float64}}; rec::Vector{NTuple{2,Float64}}
end
struct Disc                          # one recipe on one grid
    d::Dict; g::LabGrid; entries::Vector{Entry}; h::Float64; dt::Float64; nt::Int; n::Int
end
function Disc(d, S::Setup, h; C=0.4)
    dt = C * h; g = LabGrid(round(Int, S.Lx / h) + 1, round(Int, S.Lz / h) + 1, 1)
    en, n = buildEntries(d, g)
    Disc(d, g, en, h, dt, round(Int, S.T / dt) + 1, n)
end
node(D::Disc, p) = labIdx(D.g, round(Int, p[1] / D.h) + 1, round(Int, p[2] / D.h) + 1)
gridOf(D::Disc, f) = [f((i - 1) * D.h, (j - 1) * D.h) for i in 1:D.g.nx, j in 1:D.g.nz]
scaled(D::Disc, μ; ρ=1.0) = Dict("ρ" => ρ .* fill((0.5 / D.dt)^2, size(μ)), "μ" => μ ./ D.h^2)
sim(D::Disc, μ; ρ=1.0) = TimeSim(D.d, D.g, D.entries, D.n, scaled(D, μ; ρ), zeros(D.n); nt=D.nt)
ricker2(t, f0) = (1 - 2(π * f0 * t)^2) * exp(-(π * f0 * t)^2)

"Point force R(t)δ(x-xs) through Γ, as the (dof, wavelet) list of labForward (step n is t = (n-1)Δt)."
function gammaSource(D::Disc, S::Setup, p; Γ=D.d, gamma=true)
    s(n) = ricker2((n - 1) * D.dt - S.t0, S.f0) / D.h^2; k0 = node(D, p); W = Dict{Int,Vector{Float64}}()
    gamma || return [(k0, [s(n) for n in 1:D.nt])]
    for e in Γ["rhs"]
        o = e["offset"]; k = k0 - o[1] - o[2] * D.g.nx; c = sum(t["c"] for t in e["terms"])
        w = get!(() -> zeros(D.nt), W, k)
        for n in 1:D.nt; w[n] += c * s(n + o[3]); end
    end
    return collect(W)
end
forward(D, T, S, p; store=false, kw...) = labForward(T, gammaSource(D, S, p; kw...); rec=[node(D, r) for r in S.rec], store)

"March T with right-hand sides B(n) (matrix ndof × nrhs, written into the buffer), traces only."
function marchRHS(T::TimeSim, rhs!, nrhs, rec)
    a, b0 = zeros(T.ndof, nrhs), zeros(T.ndof, nrhs); B = zeros(T.ndof, nrhs); out = zeros(length(rec), T.nt, nrhs)
    x = zeros(T.ndof)
    for n in 2:T.nt-1
        fill!(B, 0.0); rhs!(B, n)
        mul!(B, T.A0, b0, -1.0, 1.0); mul!(B, T.Am, a, -1.0, 1.0)
        for j in 1:nrhs; ldiv!(view(a, :, j), T.F, B[:, j]); end
        a, b0 = b0, a
        out[:, n+1, :] .= b0[rec, :]
    end
    return out
end

"Ã e = A ũ - Γ f (solver = simulation of Ã) or A e = A ũ - Γ f (solver = simulation of A)."
function errorField(D::Disc, A::TimeSim, solver::TimeSim, S, p, U)
    src = gammaSource(D, S, p)                       # D: discretisation of A (its Γ)
    edge = edgeRows(D.g, 1)
    function rhs!(B, n)
        b = view(B, :, 1)
        mul!(b, A.Ap, view(U, :, n + 1)); mul!(b, A.A0, view(U, :, n), 1.0, 1.0); mul!(b, A.Am, view(U, :, n - 1), 1.0, 1.0)
        for (k, w) in src; b[k] -= w[n]; end
        b[edge] .= 0.0
    end
    marchRHS(solver, rhs!, 1, [node(D, r) for r in S.rec])[:, :, 1]
end

# ---- model basis: tensor cubic B-splines (μ = 1 + Σ m_k φ_k), the same functions on every grid
bs3(x) = (a = abs(x); a < 1 ? 2 / 3 - a^2 + a^3 / 2 : a < 2 ? (2 - a)^3 / 6 : 0.0)
struct Basis; xs::Vector{Float64}; zs::Vector{Float64}; d::Float64; end
Base.length(b::Basis) = length(b.xs) * length(b.zs)
Basis(S::Setup, d) = Basis([i * d for i in -1:round(Int, S.Lx / d)+1], [i * d for i in -1:round(Int, S.Lz / d)+1], d)
basisMatrix(b::Basis, D::Disc) = reduce(hcat, [sparse(vec(gridOf(D, (x, z) -> bs3((x - xk) / b.d) * bs3((z - zk) / b.d)))) for zk in b.zs for xk in b.xs])

"∂A_τ/∂μ_q as triplets: A_τ is affine in μ, so (∂A_τ/∂m_k) = Σ_q Φ[q,k] ∂A_τ/∂μ_q = A_τ[μ=φ_k, ρ=0]."
function derivativeMatrices(D::Disc, Φ)
    edge = Set(edgeRows(D.g, 1)); out = Vector{NTuple{3,SparseMatrixCSC{Float64,Int}}}()
    en = [Entry(e.row, e.col, e.toff, filter(t -> any(f -> f[1] == "μ", t.factors), e.terms)) for e in D.entries if !(e.row in edge)]
    byq = [Tuple{Int,Int,Int,Float64}[] for _ in 1:D.n]
    for e in en, t in e.terms
        length(t.factors) == 1 && t.factors[1][3] == 1 || error("recipe is not affine in μ")
        push!(byq[t.factors[1][2]], (e.row, e.col, e.toff, t.c / D.h^2))
    end
    for k in axes(Φ, 2)
        I = [Int[] for _ in 1:3]; J = [Int[] for _ in 1:3]; V = [Float64[] for _ in 1:3]
        for q in SparseArrays.nonzeroinds(Φ[:, k]), (r, c, τ, v) in byq[q]
            s = τ + 2; push!(I[s], r); push!(J[s], c); push!(V[s], v * Φ[q, k])
        end
        push!(out, ntuple(s -> sparse(I[s], J[s], V[s], D.n, D.n), 3))
    end
    return out
end

"J̃: derivative of the traces with respect to the basis coefficients, by linearised marches."
function jacobian(D::Disc, T0::TimeSim, S, dA)
    K = length(dA); rec = [node(D, r) for r in S.rec]; J = zeros(length(rec) * T0.nt * length(S.src), K); m = length(rec) * T0.nt
    Threads.@threads for is in eachindex(S.src)              # one factorisation per task
        p = S.src[is]; T = clone(T0)
        U = forward(D, T, S, p; store=true).U
        for ks in Iterators.partition(1:K, 12)
            function rhs!(B, n)
                for (j, k) in enumerate(ks), τ in 1:3
                    mul!(view(B, :, j), dA[k][τ], view(U, :, n + τ - 2), -1.0, 1.0)
                end
            end
            J[(is-1)*m+1:is*m, ks] .= reshape(marchRHS(T, rhs!, length(ks), rec), m, length(ks))
        end
    end
    return J
end
"Copy of a simulation with its own factorisation (one per task)."
clone(T::TimeSim) = TimeSim(T.g, T.entries, T.ndof, T.Ap, T.A0, T.Am, lu(T.Ap), T.nt, T.dt)
"f(is, T) for every source, in parallel."
function perSource(f, T::TimeSim, S)
    out = Vector{Any}(undef, length(S.src))
    Threads.@threads for is in eachindex(S.src); out[is] = f(is, clone(T)); end
    return out
end
traces(D, T, S; kw...) = reduce(vcat, perSource((is, t) -> vec(forward(D, t, S, S.src[is]; kw...).traces), T, S))

"Exact 2-D solution, homogeneous full space (ρ = c = 1): ∫ R(t - r cosh θ) dθ / 2π."
function exact2D(r, t, f0, t0)
    t <= r && return 0.0
    θm = acosh(t / r); n = 400; w = θm / n
    sum((i in (0, n) ? 1 : isodd(i) ? 4 : 2) * ricker2(t - t0 - r * cosh(i * w), f0) for i in 0:n) * w / 3 / 2π
end
