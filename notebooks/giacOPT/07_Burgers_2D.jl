# %% [markdown]
# # giacOPT 7 — Burgers' equation in 2-D
#
# $$\partial_t u + \partial_x F(u) + \partial_y F(u) = 0,\qquad F(u) = u^2/2 ,$$
#
# This extends notebook 6 to two dimensions: OPT recipes on nodal fluxes, the Godunov
# flux, van Leer, and the MOOD cascade OPT5 → OPT3 → van Leer → Godunov.
# 1. GiacOPT builds the 2-D recipes for $\partial_x F + \partial_y H = f$ (Dirac × Dirac and
#    hat × hat, 3 × 3 and 5 × 5 points). They are **tensor products** of the 1-D recipes,
#    checked exactly: the $x$-flux uses the 1-D stencil $d$ along $x$, weighted by $\gamma$ across,
#    and the mass is $\Gamma = \gamma\otimes\gamma$. So the 2-D scheme is again conservative, with
#    interface fluxes $G^x_{i+1/2,j} = \sum_k g_k \sum_l \gamma_l F_{i+k,j+l}$.
# 2. Oblique planar shock and rarefaction (exact solution): upwind on the non-conservative
#    form moves the shock at the wrong speed, and the conservative schemes do not.
# 3. Smooth 2-D wave before breaking: orders 1 (Godunov), 2 (van Leer), 4 (OPT5 Dirac and hat,
#    with or without the cascade).
# 4. Four-quadrant Riemann problem with sign changes (shocks and transonic rarefactions),
#    compared with a fine-grid reference.
# 5. A smooth 2-D wave that breaks: where the cascade lowers the order.
#
# The MOOD details (relaxed maximum principle with a smooth-extremum test, entropy check
# on the linear levels, cascade levels, conservative lumping of Γ) are those of notebook
# 6, §7–9. Here they are applied on the 3 × 3 neighbourhood of a cell.

# %%
include("nbsetup.jl")
using SparseArrays

# %% [markdown]
# ## 1. 2-D recipes = tensor products of 1-D recipes

# %%
toQ(d) = Dict(k => parseq(v) for (k, v) in d)
dxF = FluxPDE(coords=["x"], fields=["F"], materials=Pair{String,Vector{String}}[],
    flux=[["0"]], rem=["diff(F(x),x)"], sources=["f"], force=["f(x)"])
dxyFH = FluxPDE(coords=["x", "y"], fields=["F", "H"], materials=Pair{String,Vector{String}}[],
    flux=[["0", "0"]], rem=["diff(F(x,y),x)+diff(H(x,y),y)"], sources=["f"], force=["f(x,y)"])
rec1(P, W, ν) = (r = buildRecipe(dxF, RecipeOptions(points=[P], testFunctions=[W], nu=[ν])); (d=toQ(rowDict(r)), γ=toQ(rowDict(r, which=:Γ))))

R1 = Dict{String,NamedTuple}()
for (name, P, W) in (("OPT3 Dirac", 3, dirac()), ("OPT5 Dirac", 5, dirac()), ("OPT3 hat", 3, hat(1)), ("OPT5 hat", 5, hat(1)))
    R1[name] = o = rec1(P, W, (P + 1) ÷ 2)
    t = @elapsed r2 = buildRecipe(dxyFH, RecipeOptions(points=[P, P], testFunctions=[W, W]))
    AF = toQ(rowDict(r2; i=1)); AH = toQ(rowDict(r2; i=2)); G2 = toQ(rowDict(r2; which=:Γ))
    tensor(a, b) = Dict((k, l) => ak * bl for (k, ak) in a for (l, bl) in b if !iszero(ak * bl))
    @printf("%-11s 2-D recipe in %.2f s: %d coefficients for F, %d for H, %d in Γ\n", name, t, length(AF), length(AH), length(G2))
    check("$name: A_F = d ⊗ γ, A_H = γ ⊗ d, Γ = γ ⊗ γ (exact)",
        AF == tensor(o.d, o.γ) && AH == tensor(o.γ, o.d) && G2 == tensor(o.γ, o.γ))
end
R1["upwind"] = rec1(2, dirac(), 2)       # backward (u > 0)
R1["downwind"] = rec1(2, dirac(), 1)     # forward  (u < 0)
showStencil(buildRecipe(dxyFH, RecipeOptions(points=[3, 3], testFunctions=[hat(1), hat(1)])), i=1,
    title="OPT3 hat, coefficients of F (offsets (x, y)):")

# %% [markdown]
# ## 2. Solver
#
# Cell-centred nodes on $[0,1]^2$, 3 ghost layers (periodic, or copies of the edge values
# for outflow). Interface fluxes in each direction:
# * **linear OPT** (Dirac or hat): $G^x_{i+1/2,j} = \sum_k g_k \sum_l \gamma_l F_{i+k,j+l}$, with
#   $g_k = \sum_{m\ge k} d_m$ (notebook 6, §1) and the transverse weights $\gamma$ ($\delta$ for the Dirac);
# * **Godunov**, and **van Leer** with a Godunov base (notebook 6, §8), along each line.
#
# Then $\Gamma\,\dot u = -\Delta_x G^x/h - \Delta_y G^y/h$, SSP-RK3, $\Delta t = 0.4\,h/(2\max|u|)$.
#
# **Cascade** (notebook 6, §9). Each cell has a level, starting at 1. A face uses the
# lowest-order level of the cells its stencil uses across the face: its two cells and, with
# the hat, the transverse cells of the $\gamma$ weights. With only the two cells, a face next to
# a troubled cell would still draw unlimited OPT5 data across the shock. $\Gamma_{(i,j),(i',j')}$ is taken from the lower-order
# level of the two cells, and its diagonal is set so each row sums to 1. A troubled cell
# moves one level down:
# * it leaves the range of its 3 × 3 neighbourhood, relaxed by $\max(10^{-3}(M - m),\ 10^{-6})$, unless
#   both directions show a smooth extremum. The absolute floor $10^{-6}$ is new compared with
#   notebook 6. Without it, round-off differences between OPT5 and the fallback fluxes walk
#   through flat regions cell by cell, because a relative tolerance shrinks with the range;
#   that made up about 6 % of the flagged cells;
# * or, on a linear level, its entropy production exceeds
#   $\max(\kappa\,|\Delta u|^3/h,\ 10^{-2})$, with $\kappa = 10^{-2}$.
#
# A scheme with one level is the plain (unlimited) scheme.

# %%
const NG = 3
burgersFlux(u) = u^2 / 2
godunov(a, b) = a <= b ? (a > 0 ? burgersFlux(a) : b < 0 ? burgersFlux(b) : 0.0) : max(burgersFlux(a), burgersFlux(b))
φvanLeer(r) = (r + abs(r)) / (1 + abs(r))
interfaceWeights(d) = (a = minimum(keys(d)); b = maximum(keys(d));
    Dict(k => sum(get(d, m, 0 // 1) for m in k:b) for k in a+1:b))
fw(d) = [k => Float64(v) for (k, v) in d if v != 0]

abstract type Flux2 end
struct LinFlux2 <: Flux2; name::String; g::Vector{Pair{Int,Float64}}; γ::Vector{Pair{Int,Float64}}; end
struct Godunov2 <: Flux2; name::String; end
struct VanLeer2 <: Flux2; name::String; gc::Vector{Pair{Int,Float64}}; end
LinFlux2(name, o::NamedTuple) = LinFlux2(name, fw(interfaceWeights(o.d)), fw(o.γ))
massRow(s::LinFlux2) = s.γ; massRow(s) = [0 => 1.0]

"u on direction d at normal index n, transverse index t (padded array)."
@inline at(U, d, n, t) = d == 1 ? U[NG+n, NG+t] : U[NG+t, NG+n]

"Interface fluxes in direction d: G[a, t] between cells a-1 and a, a = 1..N+1."
function faceFlux(U, s::LinFlux2, d, N)
    Fp = burgersFlux.(U)
    [sum(w * sum(c * at(Fp, d, a - 1 + k, t + l) for (l, c) in s.γ) for (k, w) in s.g) for a in 1:N+1, t in 1:N]
end
faceFlux(U, s::Godunov2, d, N) = [godunov(at(U, d, a - 1, t), at(U, d, a, t)) for a in 1:N+1, t in 1:N]
function faceFlux(U, s::VanLeer2, d, N)
    [begin
        ul, ur = at(U, d, a - 1, t), at(U, d, a, t); Δ = ur - ul; Gg = godunov(ul, ur)
        Δup = (ul + ur) / 2 >= 0 ? ul - at(U, d, a - 2, t) : at(U, d, a + 1, t) - ur
        φ = Δ == 0 ? (Δup == 0 ? 1.0 : 2.0) : φvanLeer(Δup / Δ)
        Gg + φ * (sum(w * burgersFlux(at(U, d, a - 1 + k, t)) for (k, w) in s.gc) - Gg)
     end for a in 1:N+1, t in 1:N]
end

function pad2(u, bc)
    N = size(u, 1); U = zeros(N + 2NG, N + 2NG)
    idx(i) = bc === :periodic ? mod1(i, N) : clamp(i, 1, N)
    for j in 1-NG:N+NG, i in 1-NG:N+NG
        U[NG+i, NG+j] = u[idx(i), idx(j)]
    end
    return U
end

struct Cascade2
    name::String
    levels::Vector{Flux2}
    entropyTol::Float64          # Inf: no entropy check
end
Cascade2(name, levels::Vector; entropyTol=1e-2) = Cascade2(name, Vector{Flux2}(levels), entropyTol)
Plain2(s::Flux2) = Cascade2(s.name, Flux2[s], Inf)

"Γ for the cell levels lev (nothing if every level is a collocation)."
function massMatrix2(lev, s, N, periodic)
    γs = [Dict(massRow(l)) for l in s.levels]
    all(γ -> γ == Dict(0 => 1.0), γs) && return nothing
    reach = maximum(abs(k) for γ in γs for k in keys(γ))
    lin = LinearIndices((N, N)); I_, J_, V_ = Int[], Int[], Float64[]
    for j in 1:N, i in 1:N
        off = 0.0
        for l in -reach:reach, k in -reach:reach
            (k, l) == (0, 0) && continue
            ii, jj = i + k, j + l
            if periodic
                ii, jj = mod1(ii, N), mod1(jj, N)
            elseif !(1 <= ii <= N && 1 <= jj <= N)
                continue
            end
            γ = γs[max(lev[i, j], lev[ii, jj])]
            w = get(γ, k, 0.0) * get(γ, l, 0.0)
            iszero(w) && continue
            push!(I_, lin[i, j]); push!(J_, lin[ii, jj]); push!(V_, w); off += w
        end
        push!(I_, lin[i, j]); push!(J_, lin[i, j]); push!(V_, 1 - off)
    end
    return sparse(I_, J_, V_, N * N, N * N)
end
"Uniform level 1: Γ is fixed, factorised once."
const MASSCACHE = Dict{Any,Any}()
cachedMass(s, N, periodic) = get!(MASSCACHE, (s.levels[1].name, N, periodic)) do
    M = massMatrix2(ones(Int, N, N), s, N, periodic); M === nothing ? nothing : lu(M)
end
"""Mixed levels: Γ changes in every MOOD round. It is symmetric and diagonally dominant
(OPT5 hat: diagonal 0.65, off-diagonal sum 0.38), so Jacobi-preconditioned CG converges
in a few iterations, much faster than a new sparse LU."""
function pcg(A, b; tol=1e-14, maxit=200)
    d = diag(A); x = b ./ d; r = b .- A * x; z = r ./ d; p = copy(z); rz = dot(r, z); nb = norm(b)
    for _ in 1:maxit
        norm(r) <= tol * nb && break
        Ap = A * p; α = rz / dot(p, Ap)
        x .+= α .* p; r .-= α .* Ap; z = r ./ d
        rzn = dot(r, z); p = z .+ (rzn / rz) .* p; rz = rzn
    end
    return x
end

function troubled2(v, U, N)
    smoothDir(i, j, d) = (χ = [d == 1 ? U[NG+i+k+1, NG+j] - 2U[NG+i+k, NG+j] + U[NG+i+k-1, NG+j] :
                                        U[NG+i, NG+j+k+1] - 2U[NG+i, NG+j+k] + U[NG+i, NG+j+k-1] for k in -1:1];
                          (all(>(0), χ) || all(<(0), χ)) && minimum(abs, χ) > maximum(abs, χ) / 2)
    [begin
        m, M = extrema(U[NG+i+a, NG+j+b] for a in -1:1, b in -1:1)
        δ = max(1e-3 * (M - m), 1e-6)
        !isfinite(v[i, j]) || (!(m - δ <= v[i, j] <= M + δ) && !(smoothDir(i, j, 1) && smoothDir(i, j, 2)))
     end for i in 1:N, j in 1:N]
end

"""Entropy production u_i u̇_i + div Ψ. Ψ must be a *pointwise* 4th-order flux: the OPT5 Dirac
weights, whatever the recipe. The hat's weights (normal g, transverse γ) give a Γ-weighted
divergence (≈ Γ ψ_x), only O(h²) consistent with the pointwise u u̇. In a first version that
flagged 27 % of a smooth flow at N = 160."""
function entropyProduction2(U, R, high::LinFlux2, h, N)
    ψ = U .^ 3 ./ 3
    Ψ(d) = [sum(w * at(ψ, d, a - 1 + k, t) for (k, w) in high.g) for a in 1:N+1, t in 1:N]
    Ψx, Ψy = Ψ(1), Ψ(2)
    [U[NG+i, NG+j] * R[i, j] + (Ψx[i+1, j] - Ψx[i, j]) / h + (Ψy[j+1, i] - Ψy[j, i]) / h for i in 1:N, j in 1:N]
end

"One forward-Euler step of the cascade: v and the level of every cell."
function stepEuler(u, dt, s::Cascade2, h, bc)
    N = size(u, 1); U = pad2(u, bc); periodic = bc === :periodic; nL = length(s.levels)
    Fx = [faceFlux(U, l, 1, N) for l in s.levels]; Fy = [faceFlux(U, l, 2, N) for l in s.levels]
    lev = ones(Int, N, N)
    levAt(i, j) = periodic ? lev[mod1(i, N), mod1(j, N)] : lev[clamp(i, 1, N), clamp(j, 1, N)]
    # a face takes the lowest level (highest index) of every cell its stencil uses across it:
    # the two cells, and with the hat the transverse cells t-r..t+r of the γ weights
    r = maximum(abs(k) for l in s.levels if l isa LinFlux2 for (k, _) in l.γ; init=0)
    faceLev(d, a, t) = maximum(d == 1 ? levAt(n, t + q) : levAt(t + q, n) for n in a-1:a, q in -r:r)
    while true
        Gx = nL == 1 ? Fx[1] : [Fx[faceLev(1, a, t)][a, t] for a in 1:N+1, t in 1:N]
        Gy = nL == 1 ? Fy[1] : [Fy[faceLev(2, a, t)][a, t] for a in 1:N+1, t in 1:N]
        R = [-(Gx[i+1, j] - Gx[i, j]) / h - (Gy[j+1, i] - Gy[j, i]) / h for i in 1:N, j in 1:N]
        if all(==(1), lev)
            M = cachedMass(s, N, periodic); M === nothing || (R = reshape(M \ vec(R), N, N))
        else
            M = massMatrix2(lev, s, N, periodic); M === nothing || (R = reshape(pcg(M, vec(R)), N, N))
        end
        v = u .+ dt .* R
        nL == 1 && return v, lev
        bad = troubled2(v, U, N)
        if isfinite(s.entropyTol)
            linear = [s.levels[l] isa LinFlux2 for l in lev]
            E = entropyProduction2(U, R, opt5D, h, N)   # pointwise Ψ (OPT5 Dirac), also for the hat
            for j in 1:N, i in 1:N
                Δ = max(abs(U[NG+i+1, NG+j] - U[NG+i-1, NG+j]), abs(U[NG+i, NG+j+1] - U[NG+i, NG+j-1]))
                linear[i, j] && E[i, j] > max(s.entropyTol * Δ^3 / h, 1e-2) && (bad[i, j] = true)
            end
        end
        move = bad .& (lev .< nL)
        any(move) || return v, lev
        lev[move] .+= 1
    end
end

"Upwind on the non-conservative form u u_x + u u_y, OPT upwind/downwind stencil by the sign of u."
struct NonCons2; name::String; end
function stepEuler(u, dt, s::NonCons2, h, bc)
    N = size(u, 1); U = pad2(u, bc)
    D(d, i, j) = begin
        c = U[NG+i, NG+j]; st = c >= 0 ? R1["upwind"].d : R1["downwind"].d
        sum(Float64(w) * (d == 1 ? U[NG+i+k, NG+j] : U[NG+i, NG+j+k]) for (k, w) in st)
    end
    return [u[i, j] - dt * u[i, j] * (D(1, i, j) + D(2, i, j)) / h for i in 1:N, j in 1:N], ones(Int, N, N)
end

"SSP-RK3; returns u, the level map of the last step, and the mean share of cells below level 1."
function solve2(s, u0, h, T, bc; cfl=0.4, dtOf=nothing)
    u = copy(u0); t = 0.0; lev = ones(Int, size(u0)); shares = Float64[]
    while t < T - 1e-14
        dt = min(dtOf === nothing ? cfl * h / (2maximum(abs, u)) : dtOf(u), T - t)
        u1, l1 = stepEuler(u, dt, s, h, bc)
        v2, l2 = stepEuler(u1, dt, s, h, bc); u2 = 0.75 .* u .+ 0.25 .* v2
        v3, l3 = stepEuler(u2, dt, s, h, bc)
        u = u ./ 3 .+ (2 / 3) .* v3
        lev = max.(l1, l2, l3); push!(shares, count(>(1), lev) / length(lev))
        all(isfinite, u) || error("$(s.name) blew up at t = $t")
        t += dt
    end
    return (u=u, lev=lev, shares=shares)
end

grid2(N) = (h = 1 / N; (h, ((1:N) .- 0.5) .* h))
L1(u, ue, h) = h^2 * sum(abs, u .- ue)

o = R1
godunov2 = Godunov2("Godunov"); vl2 = VanLeer2("van Leer", fw(interfaceWeights(o["OPT3 Dirac"].d)))
opt5D = LinFlux2("OPT5 Dirac", o["OPT5 Dirac"]); opt3D = LinFlux2("OPT3 Dirac", o["OPT3 Dirac"])
opt5H = LinFlux2("OPT5 hat", o["OPT5 hat"]); opt3H = LinFlux2("OPT3 hat", o["OPT3 hat"])
S = Dict(
    "upwind, non-conservative" => NonCons2("upwind, non-conservative"),
    "Godunov" => Plain2(godunov2), "van Leer" => Plain2(vl2),
    "OPT5 Dirac" => Plain2(opt5D), "OPT5 hat" => Plain2(opt5H),
    "cascade Dirac" => Cascade2("cascade Dirac (OPT5 → OPT3 → van Leer → Godunov)", [opt5D, opt3D, vl2, godunov2]),
    "cascade hat" => Cascade2("cascade hat (OPT5 → OPT3 → van Leer → Godunov)", [opt5H, opt3H, vl2, godunov2]),
)
println(length(S), " schemes")

# %% [markdown]
# ## 3. Oblique planar shock and rarefaction (periodic, exact solution)
#
# $u_0 = 2$ where $\mathrm{frac}(x + y) < 0.4$, else $1$. With $s = x + y$ the problem is 1-D,
# $u_t + (u^2)_s = 0$: a shock at $s = 0.4 + 3t$ and a rarefaction $u = s/(2t)$ for
# $2t \le s \le 4t$. The shock crosses the grid obliquely. Shock position at $T = 0.15$
# ($s = 0.85$): the crossing of $u = 1.5$ along the diagonal $i = j$.

# %%
Tp = 0.15; sExact = 0.4 + 3Tp
planar0(x, y) = mod(x + y, 1) < 0.4 ? 2.0 : 1.0
function planarExact(x, y, t)
    s = mod(x + y, 1)
    s < 2t && return 1.0
    s < 4t && return s / (2t)
    s < 0.4 + 3t && return 2.0
    return 1.0
end
"Shock position s along the diagonal: crossing of u = 1.5 with s ∈ (0.7, 1)."
function shockS(u, x)
    N = length(x); pos = Float64[]
    for i in 1:N-1
        s1, s2 = mod(2x[i], 1), mod(2x[i+1], 1)
        (0.7 < s1 < 1 && 0.7 < s2 < 1) || continue
        a, b = u[i, i] - 1.5, u[i+1, i+1] - 1.5
        a * b <= 0 && a != b && push!(pos, s1 + (s2 - s1) * a / (a - b))
    end
    return isempty(pos) ? NaN : sum(pos) / length(pos)
end
planarSet = ["upwind, non-conservative", "Godunov", "van Leer", "OPT5 Dirac", "cascade Dirac", "cascade hat"]
pl = Dict{Tuple{String,Int},Any}()
@printf("%-26s %5s %12s %10s %9s %9s %18s\n", "scheme", "N", "shock s", "L1 error", "max", "min", "share below OPT5")
for name in planarSet, N in (50, 100)
    local h, x, r
    h, x = grid2(N)
    r = solve2(S[name], [planar0(xi, yj) for xi in x, yj in x], h, Tp, :periodic)
    pl[(name, N)] = (u=r.u, s=shockS(r.u, x), e=L1(r.u, [planarExact(xi, yj, Tp) for xi in x, yj in x], h), share=sum(r.shares) / length(r.shares))
    @printf("%-26s %5d %12.5f %10.2e %9.4f %9.4f %17.1f%%\n", name, N, pl[(name, N)].s, pl[(name, N)].e, maximum(r.u), minimum(r.u), 100pl[(name, N)].share)
end

# %%
println("exact shock position s = $sExact")
Δs(n, N) = abs(pl[(n, N)].s - sExact)
check("non-conservative upwind: shock at the wrong position (|Δs| > 0.015 and > 5× Godunov's at N = 50 and 100)",
    all(Δs("upwind, non-conservative", N) > max(0.015, 5Δs("Godunov", N)) for N in (50, 100)))
for name in ("Godunov", "van Leer", "cascade Dirac", "cascade hat")
    check("$name: shock within 2h of the exact position at N = 100, no new extrema (± 10⁻³), L1 error decreasing",
        abs(pl[(name, 100)].s - sExact) < 2 * 2 / 100 && maximum(pl[(name, 100)].u) <= 2 + 1e-3 && minimum(pl[(name, 100)].u) >= 1 - 1e-3 &&
        pl[(name, 100)].e < pl[(name, 50)].e)
end
check("unlimited OPT5 Dirac: oscillates at the oblique shock (new extrema > 0.05)",
    maximum(pl[("OPT5 Dirac", 100)].u) > 2.05 || minimum(pl[("OPT5 Dirac", 100)].u) < 0.95)
check("cascades more accurate than Godunov (L1 at N = 100 at least 1.5× smaller)",
    1.5 * pl[("cascade Dirac", 100)].e < pl[("Godunov", 100)].e && 1.5 * pl[("cascade hat", 100)].e < pl[("Godunov", 100)].e)
check("finding — share of cells below OPT5 falls with N, but slowly (N = 50 → 100: factor < 2)",
    all(pl[(c, 100)].share < pl[(c, 50)].share < 2 * pl[(c, 100)].share for c in ("cascade Dirac", "cascade hat")))

# %% [markdown]
# **Where the cascade lowers the order in 2-D.** About a third of the cells are below OPT5
# at N = 100, against about 5 % in the 1-D tests, and the share falls only like about
# $N^{-1/2}$. In a separate test with the 3 × 3 range: 0.58, 0.37, 0.27 for N = 50, 100, 200;
# with the 5 × 5 range: 0.56, 0.38, 0.29. Two contributions:
# * **The shock and its tail.** About 5 cells on each side, where the plateau approaches the
#   shock geometrically, so OPT5's dispersive undershoot stays large compared with the shrinking
#   local range.
# * **The kinks at the fan edges.** Wherever the order has been lowered, a kink is smeared over a
#   width growing like $\sqrt{t/h}$ cells. OPT5 overshoots slightly across it, so the region stays
#   flagged. Hence the $N^{-1/2}$ trend.
#
# The diagonal geometry adds a factor ≈ 2: along $s = x + y$ the fan is twice as wide and the smeared
# shock covers twice as many cells. The x-aligned version of the same band had 17 % at N = 100.
# The solution is not affected (no overshoot above 10⁻³, L1 error halving with N), but the cost
# is: the flags advance about one cell per MOOD round, so the cascade needs many rounds per stage
# on fine grids. The cascades are therefore run at N ≤ 100 here.

# %%
C1, C2, C3, C4 = colorant"#257de0", colorant"#f47230", colorant"#00b894", colorant"#f2a600"
INK = colorant"#3d3d3d"; NEUTRAL = colorant"#e8e8e8"
fig = Figure(size=(900, 360))
ax = Axis(fig[1, 1], xlabel="s = x + y (along the diagonal x = y)", ylabel="u", title="oblique shock, N = 100, T = 0.15",
    xgridvisible=false, ygridvisible=false, limits=((0.1, 1.0), (0.85, 2.25)))
h, x = grid2(100); sd = 2 .* x; sel = 0.1 .< sd .< 1.0; sf = range(0.1, 1.0, length=1801)
lines!(ax, sf, [planarExact(v / 2, v / 2, Tp) for v in sf], color=INK, linewidth=2, label="exact")
for (name, c, m) in (("upwind, non-conservative", C1, :circle), ("Godunov", C2, :rect), ("cascade Dirac", C3, :utriangle), ("OPT5 Dirac", C4, :diamond))
    scatterlines!(ax, sd[sel], [pl[(name, 100)].u[i, i] for i in findall(sel)], color=c, linewidth=2, markersize=7, marker=m,
        label=name == "cascade Dirac" ? "cascade (Dirac)" : name == "OPT5 Dirac" ? "OPT5 Dirac (no limiting)" : name)
end
Legend(fig[1, 2], ax, framevisible=false)
fig

# %% [markdown]
# ## 4. Smooth 2-D wave: convergence
#
# $u_0 = \tfrac14 + \sin 2\pi x\,\sin 2\pi y$ (periodic). The exact solution is
# $u = u_0(x - ut,\ y - ut)$, solved by Newton; it breaks at
# $t_b = 1/\max(-(\partial_x + \partial_y) u_0) = 1/(2\pi)$. $T = 0.08$, with
# $\Delta t = 0.1\,h\,(20h)^{1/3}/\max|u|$, so the SSP-RK3 time error stays below the
# 4th-order space error.

# %%
u0s(x, y) = 0.25 + sinpi(2x) * sinpi(2y)
divu0(x, y) = 2π * (cospi(2x) * sinpi(2y) + sinpi(2x) * cospi(2y))
function smoothExact2(x, y, t)
    u = u0s(x, y)
    for _ in 1:80
        g = u - u0s(x - u * t, y - u * t); u -= g / (1 + t * divu0(x - u * t, y - u * t)); abs(g) < 1e-15 && break
    end
    return u
end
Ts = 0.08; Ns2 = [20, 40, 80, 160]
smoothSet = ["Godunov", "van Leer", "OPT5 Dirac", "OPT5 hat", "cascade Dirac", "cascade hat"]
e2 = Dict{String,Vector{Float64}}(); fl2 = Dict{String,Vector{Float64}}()
for name in smoothSet
    out = map(Ns2) do N
        local h, x, r
        h, x = grid2(N)
        r = solve2(S[name], [u0s(xi, yj) for xi in x, yj in x], h, Ts, :periodic; dtOf=u -> 0.1h * (20h)^(1 / 3) / maximum(abs, u))
        (L1(r.u, [smoothExact2(xi, yj, Ts) for xi in x, yj in x], h), maximum(r.shares))
    end
    e2[name] = first.(out); fl2[name] = last.(out)
end
order(e) = log2.(e[1:end-1] ./ e[2:end])
@printf("%-14s %s   %s   %s\n", "scheme", join((lpad("N=$N", 9) for N in Ns2)), "orders", "max share of cells below OPT5")
for name in smoothSet
    @printf("%-14s %s   %s   %s\n", name, join((@sprintf("%9.2e", v) for v in e2[name])),
        join((@sprintf("%5.2f", v) for v in order(e2[name])), " "), join((@sprintf("%.3f", v) for v in fl2[name]), " "))
end

# %%
for (name, p) in (("Godunov", 1), ("van Leer", 2), ("OPT5 Dirac", 4), ("OPT5 hat", 4))
    check("$name: order $p", abs(order(e2[name])[end] - p) < (p == 2 ? 0.25 : 0.15))
end
for (c, plain) in (("cascade Dirac", "OPT5 Dirac"), ("cascade hat", "OPT5 hat"))
    check("$c: no cell flagged at N = 160, so the error is the unlimited $plain error (order 4)",
        fl2[c][end] == 0 && abs(e2[c][end] - e2[plain][end]) <= 1e-6 * e2[plain][end])
end
check("OPT5 hat error < OPT5 Dirac error / 1.5 at N = 160", e2["OPT5 hat"][end] < e2["OPT5 Dirac"][end] / 1.5)

# %% [markdown]
# ## 5. Four-quadrant Riemann problem with sign changes
#
# $u_0 = -0.2,\ -1$ (top left, top right) and $0.5,\ 0.8$ (bottom left, bottom right) about
# $(0.5, 0.5)$; outflow boundaries; $T = 0.5$. The solution has shocks, transonic
# rarefactions and their interaction. The exact solution satisfies
# $-1 \le u \le 0.8$. Reference: van Leer on a 4× finer grid (N = 256), averaged onto the
# N = 64 grid. None of the initial jumps is a transonic rarefaction (each is a shock, or a
# rarefaction on one side of $u = 0$). So the entropy check is not needed here; a run without it
# shows what it costs.

# %%
quad0(x, y) = y > 0.5 ? (x < 0.5 ? -0.2 : -1.0) : (x < 0.5 ? 0.5 : 0.8)
Tq = 0.5; Nq = 64
h4, x4 = grid2(4Nq)
tref = @elapsed uref = solve2(S["van Leer"], [quad0(xi, yj) for xi in x4, yj in x4], h4, Tq, :outflow).u
urefc = [sum(uref[4(i-1)+1:4i, 4(j-1)+1:4j]) / 16 for i in 1:Nq, j in 1:Nq]
@printf("reference (van Leer, N = %d): %.0f s\n", 4Nq, tref)
hq, xq = grid2(Nq); u0q = [quad0(xi, yj) for xi in xq, yj in xq]
quadSet = ["Godunov", "van Leer", "OPT5 Dirac", "cascade Dirac", "cascade hat"]
qd = Dict{String,Any}()
noEntropy = Cascade2("cascade Dirac, no entropy check", [opt5D, opt3D, vl2, godunov2]; entropyTol=Inf)
@printf("%-34s %10s %9s %9s %8s %22s\n", "scheme", "L1 vs ref", "max", "min", "time", "share below OPT5 (mean)")
for s in (S["Godunov"], S["van Leer"], S["OPT5 Dirac"], S["cascade Dirac"], S["cascade hat"], noEntropy)
    t = @elapsed r = try
        solve2(s, u0q, hq, Tq, :outflow)
    catch err
        println(rpad(s.name, 34), " ", sprint(showerror, err)); nothing
    end
    r === nothing && (qd[s.name] = nothing; continue)
    qd[s.name] = r
    @printf("%-34s %10.2e %9.4f %9.4f %7.1fs %21.1f%%\n", s.name, L1(r.u, urefc, hq), maximum(r.u), minimum(r.u), t,
        100 * sum(r.shares) / length(r.shares))
end

# %%
inRange(u) = maximum(u) <= 0.8 + 1e-3 && minimum(u) >= -1 - 1e-3
for n in ("Godunov", "van Leer", S["cascade Dirac"].name, S["cascade hat"].name)
    check("$n: maximum principle (−1 ≤ u ≤ 0.8)", inRange(qd[n].u))
end
check("unlimited OPT5 Dirac: violates the maximum principle (or blows up)", qd["OPT5 Dirac"] === nothing || !inRange(qd["OPT5 Dirac"].u))
eq(n) = L1(qd[n].u, urefc, hq)
check("cascades closer to the reference than Godunov (L1)", eq(S["cascade Dirac"].name) < eq("Godunov") && eq(S["cascade hat"].name) < eq("Godunov"))
check("finding — here the entropy check is not needed: without it the cascade stays in −1 ≤ u ≤ 0.8 and is closer to the reference",
    inRange(qd[noEntropy.name].u) && eq(noEntropy.name) < eq(S["cascade Dirac"].name))

# %%
div = cgrad([colorant"#b8501e", colorant"#f47230", NEUTRAL, colorant"#257de0", colorant"#0f4a96"])
fig = Figure(size=(1100, 720))
panels = [("reference (van Leer, N = 256)", urefc), ("Godunov", qd["Godunov"].u), ("cascade (Dirac)", qd[S["cascade Dirac"].name].u),
          ("cascade, no entropy check", qd[noEntropy.name].u), ("cascade (hat)", qd[S["cascade hat"].name].u)]
for (p, (ttl, u)) in enumerate(panels)
    ax = Axis(fig[(p - 1) ÷ 3 + 1, (p - 1) % 3 + 1], title=ttl, aspect=DataAspect(), xlabel="x", ylabel="y")
    heatmap!(ax, xq, xq, u, colormap=div, colorrange=(-1, 1))
    contour!(ax, xq, xq, u, levels=-0.85:0.2:0.75, color=(INK, 0.5), linewidth=0.6)
end
Colorbar(fig[1:2, 4], colormap=div, colorrange=(-1, 1), label="u")
ax = Axis(fig[2, 3], title="levels of the cascade (Dirac), last step", aspect=DataAspect(), xlabel="x", ylabel="y")
heatmap!(ax, xq, xq, qd[S["cascade Dirac"].name].lev, colormap=cgrad([NEUTRAL, C2, C3, C1], 4, categorical=true), colorrange=(0.5, 4.5))
Legend(fig[3, 1:3], [PolyElement(color=c) for c in (NEUTRAL, C2, C3, C1)], ["OPT5", "OPT3", "van Leer", "Godunov"],
    orientation=:horizontal, framevisible=false)
fig

# %% [markdown]
# ## 6. A smooth 2-D wave that breaks
#
# The wave of §4 at $T = 0.35$, past $t_b \approx 0.16$, with N = 64. The reference is van Leer
# at N = 256. The cascade keeps OPT5 in the smooth regions and lowers the order only
# along the shocks.

# %%
Tb = 0.35; Nb = 64
hb, xb = grid2(Nb); h4, x4 = grid2(4Nb)
ubref = solve2(S["van Leer"], [u0s(xi, yj) for xi in x4, yj in x4], h4, Tb, :periodic).u
ubrefc = [sum(ubref[4(i-1)+1:4i, 4(j-1)+1:4j]) / 16 for i in 1:Nb, j in 1:Nb]
rbD = solve2(S["cascade Dirac"], [u0s(xi, yj) for xi in xb, yj in xb], hb, Tb, :periodic)
rbO = try
    solve2(S["OPT5 Dirac"], [u0s(xi, yj) for xi in xb, yj in xb], hb, Tb, :periodic)
catch err
    println(sprint(showerror, err)); nothing
end
@printf("cascade: u in [%.4f, %.4f] (reference [%.4f, %.4f]), L1 vs reference %.2e; cells below OPT5 at the last step: %.1f %%\n",
    extrema(rbD.u)..., extrema(ubrefc)..., L1(rbD.u, ubrefc, hb), 100 * count(>(1), rbD.lev) / Nb^2)
check("cascade after breaking: within the reference range ± 10⁻²",
    minimum(rbD.u) >= minimum(ubrefc) - 1e-2 && maximum(rbD.u) <= maximum(ubrefc) + 1e-2)
check("unlimited OPT5 after breaking: oscillates or blows up",
    rbO === nothing || maximum(rbO.u) > maximum(ubrefc) + 0.05 || minimum(rbO.u) < minimum(ubrefc) - 0.05)

# %%
fig = Figure(size=(1100, 380))
seqc = cgrad([colorant"#cce3fd", colorant"#519ced", colorant"#1757ac", colorant"#0e3d7e"])
ax1 = Axis(fig[1, 1], title="cascade (Dirac), T = 0.35, N = 64", aspect=DataAspect(), xlabel="x", ylabel="y")
hm = heatmap!(ax1, xb, xb, rbD.u, colormap=seqc)
Colorbar(fig[1, 2], hm, label="u")
ax2 = Axis(fig[1, 3], title="levels, last step", aspect=DataAspect(), xlabel="x", ylabel="y")
heatmap!(ax2, xb, xb, rbD.lev, colormap=cgrad([NEUTRAL, C2, C3, C1], 4, categorical=true), colorrange=(0.5, 4.5))
Legend(fig[2, 3], [PolyElement(color=c) for c in (NEUTRAL, C2, C3, C1)], ["OPT5", "OPT3", "van Leer", "Godunov"],
    orientation=:horizontal, framevisible=false)
ax3 = Axis(fig[1, 4], title="cut along y = x", xlabel="x", ylabel="u", xgridvisible=false, ygridvisible=false)
lines!(ax3, x4, [ubref[i, i] for i in eachindex(x4)], color=INK, linewidth=2, label="reference (N = 256)")
rbO === nothing || lines!(ax3, xb, [rbO.u[i, i] for i in eachindex(xb)], color=C1, linewidth=1.5, label="OPT5 Dirac (no limiting)")
scatterlines!(ax3, xb, [rbD.u[i, i] for i in eachindex(xb)], color=C3, linewidth=2, markersize=5, marker=:utriangle, label="cascade (Dirac)")
Legend(fig[2, 4], ax3, framevisible=false, labelsize=10)
fig

# %% [markdown]
# ## Summary
#
# * GiacOPT's 2-D recipes for $\partial_x F + \partial_y H$ are exact tensor products of the 1-D
#   ones ($d\otimes\gamma$, $\gamma\otimes d$, $\Gamma = \gamma\otimes\gamma$). The 2-D OPT scheme on nodal
#   fluxes is therefore conservative, with interface fluxes weighted by $\gamma$ across the face.
# * The findings of notebook 6 carry over to 2-D. Upwind on the non-conservative form puts
#   an oblique shock at the wrong place. Conservative schemes put it at the right place.
#   Unlimited OPT5 oscillates. The MOOD cascade OPT5 → OPT3 → van Leer → Godunov captures
#   shocks and rarefactions without oscillation (on the four-quadrant problem the entropy check
#   is not needed and only costs accuracy), and is OPT5 (4th order) in smooth flow, with the hat more accurate
#   than the Dirac.
# * In 2-D the cascade puts far more cells below OPT5 than in 1-D (about a third at N = 100 on the
#   oblique test): the shock tails and the smeared kinks of the rarefaction fan. The share falls
#   like about $N^{-1/2}$, so the extra MOOD rounds make fine grids expensive. Open: a detector
#   that tolerates smeared kinks, for example by comparing with the fallback solution instead of the
#   local range.
# * The hat recipe's mass matrix is no longer tridiagonal or pentadiagonal but a 2-D band
#   ($\gamma\otimes\gamma$, 9 or 25 points). With the cascade it changes whenever a cell changes
#   level. A new sparse LU each time made the hat runs about 100× slower than the Dirac ones;
#   Jacobi-preconditioned CG (Γ is symmetric and diagonally dominant) solves it in a few
#   iterations instead; the hat cascade is still ≈ 20× slower than the Dirac one on the
#   four-quadrant problem (47 s vs 2 s), since more cells are flagged and each MOOD round solves.

# %%
summary()
