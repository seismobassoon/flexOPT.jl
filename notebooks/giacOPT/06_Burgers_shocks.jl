# %% [markdown]
# # giacOPT 6 — Burgers' equation: can OPT stencils capture shocks?
#
# $$\partial_t u + \partial_x F(u) = 0,\qquad F(u) = u^2/2 .$$
#
# **Short answer: the OPT stencils supply the building blocks, but on their own they
# cannot capture a shock.**
# * The recipe is *linear* (eq. 57–58), and by Godunov's theorem a linear scheme that does
#   not create new extrema is at most first order. The high-order OPT stencils (central,
#   hat test function) therefore ring at a shock, like any linear high-order scheme.
# * Applied to the **nodal fluxes** $F_j = u_j^2/2$, every consistent OPT derivative stencil
#   is **conservative**. Its coefficients sum to zero, so it telescopes into an interface flux
#   $G_{i+1/2}$. By the Lax–Wendroff theorem a converging conservative scheme then has the
#   correct shock speed.
# * Placing the test function on the **downwind node** (`nu`) gives the one-sided (upwind)
#   stencils.
# * Van Leer's flux limiter is a *nonlinear* blend of two OPT stencils, the upwind
#   stencil (φ = 0) and the central one (φ = 1). That blend is what makes it shock-capturing.
#
# Contents:
# 1. Giac derives the stencils (upwind, 2nd-order upwind, central Dirac = FD,
#    hat = OPT3/OPT5 with a mass matrix), and checks the conservative (telescoping) form exactly.
# 2. Riemann problem: upwind on the **non-conservative** form converges to the wrong shock
#    position; upwind on the **conservative** form gets the speed right but smears the shock;
#    **van Leer** gets the speed right and keeps the shock sharp.
# 3. The linear high-order OPT schemes on the same problem: they oscillate.
# 4. A smooth solution (before the wave breaks): orders 1, 2, 2, 4, and the OPT hat recipes
#    beat the FD stencils of the same order.
# 5. Limiting the 4th-order OPT flux with van Leer's φ: the result is 2nd order and not
#    oscillation-free. Keeping OPT accuracy away from shocks needs another kind of limiter.
# 6. That limiter, OPT5 + a-posteriori MOOD: order reduced only at the shock.
# 7. Sign changes: Godunov flux; MOOD with an entropy check to open transonic rarefactions.
# 8. A MOOD cascade OPT5 → OPT3 → Godunov, and why a limited level (van Leer) belongs
#    before Godunov.
#
# Sections 1–7 have $u > 0$ everywhere, so "upwind" means "from the left". Section 8 lets $u$
# change sign: Godunov flux, transonic rarefaction and shock, and an entropy check in MOOD.

# %%
include("nbsetup.jl")

# %% [markdown]
# ## 1. Stencils derived by GiacOPT
#
# The PDE given to the engine is $\partial_x F = f$, with $f = -\partial_t u$ as the
# "source". The recipe row then reads
# $\sum_k A_k F_{i+k} = h\sum_k \Gamma_k f_{i+k}$, i.e. $\Gamma\,\dot u = -A F / h$, with
# $\Gamma$ = identity for the Dirac test function (collocation) and a mass matrix for the hat.

# %%
dxF = FluxPDE(coords=["x"], fields=["F"], materials=Pair{String,Vector{String}}[],
    flux=[["0"]], rem=["diff(F(x),x)"], sources=["f"], force=["f(x)"])

recipes = [  # name, points, test function, ν (test-function node)
    ("upwind (Dirac, ν = right node)", 2, dirac(), 2),
    ("2nd-order upwind (Dirac, 3 pts)", 3, dirac(), 3),
    ("central OPT3-Dirac = FD2", 3, dirac(), 2),
    ("central OPT5-Dirac = FD4", 5, dirac(), 3),
    ("OPT3 (hat)", 3, hat(1), 2),
    ("OPT5 (hat)", 5, hat(1), 3),
]
toQ(d) = Dict(k => parseq(v) for (k, v) in d)
stencils = Dict{String,NamedTuple}()
for (name, P, W, ν) in recipes
    r = buildRecipe(dxF, RecipeOptions(points=[P], testFunctions=[W], nu=[ν]))
    stencils[name] = (d=toQ(rowDict(r)), γ=toQ(rowDict(r, which=:Γ)))
    showStencil(r, title="$name — A:"); showStencil(r, which=:Γ, title="   Γ:")
end

# %%
st(n) = stencils[n]
check("upwind: A = (-1, 1) on (i-1, i), Γ = δ", st(recipes[1][1]).d == Dict(-1 => -1, 0 => 1) && st(recipes[1][1]).γ == Dict(0 => 1))
check("2nd-order upwind: A = (1/2, -2, 3/2)", st(recipes[2][1]).d == Dict(-2 => 1 // 2, -1 => -2, 0 => 3 // 2))
check("central Dirac 3 / 5 points = FD2 / FD4", st(recipes[3][1]).d == Dict(-1 => -1 // 2, 1 => 1 // 2) &&
    st(recipes[4][1]).d == Dict(-2 => 1 // 12, -1 => -2 // 3, 1 => 2 // 3, 2 => -1 // 12))
check("OPT3 hat: A = FD2, Γ = (1/12, 5/6, 1/12) (not the P1 Galerkin mass (1/6, 2/3, 1/6))",
    st(recipes[5][1]).d == st(recipes[3][1]).d && st(recipes[5][1]).γ == Dict(-1 => 1 // 12, 0 => 5 // 6, 1 => 1 // 12))

# %% [markdown]
# ### Conservative form
#
# $(DF)_i = \sum_k d_k F_{i+k} = G_{i+1/2} - G_{i-1/2}$ with
# $G_{i+1/2} = \sum_k g_k F_{i+k}$ requires $d_k = g_k - g_{k+1}$, i.e.
# $g_k = \sum_{m \ge k} d_m$. The support of $g$ is finite iff $\sum_k d_k = 0$, which holds
# for every consistent stencil (it differentiates constants to zero). The mass matrices
# have unit row sums, so $h\sum_i(\Gamma u)_i$ is conserved up to boundary fluxes.

# %%
interfaceWeights(d) = (a = minimum(keys(d)); b = maximum(keys(d));
    Dict(k => sum(get(d, m, 0 // 1) for m in k:b) for k in a+1:b))
for (name, _, _, _) in recipes
    d = st(name).d; g = interfaceWeights(d)
    telescopes = all(get(g, k, 0) - get(g, k + 1, 0) == get(d, k, 0) for k in minimum(keys(d))-1:maximum(keys(d))+1)
    println(rpad(name, 34), "G_{i+1/2} = ", join(("$(qstr(v))·F_{i$(k == 0 ? "" : k > 0 ? "+$k" : "$k")}" for (k, v) in sort(collect(g)) if v != 0), " + "))
    check("$name: Σd = 0 and the stencil telescopes; Σγ = 1", sum(values(d)) == 0 && telescopes && sum(values(st(name).γ)) == 1)
end

# %% [markdown]
# ## 2. Solvers
#
# Nodes at $x_i = (i - \tfrac12)h$ on $[0, 1]$, 3 ghost nodes per side (periodic, or held at
# the left/right states), SSP-RK3 in time (classical RK4 for the convergence test).
# * **upwind, non-conservative**: $\dot u_i = -u_i\,(Du)_i/h$, with $D$ the OPT upwind stencil;
# * **linear conservative**: $\Gamma\dot u = -(G_{i+1/2} - G_{i-1/2})/h$, with the interface
#   weights of §1 (upwind, 2nd-order upwind, central, OPT hat);
# * **van Leer** (flux limiter, Sweby form):
#   $G = G^{\rm up} + \varphi(r)\,(G^{\rm c} - G^{\rm up})$, with
#   $\varphi(r) = (r + |r|)/(1 + |r|)$, $r = (u_i - u_{i-1})/(u_{i+1} - u_i)$, and $G^{\rm up}$,
#   $G^{\rm c}$ the interface fluxes of the OPT upwind and central stencils.

# %%
const NG = 3
burgersFlux(u) = u^2 / 2
fw(d) = [k => Float64(v) for (k, v) in d if v != 0]

abstract type Scheme end
struct NonConservative <: Scheme; name::String; d::Vector{Pair{Int,Float64}}; end
struct LinearFlux <: Scheme; name::String; g::Vector{Pair{Int,Float64}}; γ::Vector{Pair{Int,Float64}}; end
struct Limited <: Scheme; name::String; up::Vector{Pair{Int,Float64}}; high::Vector{Pair{Int,Float64}}; end
LinearFlux(name, s::NamedTuple) = LinearFlux(name, fw(interfaceWeights(s.d)), fw(s.γ))

function pad(u, bc)
    N = length(u); U = zeros(N + 2NG); U[NG+1:NG+N] .= u
    if bc === :periodic
        U[1:NG] .= u[N-NG+1:N]; U[NG+N+1:end] .= u[1:NG]
    else
        U[1:NG] .= bc[1]; U[NG+N+1:end] .= bc[2]
    end
    return U
end

G(U, g, j) = sum(w * burgersFlux(U[NG+j+k]) for (k, w) in g)
φvanLeer(r) = (r + abs(r)) / (1 + abs(r))
interfaceFluxes(U, s::LinearFlux, N) = [G(U, s.g, j) for j in 0:N]
function interfaceFluxes(U, s::Limited, N)
    minimum(U) > 0 || error("$(s.name): upwind from the left assumes u > 0")
    map(0:N) do j
        a = U[NG+j] - U[NG+j-1]; b = U[NG+j+1] - U[NG+j]
        φ = b == 0 ? (a == 0 ? 1.0 : 2.0) : φvanLeer(a / b)
        Gu = G(U, s.up, j)
        Gu + φ * (G(U, s.high, j) - Gu)
    end
end

function rhs(u, s::NonConservative, h, bc, M)
    U = pad(u, bc)
    return [-U[NG+i] * sum(w * U[NG+i+k] for (k, w) in s.d) / h for i in eachindex(u)]
end
function rhs(u, s, h, bc, M)
    N = length(u); Gs = interfaceFluxes(pad(u, bc), s, N)
    R = -(Gs[2:N+1] .- Gs[1:N]) ./ h
    return M === nothing ? R : M \ R
end

"Mass matrix Γ on the N nodes (ghost nodes have du/dt = 0); nothing for collocation."
function massMatrix(s, N, periodic)
    (s isa LinearFlux && s.γ != [0 => 1.0]) || return nothing
    M = zeros(N, N)
    for i in 1:N, (k, v) in s.γ
        j = periodic ? mod1(i + k, N) : i + k
        1 <= j <= N && (M[i, j] += v)
    end
    return lu(M)
end

function solve(s, u0, h, T, bc; cfl=0.4, method=:ssprk3)
    u = copy(u0); t = 0.0
    M = massMatrix(s, length(u0), bc === :periodic)
    L(v) = rhs(v, s, h, bc, M)
    while t < T - 1e-14
        dt = min(cfl * h / maximum(abs, u), T - t)
        if method === :ssprk3
            u1 = u .+ dt .* L(u)
            u2 = 0.75 .* u .+ 0.25 .* (u1 .+ dt .* L(u1))
            u = u ./ 3 .+ (2 / 3) .* (u2 .+ dt .* L(u2))
        else
            k1 = L(u); k2 = L(u .+ dt / 2 .* k1); k3 = L(u .+ dt / 2 .* k2); k4 = L(u .+ dt .* k3)
            u = u .+ dt / 6 .* (k1 .+ 2k2 .+ 2k3 .+ k4)
        end
        t += dt
        all(isfinite, u) || error("$(s.name) blew up at t = $t")
    end
    return u
end

up = st(recipes[1][1]); central = st(recipes[3][1])
schemes = Dict(
    "upwind, non-conservative" => NonConservative("upwind, non-conservative", fw(up.d)),
    "upwind, conservative" => LinearFlux("upwind, conservative", up),
    "van Leer" => Limited("van Leer", fw(interfaceWeights(up.d)), fw(interfaceWeights(central.d))),
    "2nd-order upwind" => LinearFlux("2nd-order upwind", st(recipes[2][1])),
    "central FD2 (OPT3 Dirac)" => LinearFlux("central FD2 (OPT3 Dirac)", st(recipes[3][1])),
    "central FD4 (OPT5 Dirac)" => LinearFlux("central FD4 (OPT5 Dirac)", st(recipes[4][1])),
    "OPT3 hat" => LinearFlux("OPT3 hat", st(recipes[5][1])),
    "OPT5 hat" => LinearFlux("OPT5 hat", st(recipes[6][1])),
)
println(length(schemes), " schemes ready")

# %% [markdown]
# ## 3. Riemann problem: the three classical schemes
#
# $u_L = 2$ for $x < 0.25$, $u_R = 1$ after: a shock moving at
# $s = (F(u_L) - F(u_R))/(u_L - u_R) = (u_L + u_R)/2 = 1.5$, at $x = 0.7$ at $T = 0.3$.
#
# Shock position from the mass: while the boundaries see the constant states, the mass
# changes by exactly $(F(u_L) - F(u_R))\,T$ in a conservative scheme. With
# $\int u = u_L x_s + u_R (1 - x_s)$ this gives
# $x_s = x_0 + \Delta\!\int u\,/\,(u_L - u_R)$, which equals the exact position up to round-off.
# A non-conservative scheme has no such identity. Shock width = number of nodes with
# $0.05 < (u - u_R)/(u_L - u_R) < 0.95$.

# %%
uL, uR, x0, T = 2.0, 1.0, 0.25, 0.3
xsExact = x0 + (uL + uR) / 2 * T
grid(N) = (h = 1 / N; (h, ((1:N) .- 0.5) .* h))
riemann0(x) = [xi < x0 ? uL : uR for xi in x]
massShock(u, u0, h) = x0 + h * (sum(u) - sum(u0)) / (uL - uR)
width(u) = count(v -> 0.05 < (v - uR) / (uL - uR) < 0.95, u)
TV(u) = sum(abs, diff(u))

classic = ["upwind, non-conservative", "upwind, conservative", "van Leer"]
res = Dict{Tuple{String,Int},Vector{Float64}}()
@printf("%-26s %6s %14s %8s %8s %8s %8s\n", "scheme", "N", "x_s (mass)", "width", "TV", "max", "min")
for name in classic, N in (200, 400, 800, 1600)
    local h, x, u0, u
    h, x = grid(N); u0 = riemann0(x)
    res[(name, N)] = u = solve(schemes[name], u0, h, T, (uL, uR))
    @printf("%-26s %6d %14.10f %8d %8.4f %8.4f %8.4f\n", name, N, massShock(u, u0, h), width(u), TV(u), maximum(u), minimum(u))
end
println("exact x_s = $xsExact")

# %%
xsOf(name, N) = (g = grid(N); massShock(res[(name, N)], riemann0(g[2]), g[1]))
for name in classic[2:3]
    check("$name: shock at the exact position (mass) for every N, to 1e-12",
        all(abs(xsOf(name, N) - xsExact) < 1e-12 for N in (200, 400, 800, 1600)))
    check("$name: no new extrema, TV = TV(u₀) = 1",
        all(abs(TV(res[(name, N)]) - 1) < 1e-12 && uR - 1e-12 <= minimum(res[(name, N)]) && maximum(res[(name, N)]) <= uL + 1e-12 for N in (200, 1600)))
end
nc = [xsOf(classic[1], N) for N in (200, 400, 800, 1600)]
check("non-conservative upwind: wrong shock position that does not converge to 0.7 (error > 0.015, shrinking steps)",
    all(abs.(nc .- xsExact) .> 0.015) && issorted(abs.(diff(nc)), rev=true))
@printf("non-conservative upwind: x_s → %.4f, speed ≈ %.3f instead of 1.5\n", nc[end], (nc[end] - x0) / T)
check("van Leer: shock 3× sharper than conservative upwind (N = 400)",
    3 * width(res[("van Leer", 400)]) <= width(res[("upwind, conservative", 400)]))

# %%
# colours: categorical slots 1-3 of the dataviz reference palette; exact solution in neutral ink
C1, C2, C3, C4 = colorant"#257de0", colorant"#f47230", colorant"#00b894", colorant"#f2a600"
INK = colorant"#3d3d3d"
exactRiemann(x) = x < xsExact ? uL : uR

fig = Figure(size=(820, 340))
ax = Axis(fig[1, 1], xlabel="x", ylabel="u", title="Burgers Riemann problem, N = 200, T = 0.3 (exact shock at x = 0.7)",
    xgridvisible=false, ygridvisible=false, limits=((0.55, 0.85), (0.9, 2.1)))
h, x = grid(200); xf = range(0.55, 0.85, length=2001)
lines!(ax, xf, exactRiemann.(xf), color=INK, linewidth=2, label="exact")
for (name, c, m) in zip(classic, (C1, C2, C3), (:circle, :rect, :utriangle))
    scatterlines!(ax, x, res[(name, 200)], color=c, linewidth=2, markersize=8, marker=m, label=name)
end
Legend(fig[1, 2], ax, framevisible=false)
fig

# %% [markdown]
# ## 4. The linear high-order OPT schemes at a shock
#
# Same problem, same time stepping. They are conservative (§1), but linear and of order > 1,
# so by Godunov's theorem they create new extrema. The total variation grows with $N$
# instead of staying at 1: the scheme does not converge to a bounded-variation solution,
# and the Lax–Wendroff theorem gives nothing.

# %%
highOrder = ["2nd-order upwind", "central FD2 (OPT3 Dirac)", "central FD4 (OPT5 Dirac)", "OPT3 hat", "OPT5 hat"]
@printf("%-26s %6s %8s %8s %8s\n", "scheme", "N", "TV", "max", "min")
for name in highOrder, N in (200, 800)
    local h, x, u
    h, x = grid(N)
    res[(name, N)] = u = solve(schemes[name], riemann0(x), h, T, (uL, uR))
    @printf("%-26s %6d %8.3f %8.4f %8.4f\n", name, N, TV(u), maximum(u), minimum(u))
end
for name in highOrder
    u = res[(name, 800)]
    check("$name: new extrema at the shock (overshoot or undershoot > 0.02)", maximum(u) > uL + 0.02 || minimum(u) < uR - 0.02)
end
check("centred schemes (FD2, FD4, OPT hat): TV grows with N (no convergence)",
    all(TV(res[(n, 800)]) > TV(res[(n, 200)]) > 10 for n in highOrder[2:end]))

# %%
fig = Figure(size=(820, 520))
for (p, name) in enumerate(highOrder[2:end])
    local ax, h, x
    ax = Axis(fig[(p - 1) ÷ 2 + 1, (p - 1) % 2 + 1], title=name, xlabel="x", ylabel="u",
        xgridvisible=false, ygridvisible=false, limits=((0.0, 1.0), (0.8, 2.8)))
    h, x = grid(200)
    lines!(ax, xf, exactRiemann.(xf), color=INK, linewidth=2)
    lines!(ax, [0.0, 0.55], [uL, uL], color=INK, linewidth=2)
    lines!(ax, [0.85, 1.0], [uR, uR], color=INK, linewidth=2)
    lines!(ax, x, res[(name, 200)], color=C1, linewidth=2)
end
Label(fig[0, :], "Linear high-order OPT schemes, N = 200, T = 0.3 (blue), exact (dark grey)")
fig

# %% [markdown]
# ## 5. Smooth solution: where OPT pays off
#
# $u_0 = 1 + \tfrac12\sin 2\pi x$ (periodic) breaks at $t_b = 1/\pi \approx 0.32$. At $T = 0.15$
# the exact solution is $u = u_0(\xi)$, $x = \xi + T u_0(\xi)$ (Newton). Classical RK4 with
# CFL 0.2, so the time error stays below the spatial error. $L^1$ error at the nodes.

# %%
u0s(x) = 1 + sinpi(2x) / 2; du0s(x) = π * cospi(2x)
function smoothExact(x, t)
    ξ = x
    for _ in 1:60
        g = ξ + t * u0s(ξ) - x; ξ -= g / (1 + t * du0s(ξ)); abs(g) < 1e-15 && break
    end
    return u0s(ξ)
end
Ns = [40, 80, 160, 320, 640]; Ts = 0.15
errs = Dict{String,Vector{Float64}}()
smoothSet = vcat(classic, highOrder)
for name in smoothSet
    errs[name] = map(Ns) do N
        h, x = grid(N)
        h * sum(abs, solve(schemes[name], u0s.(x), h, Ts, :periodic; cfl=0.2, method=:rk4) .- smoothExact.(x, Ts))
    end
end
order(e) = log2.(e[1:end-1] ./ e[2:end])
@printf("%-26s %s   %s\n", "scheme", join((lpad("N=$N", 9) for N in Ns)), "observed orders")
for name in smoothSet
    @printf("%-26s %s   %s\n", name, join((@sprintf("%9.2e", e) for e in errs[name])), join((@sprintf("%5.2f", o) for o in order(errs[name])), " "))
end

# %%
expected = Dict("upwind, non-conservative" => 1, "upwind, conservative" => 1, "van Leer" => 2, "2nd-order upwind" => 2,
    "central FD2 (OPT3 Dirac)" => 2, "central FD4 (OPT5 Dirac)" => 4, "OPT3 hat" => 2, "OPT5 hat" => 4)
for name in smoothSet
    check("$name: order $(expected[name]) on smooth solutions", abs(order(errs[name])[end] - expected[name]) < 0.1)
end
check("OPT3 hat error < FD2 error / 1.9 (same order, smaller constant)", all(errs["OPT3 hat"] .< errs["central FD2 (OPT3 Dirac)"] ./ 1.9))
check("OPT5 hat error < FD4 error / 2 at N ≥ 80", all(errs["OPT5 hat"][2:end] .< errs["central FD4 (OPT5 Dirac)"][2:end] ./ 2))

# %%
fig = Figure(size=(720, 420))
ax = Axis(fig[1, 1], xscale=log10, yscale=log10, xlabel="N", ylabel="L¹ error at T = 0.15",
    title="Smooth Burgers solution (before breaking)", xgridvisible=false,
    xticks=(Ns, string.(Ns)), yticks=(10.0 .^ (-9:2:-1), ["10⁻⁹", "10⁻⁷", "10⁻⁵", "10⁻³", "10⁻¹"]))
for (name, c, m) in zip(["upwind, conservative", "van Leer", "central FD4 (OPT5 Dirac)", "OPT5 hat"], (C1, C2, C3, C4),
                        (:circle, :rect, :utriangle, :diamond))
    scatterlines!(ax, Ns, errs[name], color=c, linewidth=2, markersize=10, marker=m, label=name)
end
Legend(fig[1, 2], ax, framevisible=false)
fig

# %% [markdown]
# ## 6. Limiting the OPT flux: does van Leer's φ keep OPT accuracy?
#
# Use the same limiter, with the 4th-order central flux (OPT5 Dirac) as $G^{\rm high}$
# instead of the 2nd-order one. Van Leer's φ is not 1 in smooth regions
# ($\varphi(r) = 2r/(1+r)$, with $r = 1 + O(h)$), and the 4th-order antidiffusive flux is not
# covered by the TVD theory of the limiter. Both show up below.

# %%
limOPT5 = Limited("van Leer-limited FD4 (OPT5 Dirac)", fw(interfaceWeights(up.d)), fw(interfaceWeights(st(recipes[4][1]).d)))
e5 = map(Ns) do N
    h, x = grid(N)
    h * sum(abs, solve(limOPT5, u0s.(x), h, Ts, :periodic; cfl=0.2, method=:rk4) .- smoothExact.(x, Ts))
end
println("smooth: ", join((@sprintf("%.2e", e) for e in e5), " "), "   orders ", join((@sprintf("%.2f", o) for o in order(e5)), " "))
h, x = grid(800); u0 = riemann0(x); u5 = solve(limOPT5, u0, h, T, (uL, uR))
@printf("Riemann N = 800: x_s (mass) = %.10f, width = %d, TV = %.4f, min = %.4f\n", massShock(u5, u0, h), width(u5), TV(u5), minimum(u5))
check("limited OPT5 flux: conservative, shock at the exact position", abs(massShock(u5, u0, h) - xsExact) < 1e-12)
check("limited OPT5 flux: only 2nd order on smooth solutions (the limiter caps the order)", abs(order(e5)[end] - 2) < 0.1)
check("limited OPT5 flux: not TVD (undershoot below u_R)", minimum(u5) < uR - 0.01)

# %% [markdown]
# ## 7. OPT with the order reduced only at the shock (a-posteriori MOOD)
#
# §6 shows that an *a-priori* limiter applied everywhere also lowers the order in smooth
# regions. Here the high-order OPT scheme is kept wherever it is acceptable, and the order
# is reduced only in the cells where it would create an oscillation (MOOD, Clain, Diot &
# Loubère 2011). In each SSP-RK3 stage, which is a forward-Euler step $v = u + \Delta t\,L(u)$:
# 1. compute the candidate $v$ with the **OPT5** fluxes everywhere;
# 2. flag cell $i$ as *troubled* if $v_i$ leaves the local range of $u$
#    (discrete maximum principle, relaxed by $\delta = 10^{-3}(M_i - m_i)$ plus round-off),
#    unless $u$ has a **smooth extremum** there: second differences
#    $\chi_{i-1}, \chi_i, \chi_{i+1}$ of one sign with $\min|\chi| > \tfrac12\max|\chi|$;
# 3. at the two interfaces of every troubled cell, replace the OPT5 flux by the **van Leer**
#    flux of §3 (the φ-blend of the OPT upwind and central stencils). For the hat recipe,
#    every entry $\Gamma_{ij}$ that couples a troubled cell is also moved onto the
#    diagonal ($\Gamma_{ii} \mathrel{+}= \Gamma_{ij}$, $\Gamma_{jj} \mathrel{+}= \Gamma_{ji}$),
#    so a troubled row is lumped. Recompute $v$ and repeat until no new cell is flagged.
#
# Each interface keeps a single flux, and the symmetric lumping keeps $\Gamma$'s row and
# column sums equal to 1. So both variants conserve $\sum_i u_i$ exactly. Lumping only the
# troubled *rows* would break the column sums and lose mass at the shock: that version
# put the shock at $x \approx 0.725$.

# %%
using SparseArrays
struct MOOD <: Scheme
    name::String
    high::LinearFlux     # OPT recipe (order 4)
    low::Scheme          # van Leer, built from OPT stencils
    entropyTol::Float64  # entropy-production detector κ (§8); Inf = off
end
MOOD(name, high, low) = MOOD(name, high, low, Inf)

"Troubled cells of the candidate v (relaxed DMP + smooth-extremum test on u)."
function troubled(v, U, N)
    map(1:N) do i
        isfinite(v[i]) || return true
        loc = (U[NG+i-1], U[NG+i], U[NG+i+1]); m, M = extrema(loc)
        δ = 1e-3 * (M - m) + 1e-13
        m - δ <= v[i] <= M + δ && return false
        χ = [U[NG+k+1] - 2U[NG+k] + U[NG+k-1] for k in i-1:i+1]
        smooth = (all(>(0), χ) || all(<(0), χ)) && minimum(abs, χ) > maximum(abs, χ) / 2
        return !smooth
    end
end

"One forward-Euler MOOD step: returns v and the troubled cells."
function moodEuler(u, dt, s::MOOD, h, bc)
    N = length(u); U = pad(u, bc); periodic = bc === :periodic
    Gh = interfaceFluxes(U, s.high, N); Gl = interfaceFluxes(U, s.low, N)
    bad = falses(N)
    isbad(j) = periodic ? bad[mod1(j, N)] : (1 <= j <= N && bad[j])
    hasMass = s.high.γ != [0 => 1.0]
    while true
        Gs = [(isbad(j) || isbad(j + 1)) ? Gl[j+1] : Gh[j+1] for j in 0:N]
        R = -(Gs[2:N+1] .- Gs[1:N]) ./ h
        if hasMass   # Γ of the OPT recipe, lumped symmetrically at troubled cells
            I_, J_, V_ = Int[], Int[], Float64[]
            for i in 1:N, (k, w) in s.high.γ
                j = periodic ? mod1(i + k, N) : i + k
                1 <= j <= N || continue
                # an entry coupling a troubled cell moves onto the diagonal (row i): Γ stays
                # symmetric with unit row and column sums, so Σu is still conserved
                lump = j != i && (bad[i] || bad[j])
                push!(I_, i); push!(J_, lump ? i : j); push!(V_, w)
            end
            R = sparse(I_, J_, V_, N, N) \ R
        end
        v = u .+ dt .* R
        new = troubled(v, U, N)
        isfinite(s.entropyTol) && (new .|= entropyProduction(U, R, schemes["central FD4 (OPT5 Dirac)"], h, N) .>
            [max(s.entropyTol * abs(U[NG+i+1] - U[NG+i-1])^3 / h, 1e-2) for i in 1:N])
        new .&= .!bad
        any(new) || return v, bad
        bad .|= new
    end
end

"""Entropy production u_i R_i + (Ψ_{i+1/2} - Ψ_{i-1/2})/h of η = u²/2, ψ = u³/3 (used in §8). Ψ must be a
pointwise flux, so it is called with the OPT5 Dirac weights also for the hat recipes. The hat's own
weights give ≈ Γ ψ_x, only O(h²) consistent with the pointwise u u̇."""
function entropyProduction(U, R, high, h, N)
    Ψ = [sum(w * U[NG+j+k]^3 / 3 for (k, w) in high.g) for j in 0:N]
    return [U[NG+i] * R[i] + (Ψ[i+1] - Ψ[i]) / h for i in 1:N]
end

"SSP-RK3 with MOOD in every stage; returns u, the troubled (x-index, t) pairs, their level (§9)."
function solveMOOD(s, u0, h, T, bc; cfl=0.4, dtOf=nothing, record=false)
    step = s isa MOOD ? moodEuler : cascadeEuler            # cascadeEuler: §9
    lvl(b::AbstractVector{Bool}) = 1 .+ b; lvl(b) = b       # level 1 = OPT5, > 1 = fallback
    u = copy(u0); t = 0.0; flags = Tuple{Int,Float64}[]; levels = Int[]; nflag = 0
    while t < T - 1e-14
        dt = min(dtOf === nothing ? cfl * h / maximum(abs, u) : dtOf(u), T - t)
        u1, b1 = step(u, dt, s, h, bc)
        v2, b2 = step(u1, dt, s, h, bc); u2 = 0.75 .* u .+ 0.25 .* v2
        v3, b3 = step(u2, dt, s, h, bc)
        u = u ./ 3 .+ (2 / 3) .* v3
        b = max.(lvl(b1), lvl(b2), lvl(b3)); nflag += count(>(1), b)
        if record
            for i in findall(>(1), b); push!(flags, (i, t)); push!(levels, b[i]); end
        end
        t += dt
    end
    return (u=u, flags=flags, levels=levels, nflag=nflag)
end

vanLeer = schemes["van Leer"]
moodDirac = MOOD("OPT5 Dirac + MOOD", schemes["central FD4 (OPT5 Dirac)"], vanLeer)
moodHat = MOOD("OPT5 hat + MOOD", schemes["OPT5 hat"], vanLeer)

# %% [markdown]
# ### Riemann problem

# %%
@printf("%-20s %6s %14s %7s %10s %8s %8s %12s\n", "scheme", "N", "x_s (mass)", "width", "TV", "max", "min", "flags/step")
moodRes = Dict{Tuple{String,Int},Any}()
for s in (moodDirac, moodHat), N in (200, 800)
    local h, x, u0, r
    h, x = grid(N); u0 = riemann0(x)
    moodRes[(s.name, N)] = r = solveMOOD(s, u0, h, T, (uL, uR))
    nsteps = ceil(Int, T / (0.4h / uL))
    @printf("%-20s %6d %14.10f %7d %10.6f %8.5f %8.5f %12.2f\n", s.name, N, massShock(r.u, u0, h), width(r.u),
        TV(r.u), maximum(r.u), minimum(r.u), r.nflag / nsteps)
end

# %%
for s in (moodDirac, moodHat)
    u = moodRes[(s.name, 800)].u
    check("$(s.name): no oscillation (TV ≤ 1 + 10⁻³, u within [u_R, u_L] ± 10⁻³)",
        TV(u) <= 1 + 1e-3 && maximum(u) <= uL + 1e-3 && minimum(u) >= uR - 1e-3)
    check("$(s.name): shock as sharp as van Leer (width ≤ $(width(res[("van Leer", 800)])) nodes)", width(u) <= width(res[("van Leer", 800)]))
end
h, x = grid(800)
for s in (moodDirac, moodHat)
    check("$(s.name): conservative, shock at the exact position (mass, 10⁻¹²)",
        abs(massShock(moodRes[(s.name, 800)].u, riemann0(x), h) - xsExact) < 1e-12)
end

# %%
fig = Figure(size=(820, 340))
ax = Axis(fig[1, 1], xlabel="x", ylabel="u", title="Riemann problem, N = 200, T = 0.3",
    xgridvisible=false, ygridvisible=false, limits=((0.62, 0.78), (0.8, 2.5)))
h, x = grid(200)
lines!(ax, xf, exactRiemann.(xf), color=INK, linewidth=2, label="exact")
scatterlines!(ax, x, res[("central FD4 (OPT5 Dirac)", 200)], color=C1, linewidth=2, markersize=8, marker=:circle, label="OPT5 Dirac (no limiting)")
scatterlines!(ax, x, res[("van Leer", 200)], color=C2, linewidth=2, markersize=8, marker=:rect, label="van Leer")
scatterlines!(ax, x, moodRes[(moodDirac.name, 200)].u, color=C3, linewidth=2, markersize=8, marker=:utriangle, label="OPT5 Dirac + MOOD")
scatterlines!(ax, x, moodRes[(moodHat.name, 200)].u, color=C4, linewidth=2, markersize=8, marker=:diamond, label="OPT5 hat + MOOD")
Legend(fig[1, 2], ax, framevisible=false)
fig

# %% [markdown]
# ### Smooth solution: the order is kept
#
# Same test as §5, with SSP-RK3 (MOOD needs a scheme made of Euler steps). To keep the
# time error below the 4th-order space error, $\Delta t = 0.2\,h\,(h/h_{40})^{1/3}$, so
# $\Delta t^3 \propto h^4$. The unlimited OPT5 runs use the same time stepping, for
# comparison.

# %%
dtSmooth(h) = u -> 0.2h * (h * 40)^(1 / 3) / maximum(abs, u)
function ssprk3(s, u0, h, T, bc, dtOf)
    u = copy(u0); t = 0.0
    M = massMatrix(s, length(u0), bc === :periodic); L(v) = rhs(v, s, h, bc, M)
    while t < T - 1e-14
        dt = min(dtOf(u), T - t)
        u1 = u .+ dt .* L(u); u2 = 0.75 .* u .+ 0.25 .* (u1 .+ dt .* L(u1))
        u = u ./ 3 .+ (2 / 3) .* (u2 .+ dt .* L(u2)); t += dt
    end
    return u
end
errMOOD = Dict{String,Vector{Float64}}(); flagsSmooth = Dict{String,Int}()
for (s, plain) in ((moodDirac, "central FD4 (OPT5 Dirac)"), (moodHat, "OPT5 hat"))
    eM = Float64[]; eP = Float64[]; nf = 0
    for N in Ns
        local h, x, r
        h, x = grid(N); ue = smoothExact.(x, Ts)
        r = solveMOOD(s, u0s.(x), h, Ts, :periodic; dtOf=dtSmooth(h)); nf += r.nflag
        push!(eM, h * sum(abs, r.u .- ue))
        push!(eP, h * sum(abs, ssprk3(schemes[plain], u0s.(x), h, Ts, :periodic, dtSmooth(h)) .- ue))
    end
    errMOOD[s.name] = eM; errMOOD[plain] = eP; flagsSmooth[s.name] = nf
    @printf("%-20s %s   orders %s   troubled cells (all N, all stages): %d\n", s.name,
        join((@sprintf("%9.2e", e) for e in eM)), join((@sprintf("%5.2f", o) for o in order(eM)), " "), nf)
    @printf("%-20s %s   orders %s\n", "  same, no MOOD", join((@sprintf("%9.2e", e) for e in eP)), join((@sprintf("%5.2f", o) for o in order(eP)), " "))
end

# %%
for (s, plain) in ((moodDirac, "central FD4 (OPT5 Dirac)"), (moodHat, "OPT5 hat"))
    check("$(s.name): order 4 on the smooth solution", abs(order(errMOOD[s.name])[end] - 4) < 0.15)
    check("$(s.name): no cell flagged before the wave breaks, so the error equals the unlimited OPT5 error (to round-off)",
        flagsSmooth[s.name] == 0 && all(abs.(errMOOD[s.name] .- errMOOD[plain]) .<= 1e-3 .* errMOOD[plain]))
end

# %% [markdown]
# ### A wave that breaks: the order is reduced only along the shock
#
# The same $u_0 = 1 + \tfrac12\sin 2\pi x$, run to $T = 0.6$. It breaks at $t_b = 1/\pi$ and
# then carries a shock. Every troubled cell is recorded in the $(x, t)$ plane. They stay
# empty until just before $t_b$, when the front gets steeper than the grid can resolve, and
# afterwards they follow the shock. The reference is van Leer on a grid 16× finer.

# %%
Nb = 200; Tb = 0.6
h, x = grid(Nb)
rb = solveMOOD(moodDirac, u0s.(x), h, Tb, :periodic; record=true)
rbHat = solveMOOD(moodHat, u0s.(x), h, Tb, :periodic)
ub = solve(schemes["central FD4 (OPT5 Dirac)"], u0s.(x), h, Tb, :periodic)
hf, xfine = grid(16Nb); uref = solve(vanLeer, u0s.(xfine), hf, Tb, :periodic)
tflag = last.(rb.flags)
@printf("troubled cells: first at t = %.4f (t_b = %.4f); %.1f %% of the cell-stages after t_b\n",
    minimum(tflag), 1 / π, 100 * length(tflag) / (Nb * count(>(1 / π), 0:0.4h/1.5:Tb)))
check("no troubled cell before the wave breaks (t < 1/π)", minimum(tflag) > 1 / π - 0.02)
check("OPT5 Dirac + MOOD after breaking: no oscillation (u within [0.5, 1.5] ± 10⁻³)",
    maximum(rb.u) <= 1.5 + 1e-3 && minimum(rb.u) >= 0.5 - 1e-3)
check("OPT5 hat + MOOD after breaking: no oscillation", maximum(rbHat.u) <= 1.5 + 1e-3 && minimum(rbHat.u) >= 0.5 - 1e-3)
check("unlimited OPT5 after breaking: oscillates", maximum(ub) > 1.5 + 0.05 || minimum(ub) < 0.5 - 0.05)

# %%
fig = Figure(size=(900, 420))
ax1 = Axis(fig[1, 1], xlabel="x", ylabel="u", title="T = 0.6, N = 200", xgridvisible=false, ygridvisible=false)
lines!(ax1, xfine, uref, color=INK, linewidth=2, label="reference (van Leer, N = 3200)")
lines!(ax1, x, ub, color=C1, linewidth=1.5, label="OPT5 Dirac (no limiting)")
scatterlines!(ax1, x, rb.u, color=C3, linewidth=2, markersize=6, marker=:utriangle, label="OPT5 Dirac + MOOD")
Legend(fig[2, 1:2], ax1, framevisible=false, orientation=:horizontal, tellwidth=false)
ax2 = Axis(fig[1, 2], xlabel="x", ylabel="t", title="troubled cells (order reduced)", xgridvisible=false, ygridvisible=false,
    limits=((0, 1), (0, Tb)))
scatter!(ax2, x[first.(rb.flags)], tflag, color=C2, markersize=3)
hlines!(ax2, [1 / π], color=INK, linestyle=:dash, linewidth=1)
text!(ax2, 0.02, 1 / π, text="breaking time 1/π", align=(:left, :bottom), color=INK, fontsize=12)
fig

# %% [markdown]
# ## 8. Sign changes: the Godunov flux
#
# So far $u > 0$ everywhere, so "upwind" meant "from the left", and the OPT upwind stencil
# (Dirac at the right node) was the exact upwind flux $G_{i+1/2} = F(u_i)$. When $u$
# changes sign the upwind direction changes, and at a **sonic point** ($F'(u) = u = 0$)
# there is an extra condition: the entropy condition selects which weak solution is
# physical. The schemes:
# * **Murman–Roe**: the naive generalisation. Take the OPT upwind stencil on the side given by
#   the sign of $a_{i+1/2} = (u_i + u_{i+1})/2$, i.e. $G = F(u_i)$ if $a \ge 0$, else
#   $F(u_{i+1})$. This is conservative, but it lets entropy-violating **expansion shocks** through.
# * **Godunov**: $G = \min_{u_i \le u \le u_{i+1}} F$ if $u_i \le u_{i+1}$, else
#   $\max_{u_{i+1} \le u \le u_i} F$. Equal to the OPT upwind flux when $u > 0$, and it
#   opens a transonic rarefaction ($G = F(0) = 0$).
# * **van Leer, Godunov-based**: $G = G^{\rm God} + \varphi(r)\,(G^{\rm c} - G^{\rm God})$, with
#   $G^{\rm c}$ the OPT central flux, and $r$ taken on the upwind side of $a_{i+1/2}$. For
#   $u > 0$ this is exactly the van Leer scheme of §3.
# * **OPT5 + MOOD** with the Godunov-based van Leer flux as fallback. The maximum-principle
#   check of §7 is **not enough** here: across a stationary expansion shock $-1 \,|\, 1$
#   every OPT flux equals $F(\pm 1) = \tfrac12$, nothing moves, and no new extremum
#   appears. So a second check is added: the **entropy production** of the candidate,
#   $E_i = u_i \dot u_i + (\Psi_{i+1/2} - \Psi_{i-1/2})/h$ for $\eta = u^2/2$, $\psi = u^3/3$
#   ($\Psi$ with the same OPT interface weights). It is $O(h^4)$ in smooth flow, negative at
#   an admissible shock, and $\approx [\![u]\!]^3/(12h) > 0$ at an expansion shock. A cell is
#   troubled if $E_i > \max(\kappa\,|u_{i+1} - u_{i-1}|^3/h,\ 10^{-2})$ with $\kappa = 10^{-2}$.
#   Each bound alone is not enough. The fixed one ($10^{-2}$) flags the steep, still smooth
#   wave on coarse grids. The scaled one tends to 0
#   at smooth extrema, where the $O(h^4)$ entropy error then exceeds it.

# %%
godunov(a, b) = a <= b ? (a > 0 ? burgersFlux(a) : b < 0 ? burgersFlux(b) : 0.0) : max(burgersFlux(a), burgersFlux(b))
murmanRoe(a, b) = (a + b) / 2 >= 0 ? burgersFlux(a) : burgersFlux(b)
struct TwoPoint <: Scheme; name::String; flux::Function; end
struct VanLeerGodunov <: Scheme; name::String; central::Vector{Pair{Int,Float64}}; end
interfaceFluxes(U, s::TwoPoint, N) = [s.flux(U[NG+j], U[NG+j+1]) for j in 0:N]
function interfaceFluxes(U, s::VanLeerGodunov, N)
    map(0:N) do j
        uj, ur = U[NG+j], U[NG+j+1]; Δ = ur - uj
        Gg = godunov(uj, ur)
        Δup = (uj + ur) / 2 >= 0 ? uj - U[NG+j-1] : U[NG+j+2] - ur
        φ = Δ == 0 ? (Δup == 0 ? 1.0 : 2.0) : φvanLeer(Δup / Δ)
        Gg + φ * (G(U, s.central, j) - Gg)
    end
end

murman = TwoPoint("Murman–Roe", murmanRoe)
godunovS = TwoPoint("Godunov", godunov)
vlG = VanLeerGodunov("van Leer (Godunov)", fw(interfaceWeights(central.d)))
moodG_DMP = MOOD("OPT5 Dirac + MOOD (DMP only)", schemes["central FD4 (OPT5 Dirac)"], vlG)
moodG = MOOD("OPT5 Dirac + MOOD (DMP + entropy)", schemes["central FD4 (OPT5 Dirac)"], vlG, 1e-2)
moodGhat = MOOD("OPT5 hat + MOOD (DMP + entropy)", schemes["OPT5 hat"], vlG, 1e-2)
run8(s::MOOD, u0, h, T, bc; kw...) = solveMOOD(s, u0, h, T, bc; kw...).u
run8(s, u0, h, T, bc; kw...) = solve(s, u0, h, T, bc; kw...)

h, x = grid(400); u0 = [xi < x0 ? 2.0 : 1.0 for xi in x]
check("Godunov = OPT upwind flux and van Leer (Godunov) = van Leer of §3 when u > 0 (same solution, N = 400)",
    solve(godunovS, u0, h, T, (2.0, 1.0)) ≈ res[("upwind, conservative", 400)] && solve(vlG, u0, h, T, (2.0, 1.0)) ≈ res[("van Leer", 400)])

# %% [markdown]
# ### Transonic rarefaction, $u_L = -1$, $u_R = 1$
#
# Exact solution: $u = -1$, $(x - x_0)/t$, $1$ (fan from $x_0 = 0.5$). The step itself is a weak
# solution too (an expansion shock, speed $(u_L + u_R)/2 = 0$), but it violates the entropy
# condition. $L^1$ error at $T = 0.3$.

# %%
x0r, Tr = 0.5, 0.3
rarefaction(x) = clamp((x - x0r) / Tr, -1.0, 1.0)
signSet = [murman, godunovS, vlG, schemes["central FD4 (OPT5 Dirac)"], moodG_DMP, moodG, moodGhat]
rare = Dict{String,Vector{Float64}}(); eRare = Dict{String,Float64}()
@printf("%-36s %6s %10s %8s %8s\n", "scheme", "N", "L1 error", "max", "min")
for s in signSet
    local h, x, u
    h, x = grid(400)
    rare[s.name] = u = run8(s, [xi < x0r ? -1.0 : 1.0 for xi in x], h, Tr, (-1.0, 1.0))
    eRare[s.name] = h * sum(abs, u .- rarefaction.(x))
    @printf("%-36s %6d %10.2e %8.4f %8.4f\n", s.name, 400, eRare[s.name], maximum(u), minimum(u))
end

# %%
check("Murman–Roe: keeps the entropy-violating expansion shock (L1 error > 0.2)", eRare["Murman–Roe"] > 0.2)
check("unlimited OPT5 and OPT5 + MOOD with the DMP check only: expansion shock kept (L1 > 0.2)",
    eRare["central FD4 (OPT5 Dirac)"] > 0.2 && eRare[moodG_DMP.name] > 0.2)
for n in ("Godunov", vlG.name, moodG.name, moodGhat.name)
    check("$n: opens the rarefaction fan (L1 error < 0.02, vs 0.3 for the expansion shock)", eRare[n] < 0.02)
end
check("van Leer (Godunov) and OPT5 + MOOD more accurate than Godunov on the fan",
    eRare[vlG.name] < eRare["Godunov"] && eRare[moodG.name] < eRare["Godunov"])

# %% [markdown]
# ### Transonic shock, $u_L = 1$, $u_R = -\tfrac12$
#
# Shock speed $s = (u_L + u_R)/2 = \tfrac14$; from $x_0 = 0.4$, at $x = 0.5$ at $T = 0.4$.
# Position from the mass, as in §3.

# %%
uLs, uRs, x0s, Tsh = 1.0, -0.5, 0.4, 0.4
xsS = x0s + (uLs + uRs) / 2 * Tsh
@printf("%-36s %6s %14s %7s %8s %8s\n", "scheme", "N", "x_s (mass)", "width", "max", "min")
shock8 = Dict{String,Vector{Float64}}(); blewUp = Dict{Tuple{String,Int},Bool}()
for s in signSet, N in (200, 800)
    local h, x, u, u0
    h, x = grid(N); u0 = [xi < x0s ? uLs : uRs for xi in x]
    u = try
        run8(s, u0, h, Tsh, (uLs, uRs))
    catch err
        println(rpad(s.name, 36), " ", lpad(N, 6), "   ", sprint(showerror, err)); blewUp[(s.name, N)] = true
        continue
    end
    N == 200 && (shock8[s.name] = u)
    xs = x0s + h * (sum(u) - sum(u0)) / (uLs - uRs)
    w = count(v -> 0.05 < (v - uRs) / (uLs - uRs) < 0.95, u)
    @printf("%-36s %6d %14.10f %7d %8.4f %8.4f\n", s.name, N, xs, w, maximum(u), minimum(u))
    if N == 800 && s in (godunovS, vlG, moodG, moodGhat)
        check("$(s.name): transonic shock at the exact position, no oscillation",
            abs(xs - xsS) < 1e-12 && maximum(u) <= uLs + 1e-3 && minimum(u) >= uRs - 1e-3)
    end
end

# %%
check("unlimited OPT5 on the transonic shock: oscillates at N = 200 and blows up at N = 800",
    maximum(shock8["central FD4 (OPT5 Dirac)"]) > uLs + 0.1 && get(blewUp, ("central FD4 (OPT5 Dirac)", 800), false))
check("OPT5 + MOOD with the DMP check alone is enough at a transonic *shock* (the entropy check is for rarefactions)",
    maximum(shock8[moodG_DMP.name]) <= uLs + 1e-3 && minimum(shock8[moodG_DMP.name]) >= uRs - 1e-3)

# %% [markdown]
# ### Smooth wave with sign changes, then breaking
#
# $u_0 = \tfrac14 + \sin 2\pi x$ (periodic) breaks at $t_b = 1/(2\pi) \approx 0.16$. Before
# that ($T = 0.1$) the convergence orders are measured, with the time stepping of §7. At
# $T = 0.1$ the front is already steep ($|u_x| \approx 17$, about 2–3 cells on the coarsest grids).
# There the entropy check does flag cells, for N ≤ 80 (Dirac and hat recipes). On finer
# grids nothing is flagged and the scheme is OPT5.

# %%
u0w(x) = 0.25 + sinpi(2x); du0w(x) = 2π * cospi(2x)
function exactW(x, t)
    ξ = x
    for _ in 1:80
        g = ξ + t * u0w(ξ) - x; ξ -= g / (1 + t * du0w(ξ)); abs(g) < 1e-15 && break
    end
    return u0w(ξ)
end
Tw = 0.1; eW = Dict{String,Vector{Float64}}(); flagsW = Dict{String,Vector{Int}}()
for s in (godunovS, vlG, moodG, moodGhat)
    eW[s.name] = map(Ns) do N
        local h, x
        h, x = grid(N)
        if s isa MOOD
            r = solveMOOD(s, u0w.(x), h, Tw, :periodic; dtOf=dtSmooth(h))
            push!(get!(flagsW, s.name, Int[]), r.nflag); u = r.u
        else
            u = ssprk3(s, u0w.(x), h, Tw, :periodic, dtSmooth(h))
        end
        h * sum(abs, u .- exactW.(x, Tw))
    end
    @printf("%-36s %s   orders %s\n", s.name, join((@sprintf("%9.2e", e) for e in eW[s.name])), join((@sprintf("%5.2f", o) for o in order(eW[s.name])), " "))
end
for (n, f) in flagsW; println("troubled cell-stages per N ($(join(Ns, ", "))), $n: ", f); end

# %%
check("Godunov: order 1", abs(order(eW["Godunov"])[end] - 1) < 0.1)
check("van Leer (Godunov): order ≈ 2 (≥ 1.8; the limiter clips at the extrema)", order(eW[vlG.name])[end] > 1.8)
for s in (moodG, moodGhat)
    check("$(s.name): no cell flagged for N ≥ 320, order 4 between the two finest grids",
        all(==(0), flagsW[s.name][4:end]) && abs(order(eW[s.name])[end] - 4) < 0.15)
end

# %%
Nb8, Tb8 = 200, 0.45
h, x = grid(Nb8)
rb8 = solveMOOD(moodG, u0w.(x), h, Tb8, :periodic; record=true)
ub8 = solve(schemes["central FD4 (OPT5 Dirac)"], u0w.(x), h, Tb8, :periodic)
hf, xfine = grid(16Nb8); uref8 = solve(vlG, u0w.(xfine), hf, Tb8, :periodic)
@printf("after breaking: troubled cells from t = %.4f (t_b = %.4f); u in [%.4f, %.4f], reference [%.4f, %.4f]\n",
    minimum(last.(rb8.flags)), 1 / 2π, extrema(rb8.u)..., extrema(uref8)...)
check("OPT5 + MOOD after breaking: no oscillation (within the reference range ± 10⁻³)",
    minimum(rb8.u) >= minimum(uref8) - 1e-3 && maximum(rb8.u) <= maximum(uref8) + 1e-3)
check("no troubled cell well before breaking (t < 0.8 t_b)", minimum(last.(rb8.flags)) > 0.8 / 2π)
uref8avg = [sum(uref8[16(i-1)+1:16i]) / 16 for i in 1:Nb8]   # reference averaged onto the N = 200 grid
away = (grid(Nb8)[2] .< 0.55) .| (grid(Nb8)[2] .> 0.66)
check("OPT5 + MOOD after breaking: TV ≤ TV(reference) and |u − u_ref| < 10⁻³ away from the shock (no hidden wiggles)",
    TV(rb8.u) <= TV(uref8) && maximum(abs.(rb8.u .- uref8avg)[away]) < 1e-3)

# %%
fig = Figure(size=(900, 720))
ax1 = Axis(fig[1, 1], xlabel="x", ylabel="u", title="transonic rarefaction, N = 400, T = 0.3",
    xgridvisible=false, ygridvisible=false, limits=((0.2, 0.8), (-1.15, 1.15)))
xr = range(0.2, 0.8, length=601)
lines!(ax1, xr, rarefaction.(xr), color=INK, linewidth=2, label="exact")
h, x = grid(400)
for (n, c, m) in ((murman.name, C1, :circle), (godunovS.name, C2, :rect), (moodG.name, C3, :utriangle))
    scatterlines!(ax1, x, rare[n], color=c, linewidth=2, markersize=5, marker=m, label=n)
end
axislegend(ax1, position=:lt, framevisible=false, labelsize=11)
ax2 = Axis(fig[1, 2], xlabel="x", ylabel="u", title="transonic shock, N = 200, T = 0.4 (exact at x = 0.5)",
    xgridvisible=false, ygridvisible=false, limits=((0.4, 0.6), (-0.7, 1.2)))
h, x = grid(200)
lines!(ax2, [0.4, 0.5, 0.5, 0.6], [uLs, uLs, uRs, uRs], color=INK, linewidth=2)
for (n, c, m) in ((godunovS.name, C2, :rect), (vlG.name, C4, :diamond), (moodG.name, C3, :utriangle))
    scatterlines!(ax2, x, shock8[n], color=c, linewidth=2, markersize=7, marker=m, label=n)
end
axislegend(ax2, position=:lb, framevisible=false, labelsize=11)
ax3 = Axis(fig[2, 1], xlabel="x", ylabel="u", title="u₀ = 1/4 + sin 2πx at T = 0.45, N = 200", xgridvisible=false, ygridvisible=false)
h, x = grid(Nb8)
lines!(ax3, xfine, uref8, color=INK, linewidth=2, label="reference (van Leer, N = 3200)")
lines!(ax3, x, ub8, color=C1, linewidth=1.5, label="OPT5 Dirac (no limiting)")
scatterlines!(ax3, x, rb8.u, color=C3, linewidth=2, markersize=5, marker=:utriangle, label="OPT5 + MOOD")
axislegend(ax3, position=:lb, framevisible=false, labelsize=11)
ax4 = Axis(fig[2, 2], xlabel="x", ylabel="t", title="troubled cells", xgridvisible=false, ygridvisible=false, limits=((0, 1), (0, Tb8)))
scatter!(ax4, x[first.(rb8.flags)], last.(rb8.flags), color=C2, markersize=3)
hlines!(ax4, [1 / 2π], color=INK, linestyle=:dash, linewidth=1)
text!(ax4, 0.02, 1 / 2π, text="breaking time 1/2π", align=(:left, :bottom), color=INK, fontsize=12)
fig

# %% [markdown]
# ## 9. Cascade OPT5 → OPT3 → Godunov
#
# In §7–8 a troubled cell drops straight from OPT5 to the van Leer flux. A MOOD *cascade*
# lowers the order step by step instead, and keeps as much accuracy as each cell allows.
# Every cell carries a level $\ell_i$ (1 = OPT5, 2 = OPT3, 3 = Godunov), all starting at 1:
# 1. the interface $i+\tfrac12$ uses the scheme of level $\max(\ell_i, \ell_{i+1})$, the
#    less accurate of its two cells;
# 2. with the hat recipes, the mass entry $\Gamma_{ij}$ ($i \ne j$) is taken from level
#    $\max(\ell_i, \ell_j)$, and $\Gamma_{ii} = 1 - \sum_{j \ne i}\Gamma_{ij}$. Γ stays
#    symmetric with unit row and column sums, so $\sum u$ is conserved exactly. A cell at the
#    Godunov level has a lumped row. The lumping of §7 is the two-level case of this;
# 3. candidate $v$; troubled cells move one level down; recompute until no troubled cell
#    can move down any further. "Troubled" means the maximum-principle check of §7, plus
#    the entropy check of §8 for cells still on a *linear* OPT level. Those are the only
#    levels that can hold an expansion shock. Applied at the Godunov-based levels too, the
#    entropy check (its Ψ uses the OPT5 weights) also flags admissible cells next to shocks.
#
# The last level, Godunov, is monotone under the CFL condition, so the cascade always ends.
#
# **Finding.** As requested, OPT5 → OPT3 → Godunov captures every test correctly: exact
# shock positions, no oscillation, fans opened, and 4th order on fine grids. But it is
# much *more diffusive* than the direct drop to van Leer of §8, for two reasons:
# * OPT3 is linear too, so it oscillates at a discontinuity just like OPT5 and rarely passes
#   the check there. The cells at the jump go on to Godunov.
# * **Domino effect.** A cell between a Godunov interface and an OPT interface gets a first-order
#   flux on one side and a central one on the other. In smooth flow these differ by
#   $O(h\,u_x)$, so the cell's update is off by $O(\Delta t\, u_x)$, the same size as its local
#   range. It fails the maximum-principle check, drops to Godunov, and passes the problem on
#   to its neighbour. After the wave breaks, the 1–3 cells flagged in the first round
#   spread over ~200 rounds to almost the whole domain (measured below).
#
# Inserting the Godunov-based van Leer flux as a limited 2nd-order level fixes both:
# OPT5 → OPT3 → van Leer → Godunov, the usual MOOD cascade shape (unlimited high order →
# limited 2nd order → 1st order). In smooth flow the van Leer flux is the central flux up to
# $O(h^2)$ ($\varphi \approx 1$), so no domino starts. Godunov only remains as a safety net,
# never needed in these tests.

# %%
struct Cascade <: Scheme
    name::String
    levels::Vector{Scheme}                    # interface fluxes, high → low order
    γs::Vector{Vector{Pair{Int,Float64}}}     # mass rows per level ([0 => 1] = collocation)
    entropyTol::Float64
end
massRow(s::LinearFlux) = s.γ; massRow(s) = [0 => 1.0]
Cascade(name, levels; entropyTol=Inf) = Cascade(name, levels, [massRow(l) for l in levels], entropyTol)

"One forward-Euler step of the cascade: returns v and the level of every cell."
function cascadeEuler(u, dt, s::Cascade, h, bc)
    N = length(u); U = pad(u, bc); periodic = bc === :periodic; nL = length(s.levels)
    Gs = [interfaceFluxes(U, l, N) for l in s.levels]
    γd = [Dict(γ) for γ in s.γs]; reach = maximum(abs(k) for γ in s.γs for (k, _) in γ)
    hasMass = any(γ -> γ != [0 => 1.0], s.γs)
    lev = ones(Int, N)
    levAt(j) = periodic ? lev[mod1(j, N)] : (1 <= j <= N ? lev[j] : 1)
    while true
        Gi = [Gs[max(levAt(j), levAt(j + 1))][j+1] for j in 0:N]
        R = -(Gi[2:N+1] .- Gi[1:N]) ./ h
        if hasMass
            I_, J_, V_ = Int[], Int[], Float64[]
            for i in 1:N
                off = 0.0
                for k in -reach:reach
                    k == 0 && continue
                    j = periodic ? mod1(i + k, N) : i + k
                    1 <= j <= N || continue
                    w = get(γd[max(lev[i], lev[j])], k, 0.0)
                    iszero(w) && continue
                    push!(I_, i); push!(J_, j); push!(V_, w); off += w
                end
                push!(I_, i); push!(J_, i); push!(V_, 1 - off)
            end
            R = sparse(I_, J_, V_, N, N) \ R
        end
        v = u .+ dt .* R
        bad = troubled(v, U, N)
        if isfinite(s.entropyTol)   # only the linear (central OPT) levels can hold an expansion shock
            linear = [s.levels[l] isa LinearFlux for l in lev]
            bad .|= linear .& (entropyProduction(U, R, schemes["central FD4 (OPT5 Dirac)"], h, N) .>
                [max(s.entropyTol * abs(U[NG+i+1] - U[NG+i-1])^3 / h, 1e-2) for i in 1:N])
        end
        move = bad .& (lev .< nL)
        any(move) || return v, lev
        lev[move] .+= 1
    end
end

cascD = Cascade("cascade, Dirac (OPT5 → OPT3 → Godunov)",
    [schemes["central FD4 (OPT5 Dirac)"], schemes["central FD2 (OPT3 Dirac)"], godunovS]; entropyTol=1e-2)
cascH = Cascade("cascade, hat (OPT5 → OPT3 → Godunov)",
    [schemes["OPT5 hat"], schemes["OPT3 hat"], godunovS]; entropyTol=1e-2)
casc4D = Cascade("cascade, Dirac (OPT5 → OPT3 → van Leer → Godunov)",
    [schemes["central FD4 (OPT5 Dirac)"], schemes["central FD2 (OPT3 Dirac)"], vlG, godunovS]; entropyTol=1e-2)
casc4H = Cascade("cascade, hat (OPT5 → OPT3 → van Leer → Godunov)",
    [schemes["OPT5 hat"], schemes["OPT3 hat"], vlG, godunovS]; entropyTol=1e-2)
cascades = (cascD, cascH, casc4D, casc4H)
"Share of the flagged cell-stages on each fallback level (2, 3, ...)."
levelShare(r, nL) = (n = max(length(r.levels), 1); [count(==(L), r.levels) / n for L in 2:nL])
nLevels(s) = s isa Cascade ? length(s.levels) : 2
shareString(s, r) = join(("$(round(100v, digits=1)) %" for v in levelShare(r, nLevels(s))), " / ")

# %% [markdown]
# ### The four test problems
#
# Riemann problem of §3 ($2 \,|\, 1$), transonic rarefaction and transonic shock of §8.
# Each is run with the cascade and, for comparison, with the single drop to van Leer (§8).

# %%
@printf("%-52s %-12s %14s %6s %9s %9s   %s\n", "scheme", "problem", "x_s / L1", "width", "max", "min", "flagged cell-stages per fallback level")
problems = [
    ("Riemann 2|1", 800, x -> x < x0 ? 2.0 : 1.0, (2.0, 1.0), T),
    ("shock 1|-½", 800, x -> x < x0s ? uLs : uRs, (uLs, uRs), Tsh),
    ("rarefaction", 400, x -> x < x0r ? -1.0 : 1.0, (-1.0, 1.0), Tr),
]
cres = Dict{Any,Any}()
for s in (cascades..., moodG), (pname, N, init, bc, Tp) in problems
    local h, x, u0, r
    h, x = grid(N); u0 = init.(x)
    cres[(s.name, pname)] = r = solveMOOD(s, u0, h, Tp, bc; record=true)
    uLp, uRp = bc
    if pname == "rarefaction"
        q = h * sum(abs, r.u .- rarefaction.(x)); w = 0
    else
        q = (pname == "Riemann 2|1" ? x0 : x0s) + h * (sum(r.u) - sum(u0)) / (uLp - uRp)
        w = count(v -> 0.05 < (v - uRp) / (uLp - uRp) < 0.95, r.u)
    end
    cres[(s.name, pname, :q)] = q; cres[(s.name, pname, :w)] = w
    @printf("%-52s %-12s %14.10f %6d %9.5f %9.5f   %s\n", s.name, pname, q, w, maximum(r.u), minimum(r.u), shareString(s, r))
end

# %%
for s in cascades
    u = cres[(s.name, "Riemann 2|1")].u
    check("$(s.name), Riemann 2|1: exact position, no oscillation",
        abs(cres[(s.name, "Riemann 2|1", :q)] - xsExact) < 1e-12 && TV(u) <= 1 + 1e-3)
    u = cres[(s.name, "shock 1|-½")].u
    check("$(s.name), transonic shock: exact position, no oscillation",
        abs(cres[(s.name, "shock 1|-½", :q)] - xsS) < 1e-12 && maximum(u) <= uLs + 1e-3 && minimum(u) >= uRs - 1e-3)
    check("$(s.name), transonic rarefaction: fan opened (L1 < 0.02)", cres[(s.name, "rarefaction", :q)] < 0.02)
end
for s in (cascD, cascH)
    check("finding — $(s.name): most troubled cells end at Godunov (> 70 % on the Riemann problem), shock 9 nodes wide (§8 fallback: 2)",
        levelShare(cres[(s.name, "Riemann 2|1")], 3)[2] > 0.7 && cres[(s.name, "Riemann 2|1", :w)] >= 3 * cres[(moodG.name, "Riemann 2|1", :w)])
end
for s in (casc4D, casc4H)
    check("$(s.name): shock 2 nodes, fan L1 < 2·10⁻³ (as sharp/accurate as the §8 fallback), Godunov level never used",
        cres[(s.name, "Riemann 2|1", :w)] <= 2 && cres[(s.name, "rarefaction", :q)] < 2e-3 &&
        all(p -> levelShare(cres[(s.name, p)], 4)[3] == 0, ("Riemann 2|1", "shock 1|-½", "rarefaction")))
end

# %% [markdown]
# ### Smooth wave with sign changes: convergence and coarse grids
#
# The wave of §8 at $T = 0.1$. On fine grids no cell is flagged and every variant *is* OPT5.
# On the coarse grids the variants differ: the 3-level cascade loses accuracy to the
# Godunov level. The 4-level cascade (which tries OPT3 first) beats the §8 fallback at
# N = 80 with the Dirac recipe; with the hat it is ≈ 15 % worse there (the hat's §8 fallback
# is already close to plain OPT5 at N = 80).

# %%
eC = Dict{String,Vector{Float64}}(); flagsC = Dict{String,Vector{Int}}()
for s in cascades
    eC[s.name] = map(Ns) do N
        local h, x, r
        h, x = grid(N)
        r = solveMOOD(s, u0w.(x), h, Tw, :periodic; dtOf=dtSmooth(h)); push!(get!(flagsC, s.name, Int[]), r.nflag)
        h * sum(abs, r.u .- exactW.(x, Tw))
    end
end
@printf("%-52s %s   %s\n", "scheme", join((lpad("N=$N", 9) for N in Ns)), "orders")
for (n, e) in [(cascD.name, eC[cascD.name]), (casc4D.name, eC[casc4D.name]), (moodG.name, eW[moodG.name]),
               (cascH.name, eC[cascH.name]), (casc4H.name, eC[casc4H.name]), (moodGhat.name, eW[moodGhat.name])]
    @printf("%-52s %s   %s\n", n, join((@sprintf("%9.2e", v) for v in e)), join((@sprintf("%5.2f", o) for o in order(e)), " "))
end
for (n, f) in flagsC; println("troubled cell-stages per N, $n: ", f); end

# %%
for s in cascades
    check("$(s.name): order 4 between the finest grids, no flag for N ≥ 320",
        abs(order(eC[s.name])[end] - 4) < 0.15 && all(==(0), flagsC[s.name][4:end]))
end
check("finding — OPT5 → OPT3 → Godunov: larger error than the §8 van Leer fallback on the coarsest grid (Dirac and hat)",
    eC[cascD.name][1] > eW[moodG.name][1] && eC[cascH.name][1] > eW[moodGhat.name][1])
check("OPT5 → OPT3 → van Leer → Godunov: smaller error than the §8 fallback at N = 80 (Dirac), within 25 % of it (hat)",
    eC[casc4D.name][2] < eW[moodG.name][2] && eC[casc4H.name][2] < 1.25eW[moodGhat.name][2])

# %% [markdown]
# ### After breaking: which level, where
#
# $T = 0.45$, $N = 200$. Space–time map of the cells below OPT5, by level.

# %%
h, x = grid(Nb8)
rc = solveMOOD(cascD, u0w.(x), h, Tb8, :periodic; record=true)
rc4 = solveMOOD(casc4D, u0w.(x), h, Tb8, :periodic; record=true)
for (s, r) in ((cascD, rc), (casc4D, rc4), (moodG, rb8))
    @printf("%-52s TV = %.4f (reference %.4f), max |u − u_ref| away from the shock = %.1e, levels: %s\n",
        s.name, TV(r.u), TV(uref8), maximum(abs.(r.u .- uref8avg)[away]), shareString(s, r))
end
check("both cascades after breaking: no oscillation (TV ≤ TV(reference))", TV(rc.u) <= TV(uref8) && TV(rc4.u) <= TV(uref8))
"Mean share of the domain below OPT5 per time step after t₀."
function flaggedShare(r, t₀, N)
    ts = unique(last.(r.flags)); after = filter(>(t₀), ts)
    isempty(after) ? 0.0 : count(f -> f[2] > t₀, r.flags) / (length(after) * N)
end
fs3 = flaggedShare(rc, 0.2, Nb8); fs4 = flaggedShare(rc4, 0.2, Nb8)
@printf("share of the domain below OPT5 per step for t > 0.2: 3-level %.0f %%, 4-level %.0f %%\n", 100fs3, 100fs4)
check("finding — domino effect: the 3-level cascade puts > 50 % of the domain below OPT5 after breaking, the 4-level < 15 %",
    fs3 > 0.5 && fs4 < 0.15)
check("4-level cascade after breaking: |u − u_ref| < 10⁻³ away from the shock (3-level: > 5·10⁻³, Godunov diffusion)",
    maximum(abs.(rc4.u .- uref8avg)[away]) < 1e-3 && maximum(abs.(rc.u .- uref8avg)[away]) > 5e-3)

# %%
fig = Figure(size=(1100, 400))
ax1 = Axis(fig[1, 1], xlabel="x", ylabel="u", title="T = 0.45, N = 200 (zoom on the shock)", xgridvisible=false, ygridvisible=false,
    limits=((0.5, 0.75), (-0.7, 1.15)))
lines!(ax1, xfine, uref8, color=INK, linewidth=2, label="reference (N = 3200)")
scatterlines!(ax1, x, rc.u, color=C1, linewidth=2, markersize=8, marker=:circle, label="OPT5 → OPT3 → Godunov")
scatterlines!(ax1, x, rc4.u, color=C3, linewidth=2, markersize=8, marker=:utriangle, label="OPT5 → OPT3 → van Leer → Godunov")
axislegend(ax1, position=:lb, framevisible=false, labelsize=11)
for (col, r, lv, ttl) in ((2, rc, ((2, C2, "OPT3"), (3, C1, "Godunov")), "OPT5 → OPT3 → Godunov"),
                          (3, rc4, ((2, C2, "OPT3"), (3, C3, "van Leer"), (4, C1, "Godunov")), "OPT5 → OPT3 → van Leer → Godunov"))
    ax = Axis(fig[1, col], xlabel="x", ylabel="t", title=ttl, xgridvisible=false, ygridvisible=false, limits=((0.3, 0.8), (0, Tb8)))
    for (L, c, lab) in lv
        sel = r.levels .== L
        any(sel) && scatter!(ax, x[first.(r.flags[sel])], last.(r.flags[sel]), color=c, markersize=3, label=lab)
    end
    hlines!(ax, [1 / 2π], color=INK, linestyle=:dash, linewidth=1)
    axislegend(ax, position=:lt, framevisible=false, markersize=8)
end
Label(fig[0, 2:3], "cells below OPT5, by level (dashed: breaking time 1/2π)", fontsize=13)
fig

# %% [markdown]
# ## Summary
#
# | scheme | where it comes from | conservative | shock | smooth order |
# |---|---|---|---|---|
# | upwind, non-conservative | OPT upwind stencil on $u\,u_x$ | no | **wrong position** (speed ≈ 1.44 instead of 1.5) | 1 |
# | upwind, conservative | OPT upwind stencil on $F_j$ | yes | right, smeared (≈ 9 nodes) | 1 |
# | van Leer | φ-blend of OPT upwind and central stencils | yes | right, sharp (2 nodes), no new extrema | 2 |
# | 2nd-order upwind, FD2, FD4 | OPT Dirac stencils | yes | oscillates | 2, 2, 4 |
# | OPT3 / OPT5 hat | OPT recipes (mass matrix Γ) | yes | oscillates | 2 / 4, ≈ 2× smaller error than FD |
# | van Leer-limited OPT5 | φ-blend of OPT upwind and OPT5 Dirac | yes | right, slight undershoot | 2 |
# | **OPT5 Dirac / hat + MOOD** | OPT5 recipe; van Leer only in troubled cells (hat: Γ lumped there) | yes | **right, sharp (2 nodes), no oscillation** | **4** |
#
# With sign changes (§8):
#
# | scheme | transonic rarefaction (−1 \| 1) | transonic shock (1 \| −½) | smooth order |
# |---|---|---|---|
# | Murman–Roe (OPT upwind by the sign of $a_{i+1/2}$) | **expansion shock** (entropy violated) | right | – |
# | Godunov | fan, L¹ 1.3·10⁻² | right, 2 nodes | 1 |
# | van Leer (Godunov) | fan, L¹ 1.3·10⁻³ | right, 2 nodes | 2 |
# | OPT5 (no limiting) | expansion shock | oscillates, blows up at N = 800 | 4 |
# | OPT5 + MOOD, maximum-principle check only | **expansion shock** | right, 2 nodes | 4 |
# | **OPT5 Dirac / hat + MOOD + entropy check** | **fan**, L¹ 1.4·10⁻³ | **right, 2 nodes** | **4** |
#
# Cascades (§9), Dirac recipe; the hat behaves the same:
#
# | cascade | Riemann 2 \| 1 | rarefaction L¹ | after breaking, error away from the shock | smooth order |
# |---|---|---|---|---|
# | OPT5 → van Leer (§8) | 2 nodes | 1.4·10⁻³ | 3.4·10⁻⁴ | 4 |
# | OPT5 → OPT3 → Godunov | 9 nodes; domino effect: most of the domain drops to Godunov | 8.4·10⁻³ | 7.8·10⁻³ | 4 |
# | **OPT5 → OPT3 → van Leer → Godunov** | **2 nodes** (Godunov never used) | **1.5·10⁻³** | **2.7·10⁻⁴** | **4**, best at N = 80 (Dirac) |
#
# So the answer is yes, with a nonlinear switch on top of the linear recipe. The OPT
# engine derives the upwind and central stencils that van Leer blends, and any OPT
# stencil applied to nodal fluxes is conservative. A limiter applied everywhere (§6)
# caps the order at 2. The a-posteriori switch of §7 lowers the order only in the cells
# at the shock. Before the wave breaks no cell is flagged, so the scheme *is* OPT5
# (4th order, and with the hat the error is ≈ 2× smaller than FD4). At the shock it gives
# the van Leer front: exact position, 2 nodes wide, no oscillation. With the hat recipe the
# switch also acts on the mass matrix Γ (symmetric lumping, to stay conservative).
#
# With sign changes (§8), the fallback becomes the Godunov-based van Leer flux. The
# detector also needs an entropy check, because a stationary expansion shock is invisible
# to the maximum principle.
#
# A cascade through the OPT recipes (§9) only helps if a *limited* 2nd-order level sits
# before Godunov. OPT3 is linear, so it fails at a discontinuity just like OPT5. A Godunov
# cell next to a central OPT cell also starts a domino effect through the
# maximum-principle check.
# OPT5 → OPT3 → van Leer → Godunov is then the most accurate variant on coarse grids,
# with Godunov left as a safety net.
#
# Not done here: 2-D/3-D, and other convex fluxes.

# %%
summary()
