# %% [markdown]
# # giacOPT 8 — Stokes flow on a staggered grid with OPT recipes
#
# $$\nabla\cdot\boldsymbol\sigma = \mathbf g,\qquad \nabla\cdot\mathbf v = 0,\qquad
# \boldsymbol\sigma = -p\,\mathbf I + \eta\,(\nabla\mathbf v + \nabla\mathbf v^T)$$
#
# The OPT engine builds recipes on one collocated lattice: every field of a `FluxPDE` is
# reconstructed from the same stencil nodes. A staggered (MAC) grid fits in that frame if the
# lattice is the **fine lattice of spacing h/2**: $v_x$ lives on (even, odd) indices, $v_y$ on
# (odd, even), $p$ on (odd, odd). Each term of the Stokes equations involves one field, so each
# term gets its own recipe, reconstructed from the nodes of that field only: offsets
# $0, \pm2, \pm4$ along a direction where the field is co-located with the row node, $\pm1, \pm3$
# where it is staggered (`Segment1D` with those node offsets). The test function is a Dirac
# (finite differences) or the hat of width $h$ (`hat(2)` in fine units). $K = 2$ or $4$ is the
# target order.
#
# The solver (`dev/giacOPT/lib/StaggeredStokes.jl`) assembles the recipes into one sparse
# saddle-point matrix:
# * **Boundaries are stencil nodes, not ghosts.** No-slip walls give known nodal values;
#   free-slip walls and free surfaces add unknown nodes on the boundary line. Near a
#   boundary each term is reconstructed from the nearest available nodes (one-sided stencil).
# * **Traction-free sides are natural conditions.** With the hat, a row whose test function
#   reaches a traction-free side has it clipped there, so $-\langle\partial W,\Phi\rangle$
#   carries no boundary term, as in FEM. With the Dirac, the boundary node gets the strong row
#   $\Phi\cdot\mathbf n = 0$.
# * **Topography by mapping.** A smooth map $(\hat x,\hat y)\to(x,y)$ turns $\nabla\cdot\boldsymbol\sigma = \mathbf g$
#   into a flux form in $(\hat x, \hat y)$ whose coefficients (products of $\eta$ and the metric
#   factors) are the OPT "materials" of the terms.
#
# Tests, all against exact solutions from
# [ExactFieldSolutions.jl](https://github.com/tduretz/ExactFieldSolutions.jl) except the last:
# 1. the recipes: Dirac $K = 2$ **is** the classical MAC scheme, Dirac $K = 4$ the 4th-order
#    staggered scheme, the hat adds the transverse weights $\gamma$;
# 2. Donea & Huerta (2003), no-slip walls; 3. SolKz (Zhong 1996), free-slip walls and a
#    viscosity varying by $10^6$; 4. Donea on a mapped grid (curved top);
# 5. a free surface with a Gaussian topography (no exact solution: self-convergence, and
#    comparison with FEM).

# %%
include("nbsetup.jl")
using SparseArrays, ExactFieldSolutions
include(joinpath(REPO, "dev", "giacOPT", "lib", "StaggeredStokes.jl"))
C1, C2, C3, C4 = colorant"#257de0", colorant"#f47230", colorant"#00b894", colorant"#f2a600"
INK = colorant"#3d3d3d"; NEUTRAL = colorant"#e8e8e8"
divc = cgrad([colorant"#b8501e", colorant"#f47230", NEUTRAL, colorant"#257de0", colorant"#0f4a96"])
seqc = cgrad([colorant"#cce3fd", colorant"#519ced", colorant"#1757ac", colorant"#0e3d7e"])
order(e) = [log2(e[i] / e[i+1]) for i in 1:length(e)-1]
fmt(v) = join((@sprintf("%9.2e", x) for x in v))
fmto(v) = join((@sprintf("%5.2f", x) for x in v), " ")
schemes = [(2, :dirac, "Dirac, K = 2 (MAC)"), (2, :hat, "hat, K = 2"), (4, :dirac, "Dirac, K = 4"), (4, :hat, "hat, K = 4")]
scol = Dict(zip(schemes, (C1, C2, C3, C4))); smark = Dict(zip(schemes, (:circle, :rect, :utriangle, :diamond)))

# %% [markdown]
# ## 1. The recipes
#
# `numRecipe(kind, s, D, nx, ny, cx, cy, W)` builds, with GiacOPT, the term $\partial_s(m\,\partial_D u)$
# (or $m\,\partial_D u$ for `kind = :rem`) reconstructed from the node offsets `nx` × `ny`, and returns
# the weights of the nodal values of $u$ and of the material $m$. With $m \equiv 1$ the weights
# sum to the stencil below (fine units; divide by $h_f^k = (h/2)^k$ for $k$ derivatives).

# %%
stencilOf(kind, s, D, nx, ny, W) = Dict(db => sum(q for (_, _, q) in ws) for (db, ws) in numRecipe(kind, s, D, nx, ny, nothing, nothing, W))
γ3 = Dict(-2 => Q(1, 12), 0 => Q(5, 6), 2 => Q(1, 12))
tensorγ(d) = Dict((i, j) => c * g for ((i, _), c) in d for (j, g) in γ3)
mac = Dict(
    "∂x(∂x vx) at vx"   => ((:flux, 1, 1, [-2, 0, 2], [-2, 0, 2]), Dict((-2, 0) => Q(1, 4), (0, 0) => Q(-1, 2), (2, 0) => Q(1, 4))),
    "∂y(∂x vy) at vx"   => ((:flux, 2, 1, [-1, 1], [-1, 1]), Dict((-1, -1) => Q(1, 4), (1, -1) => Q(-1, 4), (-1, 1) => Q(-1, 4), (1, 1) => Q(1, 4))),
    "∂x p at vx"        => ((:flux, 1, 0, [-1, 1], [-2, 0, 2]), Dict((-1, 0) => Q(-1, 2), (1, 0) => Q(1, 2))),
    "∂x vx at p"        => ((:rem, 0, 1, [-1, 1], [-2, 0, 2]), Dict((-1, 0) => Q(-1, 2), (1, 0) => Q(1, 2))))
for (name, (args, expected)) in sort(collect(mac))
    d = stencilOf(args..., :dirac)
    println(rpad(name, 18), sort(collect(d)))
    check("Dirac K = 2, $name: the MAC stencil", d == expected)
end
d4 = stencilOf(:flux, 1, 0, [-3, -1, 1, 3], [-4, -2, 0, 2, 4], :dirac)
println("Dirac K = 4, ∂x p at vx: ", sort(collect(d4)), "   (× 2/h: (1, -27, 27, -1)/24)")
check("Dirac K = 4, ∂x p: the 4th-order staggered stencil (1, −27, 27, −1)/(24h)",
    d4 == Dict((-3, 0) => Q(1, 48), (-1, 0) => Q(-9, 16), (1, 0) => Q(9, 16), (3, 0) => Q(-1, 48)))
for (name, (args, expected)) in sort(collect(mac))
    args[4] == [-1, 1] && args[5] == [-1, 1] && continue     # the cross term has no transverse direction
    check("hat K = 2, $name: 4 × (MAC stencil ⊗ γ), γ = (1/12, 5/6, 1/12) across",
        stencilOf(args..., :hat) == Dict(k => 4v for (k, v) in tensorγ(expected)))
end
Γhat = stencilOf(:rem, 0, 0, [-2, 0, 2], [-2, 0, 2], :hat)
check("hat K = 2: force mass Γ = 4 γ ⊗ γ", Γhat == Dict((i, j) => 4 * γ3[i] * γ3[j] for i in (-2, 0, 2), j in (-2, 0, 2)))
check("hat K = 2, cross term ∂y(∂x vy): 4 × MAC (no transverse direction)",
    stencilOf(mac["∂y(∂x vy) at vx"][1]..., :hat) == Dict(k => 4v for (k, v) in mac["∂y(∂x vy) at vx"][2]))

# %% [markdown]
# The factor 4 is $\int W\,dx\int W\,dy$ of the hat in fine units; it multiplies every term of
# the row, the force included, so it cancels. So the hat scheme is the MAC scheme with every
# term averaged across its derivative direction with $\gamma$, and with the force averaged with
# $\gamma\otimes\gamma$, the same structure as the OPT3 recipes of notebook 7.
#
# ## 2. Exact solutions and their conventions
#
# Checked numerically (4th-order finite differences of the exact fields):
# * Donea & Huerta: $\eta = 1$, $\mathbf v = 0$ on the boundary of the unit square, the source `s` is
#   $-\nabla\cdot\boldsymbol\sigma$;
# * SolKz: $\eta = e^{2By}$ ($B = 6.9$, so $\eta$ goes from 1 to $\approx 10^6$),
#   $\nabla\cdot\boldsymbol\sigma = \rho\,\hat{\mathbf y}$, free slip on all sides ($v_x = 0$ at
#   $x = 0, 1$, $v_y = 0$ at $y = 0, 1$).

# %%
fd(f, X, k; h=1e-4) = (e = k == 1 ? [h, 0.0] : [0.0, h]; (-f(X + 2e) + 8f(X + e) - 8f(X - e) + f(X - 2e)) / (12h))
function stokesResidual(V, P, η, X; h=1e-4)
    exx(Y) = fd(Z -> V(Z)[1], Y, 1; h); eyy(Y) = fd(Z -> V(Z)[2], Y, 2; h)
    exy(Y) = (fd(Z -> V(Z)[1], Y, 2; h) + fd(Z -> V(Z)[2], Y, 1; h)) / 2
    sxx(Y) = 2η(Y) * exx(Y) - P(Y); syy(Y) = 2η(Y) * eyy(Y) - P(Y); sxy(Y) = 2η(Y) * exy(Y)
    (exx(X) + eyy(X), fd(sxx, X, 1; h=1e-3) + fd(sxy, X, 2; h=1e-3), fd(sxy, X, 1; h=1e-3) + fd(syy, X, 2; h=1e-3))
end
for X in ([0.3, 0.7], [0.61, 0.2])
    S = Stokes2D_Donea2003(X)
    dv, rx, ry = stokesResidual(Y -> Stokes2D_Donea2003(Y).V, Y -> Stokes2D_Donea2003(Y).p, Y -> 1.0, X)
    check("Donea at $X: ∇·v = 0, ∇·σ = −s", abs(dv) < 1e-9 && abs(rx + S.s[1]) < 1e-6 && abs(ry + S.s[2]) < 1e-6)
    K = Stokes2D_SolKz_Zhong1996(X)
    dv, rx, ry = stokesResidual(Y -> Stokes2D_SolKz_Zhong1996(Y).V, Y -> Stokes2D_SolKz_Zhong1996(Y).p, Y -> Stokes2D_SolKz_Zhong1996(Y).η, X)
    check("SolKz at $X: ∇·v = 0, ∇·σ = ρ ŷ", abs(dv) < 1e-9 && abs(rx) < 1e-6 && abs(ry - K.ρ) < 1e-6 * max(1, abs(K.ρ)))
end
check("SolKz: v·n = 0 on the four sides",
    maximum(abs, [Stokes2D_SolKz_Zhong1996([x, 0.37]).V[1] for x in (0.0, 1.0)]) < 1e-12 &&
    maximum(abs, [Stokes2D_SolKz_Zhong1996([0.37, y]).V[2] for y in (0.0, 1.0)]) < 1e-12)
donea = StokesProblem(name="Donea & Huerta (2003)", exact=(x, y) -> (s = Stokes2D_Donea2003([x, y]); (s.V[1], s.V[2], s.p)),
    g=(x, y) -> (s = Stokes2D_Donea2003([x, y]); (-s.s[1], -s.s[2])), bc=(:noslip, :noslip, :noslip, :noslip))
solkz = StokesProblem(name="SolKz (Zhong 1996)", exact=(x, y) -> (s = Stokes2D_SolKz_Zhong1996([x, y]); (s.V[1], s.V[2], s.p)),
    eta=(x, y) -> Stokes2D_SolKz_Zhong1996([x, y]).η, g=(x, y) -> (0.0, Stokes2D_SolKz_Zhong1996([x, y]).ρ),
    bc=(:freeslip, :freeslip, :freeslip, :freeslip));

# %% [markdown]
# ## 3. Convergence: Donea & Huerta (no slip) and SolKz (free slip)
#
# $N \times N$ cells, $N = 16 \ldots 128$. Errors: $L^1 = h^2\sum|e|$ over the unknown nodes of
# each field; the pressure with its mean removed (the mean pressure is fixed by a Lagrange
# multiplier when no side is a free surface).

# %%
Ns = [16, 32, 64, 128]
conv = Dict{Tuple{String,Int,Symbol},Vector{NamedTuple}}(); keep = Dict{Tuple{String,Int,Symbol},Any}()
for pb in (donea, solkz), (K, W, _) in schemes
    t = @elapsed conv[(pb.name, K, W)] = map(Ns) do N
        r = solveStokes(pb, N, N; K=K, W=W)
        N == 64 && (keep[(pb.name, K, W)] = r)
        stokesErrors(r)
    end
    @printf("%-22s K=%d %-6s %5.1f s  (%d recipes in the cache)\n", pb.name, K, W, t, length(RECIPES))
end
for pb in (donea, solkz)
    println("\n", pb.name, "   L1 errors for N = ", Ns, ", then orders")
    for (K, W, label) in schemes, f in (:vx, :vy, :p)
        e = [getfield(x, f) for x in conv[(pb.name, K, W)]]
        @printf("  %-20s %-2s %s   %s\n", label, f, fmt(e), fmto(order(e)))
    end
end

# %%
for pb in (donea, solkz), (K, W, label) in schemes
    o = [order([getfield(x, f) for x in conv[(pb.name, K, W)]])[end] for f in (:vx, :vy, :p)]
    lim = K == 2 ? 1.9 : 3.6
    check("$(pb.name), $label: order ≥ $lim for vx, vy and p (last two grids)", all(>=(lim), o))
end
for pb in (donea, solkz), f in (:vx, :vy, :p)
    e2 = getfield(conv[(pb.name, 2, :hat)][end], f); e4 = getfield(conv[(pb.name, 4, :hat)][end], f)
    @printf("%-22s %-2s at N = 128: K = 2 / K = 4 error ratio (hat) %6.0f\n", pb.name, f, e2 / e4)
    check("$(pb.name), $f at N = 128: K = 4 more accurate than K = 2 by more than 30× (hat)", e4 < e2 / 30)
end

# %%
fig = Figure(size=(1150, 700))
for (row, pb) in enumerate((donea, solkz)), (col, f) in enumerate((:vx, :vy, :p))
    ax = Axis(fig[row, col], xscale=log10, yscale=log10, xlabel="h", ylabel=col == 1 ? "L¹ error" : "",
        title="$(pb.name): $f", xgridvisible=false, ygridvisible=false, xticks=([1/128, 1/64, 1/32, 1/16], ["1/128", "1/64", "1/32", "1/16"]))
    hs = 1 ./ Ns
    for s in schemes
        e = [getfield(x, f) for x in conv[(pb.name, s[1], s[2])]]
        scatterlines!(ax, hs, e, color=scol[s], marker=smark[s], markersize=10, linewidth=2, label=s[3])
    end
    for (k, e0) in ((2, getfield(conv[(pb.name, 2, :hat)][1], f) * 2.5), (4, getfield(conv[(pb.name, 4, :hat)][1], f) / 3))
        lines!(ax, hs, e0 .* (hs ./ hs[1]) .^ k, color=INK, linestyle=:dash, linewidth=1)
        text!(ax, hs[end], e0 * (hs[end] / hs[1])^k, text="h$(k == 2 ? "²" : "⁴")", color=INK, align=(:right, :top), fontsize=13)
    end
end
Legend(fig[3, 1:3], fig.content[1], orientation=:horizontal, framevisible=false)
fig

# %% [markdown]
# Both test functions converge at the target order, for the velocity and for the pressure,
# with the one-sided boundary stencils: no ghost values and no loss of order at the walls.
# At equal $K$ the hat and Dirac errors are close; the hat is more accurate for SolKz's
# pressure.
#
# Fields and errors at $N = 64$ (hat; error = numerical − exact, at the nodes of each field):

# %%
function fieldFigure(pb, rows)
    fig = Figure(size=(1150, 330 * (1 + length(rows))))
    r0 = keep[(pb.name, rows[1]...)]
    for (col, f) in enumerate((:vx, :vy, :p))
        L = latticeField(r0, f)
        m = maximum(abs, L.num); positive = minimum(L.num) >= -1e-3m
        ax = Axis(fig[1, 2col-1], title="$f (hat, K = $(rows[1][1]), N = 64)", aspect=DataAspect(), xlabel="x", ylabel="y")
        hm = heatmap!(ax, L.x, L.y, L.num, colormap=positive ? seqc : divc, colorrange=positive ? (minimum(L.num), m) : (-m, m))
        Colorbar(fig[1, 2col], hm, width=10)
        for (i, (K, W)) in enumerate(rows)
            L = latticeField(keep[(pb.name, K, W)], f); e = L.num .- L.exact; me = maximum(abs, e)
            ax = Axis(fig[1+i, 2col-1], title="error of $f ($W, K = $K)", aspect=DataAspect(), xlabel="x", ylabel="y")
            hm = heatmap!(ax, L.x, L.y, e, colormap=divc, colorrange=(-me, me))
            Colorbar(fig[1+i, 2col], hm, width=10, tickformat=v -> [@sprintf("%.0e", x) for x in v])
        end
    end
    Label(fig[0, 1:6], pb.name, fontsize=18, font=:bold)
    fig
end
fieldFigure(donea, [(2, :hat), (4, :hat)])

# %%
fieldFigure(solkz, [(2, :hat), (4, :hat)])

# %% [markdown]
# Donea's errors are smooth, global modes: the error is not concentrated at the walls. In
# SolKz the viscosity grows by $10^6$ from bottom to top, so the velocity is confined to the
# bottom and the pressure (and its error) to the top layer, where the strong viscous stresses
# are carried.
#
# ## 4. A mapped grid, and how many nodes a term needs
#
# Donea's solution is defined everywhere, so it can be computed on a domain with a curved
# top, $y = \hat y\,(1 + h(\hat x))$, $h = 0.3\,e^{-(\hat x - 1/2)^2/0.04}$, with the exact velocity
# imposed on all sides. With $J = \partial y/\partial\hat y$, $a = \partial\hat y/\partial x$,
# $c = \partial\hat y/\partial y$ ($Jc = 1$), the $x$-momentum equation in flux form reads
#
# $$\partial_{\hat x}\big[J\sigma_{xx}\big] + \partial_{\hat y}\big[J(a\,\sigma_{xx} + c\,\sigma_{xy})\big] = J g_x,
# \qquad \partial_x = \partial_{\hat x} + a\,\partial_{\hat y},\ \ \partial_y = c\,\partial_{\hat y},$$
#
# so it contains terms such as $\partial_{\hat y}(\eta a\,\partial_{\hat y} v_y)$: a **second** derivative
# of $v_y$ along a direction where $v_y$ is staggered from the $v_x$ row. Two staggered nodes
# reconstruct $v_y$ linearly along $\hat y$: that term is lost entirely. The solver therefore
# chooses the number of nodes per direction from the number of derivatives $q$ along it:
# symmetric stencils of $n$ nodes give order $n - q + [q\ \text{even}]$ co-located (odd $n$) and
# $n - q + [q\ \text{odd}]$ staggered (even $n$), so it takes the smallest $n$ that reaches $K$, and
# never fewer than the OPT default ($K+1$ co-located, $K$ staggered). On a Cartesian grid
# $q \le 1$ along every staggered direction, so nothing changes there.

# %%
function bumpMap(A; σ=0.2, x0=0.5)
    h(x) = A * exp(-(x - x0)^2 / σ^2); dh(x) = -2(x - x0) / σ^2 * h(x)
    (x̂, ŷ) -> (J = 1 + h(x̂); (x̂, ŷ * J, J, -ŷ * dh(x̂) / J, 1 / J))
end
doneaMapped = StokesProblem(name="Donea, mapped grid", geometry=bumpMap(0.3), exact=donea.exact, g=donea.g,
    bc=(:exact, :exact, :exact, :exact))
Nm = [16, 32, 64]
for (K, W, label) in schemes, qr in (true, false)
    es = [stokesErrors(solveStokes(doneaMapped, N, N; K=K, W=W, qrule=qr)) for N in Nm]
    ev = [x.vx for x in es]; ep = [x.p for x in es]
    @printf("%-20s %-28s vx %s (%s)   p %s (%s)\n", label, qr ? "nodes from q" : "OPT default node counts",
        fmt(ev), fmto(order(ev)), fmt(ep), fmto(order(ep)))
    if qr
        check("mapped grid, $label: order ≥ $(K == 2 ? 1.9 : 3.8) for vx and p", minimum(vcat(order(ev), order(ep))[[2, 4]]) >= (K == 2 ? 1.9 : 3.8))
    elseif K == 2
        check("finding — mapped grid, $label with the OPT default node counts: no convergence (vx error at N = 64 > 0.5 × N = 16)", ev[end] > ev[1] / 2)
    else
        check("finding — mapped grid, $label with the OPT default node counts: only ≈ 2nd order", order(ev)[end] < 3)
    end
end

# %% [markdown]
# ## 5. A note on the linear solver
#
# The matrix is a saddle-point matrix (zero blocks for $p$ and for the multiplier). UMFPACK's
# default *threshold* pivoting fails on some of them: for the hat with $K = 4$ the residual of
# the computed solution is $10^{8}$ for $N = 28$–$36$ while the matrix is well conditioned
# ($\sigma_{\min}/\sigma_{\max} \approx 2\cdot10^{-5}$; a dense LU gives $10^{-12}$). With full partial
# pivoting (pivot tolerance 1) it is robust; the solver uses it and checks the residual. (A
# first version of the free-surface run looked asymmetric for the same reason.)

# %%
failsDefault = try
    solveStokes(donea, 32, 32; K=4, W=:hat, pivot=nothing); false
catch err
    println(sprint(showerror, err)); true
end
check("finding — UMFPACK default pivoting fails on the hat K = 4 Donea matrix at N = 32 (caught by the residual check)", failsDefault)
check("full partial pivoting solves it (error as for N = 16, 64)", stokesErrors(solveStokes(donea, 32, 32; K=4, W=:hat)).vx < 1e-7)

# %% [markdown]
# ## 6. Free surface with topography
#
# The model of `FullStaggeredGrid/scripts_2D_PT/Stokes2D_FSG_PT_v3_figure.jl`: $x \in [-3, 3]$,
# bottom at $y = -5$, free surface at $y = h(x) = e^{-x^2/0.25}$, $\eta = \rho = 1$, gravity
# $-1$ along $y$ ($\nabla\cdot\boldsymbol\sigma = (0, 1)$), no-slip on the sides and the bottom. Mapped
# grid: $y = \hat y\,(h + 5)/5 + h$ (the FSG mapping), so $J = (h + 5)/5$, $a = -h'(\hat y + 5)/(h + 5)$,
# $c = 1/J$. The top is $\hat y = 0$, a traction-free side: the hat rows touching it are clipped
# there; with the Dirac, the surface nodes carry $J\,\boldsymbol\sigma\cdot\nabla\hat y = 0$.
#
# **Hydrostatic check.** With a flat surface the solution is $\mathbf v = 0$, $p = -y$: every
# variant reproduces it to round-off.

# %%
function topoMap(A; σ=0.5, H=5.0)
    h(x) = A * exp(-x^2 / σ^2); dh(x) = -2x / σ^2 * h(x)
    (x̂, ŷ) -> (J = (h(x̂) + H) / H; (x̂, ŷ * J + h(x̂), J, -dh(x̂) * (ŷ + H) / (h(x̂) + H), 1 / J))
end
freeSurface(A) = StokesProblem(name="free surface", x0=-3.0, Lx=6.0, y0=-5.0, Ly=5.0, geometry=topoMap(A),
    g=(x, y) -> (0.0, 1.0), bc=(:noslip, :noslip, :noslip, :free))
for (K, W, label) in schemes
    local r = solveStokes(freeSurface(0.0), 11, 11; K=K, W=W)
    vmax = maximum(abs, [r.sol[k] for (k, nd) in enumerate(r.gr.nodes) if nd[1] !== :p])
    perr = maximum(abs(r.sol[k] + r.xy[I+1, J+1][2]) for (k, (f, I, J)) in enumerate(r.gr.nodes) if f === :p)
    check("flat free surface, $label: v = 0 and p = −y to round-off ($(@sprintf("%.0e", max(vmax, perr))))", max(vmax, perr) < 1e-11)
end

# %% [markdown]
# **Gaussian topography.** $N \times N$ cells with $N$ odd, so that a $v_y$ node sits on the
# crest ($x = 0$). Monitored: $v_y$ at the crest and $p$ at $(\hat x, \hat y) = (0, -2.5)$, i.e.
# $(x, y) = (0, -2)$; both are nodes of every grid with odd $N$. (Values sampled at "the first
# node above the bottom" or "the largest cell value" move with the grid; the lithostatic
# gradient alone then gives a first-order difference.) No exact solution: self-convergence
# from the differences between successive grids, $N \to 2N + 1$.

# %%
fs = freeSurface(1.0)
Nf = [17, 35, 71, 143]
fsRuns = Dict{Tuple{Int,Symbol,Int},Any}()
monitor(r) = (N = r.gr.Nx; (crest=r.sol[r.gr.id[:vy][N+1, 2N+1]], pmid=r.sol[r.gr.id[:p][N+1, N+1]]))
fsMon = Dict{Tuple{Int,Symbol},Vector{NamedTuple}}()
for (K, W, label) in schemes
    t = @elapsed fsMon[(K, W)] = map(Nf) do N
        local r = solveStokes(fs, N, N; K=K, W=W)
        N in (35, 71) && (fsRuns[(K, W, N)] = r)
        monitor(r)
    end
    @printf("%-20s %6.1f s   crest vy %s   p(0,-2) %s\n", label, t, join((@sprintf("%10.6f", m.crest) for m in fsMon[(K, W)])),
        join((@sprintf("%10.7f", m.pmid) for m in fsMon[(K, W)])))
end
succ(v) = [abs(v[i+1] - v[i]) for i in 1:length(v)-1]
ordS(d) = [log(d[i] / d[i+1]) / log(Nf[i+1] / Nf[i]) for i in 1:length(d)-1]
println("\nsuccessive differences |q(N) − q(2N+1)| for N = ", Nf[1:3], ", then orders")
for (K, W, label) in schemes, q in (:crest, :pmid)
    d = succ([getfield(m, q) for m in fsMon[(K, W)]])
    @printf("  %-20s %-6s %s   %s\n", label, q, fmt(d), fmto(ordS(d)))
end

# %%
for (K, W, label) in schemes
    o = ordS(succ([m.crest for m in fsMon[(K, W)]]))[end]
    check("free surface, $label: crest vy self-converges, order ≥ $(K == 2 ? 1.8 : 3.5) (last three grids)", o >= (K == 2 ? 1.8 : 3.5))
end
crest143 = [fsMon[(K, W)][end].crest for (K, W, _) in schemes]; p143 = [fsMon[(K, W)][end].pmid for (K, W, _) in schemes]
@printf("N = 143: crest vy in [%.6f, %.6f], p(0,-2) in [%.7f, %.7f]\n", extrema(crest143)..., extrema(p143)...)
check("free surface: the four variants agree at N = 143 (crest vy within 0.5 %, p(0,−2) within 1e-4 relative)",
    (maximum(crest143) - minimum(crest143)) < 0.005abs(crest143[1]) && (maximum(p143) - minimum(p143)) < 1e-4p143[1])
r71 = fsRuns[(4, :hat, 71)]; c71 = cellFields(r71)
check("free surface: vx antisymmetric and vy, p symmetric about x = 0 (to 1e-10)",
    maximum(abs, c71.vx .+ reverse(c71.vx, dims=1)) < 1e-10 && maximum(abs, c71.vy .- reverse(c71.vy, dims=1)) < 1e-10 &&
    maximum(abs, c71.p .- reverse(c71.p, dims=1)) < 1e-10)

# %% [markdown]
# The pressure at $(0, -2)$ with the hat and $K = 4$ does not settle like the rest: it drifts by
# $\approx 10^{-5}$ between $N = 71$ and $143$, at about first order, while the Dirac $K = 4$ value is
# fixed to $10^{-6}$ from $N = 71$. Suspect: the two top corners, where the free surface meets a
# no-slip wall and the stress is singular. Test: the same model with free-slip side walls
# (regular corners).

# %%
fsSlip = StokesProblem(name="free surface, free-slip sides", x0=-3.0, Lx=6.0, y0=-5.0, Ly=5.0, geometry=topoMap(1.0),
    g=(x, y) -> (0.0, 1.0), bc=(:freeslip, :freeslip, :noslip, :free))
pSlip = Dict(W => [monitor(solveStokes(fsSlip, N, N; K=4, W=W)).pmid for N in Nf[2:4]] for W in (:dirac, :hat))
for W in (:dirac, :hat)
    @printf("free-slip sides, %-5s K = 4: p(0,-2) = %s   successive differences %s\n", W,
        join((@sprintf("%.7f ", v) for v in pSlip[W])), fmt(succ(pSlip[W])))
end
dNo = Dict(W => abs(fsMon[(4, W)][4].pmid - fsMon[(4, W)][3].pmid) for W in (:dirac, :hat))
check("finding — no-slip sides: hat K = 4 p(0,−2) still moves by > 5e-6 from N = 71 to 143, Dirac K = 4 by < 1e-6",
    dNo[:hat] > 5e-6 && dNo[:dirac] < 1e-6)
check("free-slip sides (regular corners): hat and Dirac K = 4 agree on p(0,−2) to 1e-6 at N = 143",
    abs(pSlip[:hat][end] - pSlip[:dirac][end]) < 1e-6)

# %%
function cellPolys(r)
    N = r.gr.Nx; M = r.gr.Ny; v(i, j) = Point2f(r.xy[2i+1, 2j+1]...)
    [Makie.GeometryBasics.Polygon([v(i - 1, j - 1), v(i, j - 1), v(i, j), v(i - 1, j)]) for i in 1:N, j in 1:M]
end
fig = Figure(size=(1150, 420))
polys = vec(cellPolys(r71))
for (col, (f, vals, cmap, rng)) in enumerate((("p", c71.p, seqc, (0.0, 5.2)), ("vx", c71.vx, divc, (-0.055, 0.055)), ("vy", c71.vy, divc, (-0.21, 0.21))))
    ax = Axis(fig[1, 2col-1], title="$f (hat, K = 4, N = 71)", aspect=DataAspect(), xlabel="x", ylabel="y",
        xgridvisible=false, ygridvisible=false)
    poly!(ax, polys, color=vec(vals), colormap=cmap, colorrange=rng, strokewidth=0)
    Colorbar(fig[1, 2col], colormap=cmap, limits=rng, width=10)
end
fig

# %% [markdown]
# The same fields as the FEM reference in `FCFV_Geodynamics.jl/images/FreeSurfaceTest_{P,Vx,Vy}.png`
# (colour ranges $p \in [0, 5]$, $v_x \in \pm 0.05$, $v_y \in [-0.2, 0.1]$ there): the crest sinks at
# $|v_y| \approx 0.20$, the flanks rise at $v_y \approx 0.065$ around $x = \pm 2$, $v_x$ peaks at
# $\pm 0.055$ below the flanks, and $p$ is close to lithostatic below the local surface.

# %%
fig = Figure(size=(1150, 400))
ax1 = Axis(fig[1, 1], xlabel="x", ylabel="vy at the surface", title="vy along the surface, N = 35 (hat) and N = 71",
    xgridvisible=false, ygridvisible=false)
function surfaceVy(r)
    N = r.gr.Nx; Is = [I for I in r.gr.avail[:vy][1] if r.gr.id[:vy][I+1, 2N+1] > 0]
    ([r.xy[I+1, 2N+1][1] for I in Is], [r.sol[r.gr.id[:vy][I+1, 2N+1]] for I in Is])
end
for (s, N) in (((2, :hat, "hat, K = 2"), 35), ((4, :hat, "hat, K = 4"), 35))
    x, v = surfaceVy(fsRuns[(s[1], s[2], N)])
    scatterlines!(ax1, x, v, color=scol[s], marker=smark[s], markersize=8, linewidth=1.5, label="$(s[3]), N = $N")
end
x, v = surfaceVy(fsRuns[(4, :hat, 71)])
lines!(ax1, x, v, color=INK, linewidth=1.5, label="hat, K = 4, N = 71")
axislegend(ax1, position=:rb, framevisible=false)
ax2 = Axis(fig[1, 2], xscale=log10, yscale=log10, xlabel="N", ylabel="|vy(crest; N) − vy(crest; 2N+1)|",
    title="crest velocity: self-convergence", xgridvisible=false, ygridvisible=false, xticks=(Nf[1:3], string.(Nf[1:3])))
for s in schemes
    scatterlines!(ax2, Nf[1:3], succ([m.crest for m in fsMon[(s[1], s[2])]]), color=scol[s], marker=smark[s],
        markersize=10, linewidth=2, label=s[3])
end
for (k, e0) in ((2, 0.05), (4, 2e-2))
    lines!(ax2, Nf[1:3], e0 .* (Nf[1:3] ./ Nf[1]) .^ (-k), color=INK, linestyle=:dash, linewidth=1)
    text!(ax2, Nf[3], e0 * (Nf[3] / Nf[1])^(-k), text="N⁻$(k == 2 ? "²" : "⁴")", color=INK, align=(:left, :center), fontsize=13)
end
Legend(fig[1, 3], ax2, framevisible=false)
fig

# %% [markdown]
# ## 7. The same free surface on a Cartesian grid: cut cells
#
# A second way to treat the free surface, as flexOPT's `src/cutCells` does for waves: no
# mapping; the box $[-3, 3]\times[-5, 1.5]$ is cut by the surface $y = h(x)$, material below.
# * Every row is the hat weak form **integrated over the material part of its test-function
#   support only**: the surface is then traction-free by the natural condition, as the clipped
#   hat on the mapped grid. The Taylor reconstruction reads the whole stencil, so it also reads
#   nodes above the surface. The moments $M_{l'l} = \pm\int_{\rm material} \partial^\delta W\,K_{l'}\,\partial^D K_l$
#   are computed by Gauss quadrature on the pieces of the support between the kinks of the hat,
#   split where the surface crosses them; $w = C M C^T$ with GiacOPT's `hierarchicalInverse`.
#   On an uncut support this reproduces the Giac recipes (checked below).
# * Void nodes read by a stencil are **extended** from the material along the grid direction
#   closest to the inward normal (Lagrange: linear for $K = 2$, cubic for $K = 4$). A void node
#   whose own support reaches material adds its cut row to the row of the first material node
#   on that line (**aggregation**, the sliver treatment of flexOPT's cut cells).
# * Hat only: the Dirac has no weak form to restrict.
#
# $N_x = 12k + 1$ and $N_y = 13k$ cells, so that the crest $(0, 1)$ is a $v_y$ node; $p(0, -2)$ is
# interpolated (cubic, vertical). Reference: the mapped grid, hat $K = 4$, $N = 143$ (§6).

# %%
pts0, wts0 = cutQuadrature(ξ -> 10.0)
dmax = 0.0
for (kind, s, D, nx, ny) in [(:flux, 1, 1, [-1, 1], [-2, 0, 2]), (:flux, 2, 2, [-2, 0, 2], [-3, -1, 1, 3]),
    (:flux, 2, 0, [-1, 1], [-1, 1]), (:rem, 0, 1, [-1, 1], [-2, 0, 2]), (:flux, 1, 2, [-3, -1, 1, 3], [-4, -2, 0, 2, 4])]
    a = Dict((db, da) => w for (db, ws) in numRecipe(kind, s, D, nx, ny, nothing, nothing, :hat) for (da, w, _) in ws)
    b = Dict((db, da) => w for (db, ws) in cutRecipe(kind, s, D, nx, ny, pts0, wts0) for (da, w, _) in ws)
    global dmax = max(dmax, maximum(abs(get(a, k, 0.0) - get(b, k, 0.0)) for k in union(keys(a), keys(b))))
end
check("cut recipes by quadrature = Giac hat recipes on an uncut support (max difference $(@sprintf("%.0e", dmax)))", dmax < 1e-12)

# %%
hsurf(x) = exp(-x^2 / 0.25)
fsCut = StokesProblem(name="free surface, cut cells", x0=-3.0, Lx=6.0, y0=-5.0, Ly=6.5, g=(x, y) -> (0.0, 1.0),
    bc=(:noslip, :noslip, :noslip, :noslip))     # the top side lies in the void
ks = [2, 4, 8, 16]
function cutMonitor(r)
    Nx, Ny = r.Nx, r.Ny; Jp = 3 * 2Ny / 6.5
    js = sort([j for j in 1:2:2Ny if haskey(r.id, (:p, Nx, j))], by=j -> abs(j - Jp))[1:4]
    (crest=cutValue(r, :vy, Nx, 2 * 12 * Ny ÷ 13),
     pmid=sum(cutValue(r, :p, Nx, j) * prod((Jp - m) / (j - m) for m in js if m != j) for j in js))
end
cutMon = Dict{Int,Vector{NamedTuple}}(); cutRuns = Dict{Tuple{Int,Int},Any}()
for K in (2, 4)
    t = @elapsed cutMon[K] = map(ks) do k
        local r = solveStokesCut(fsCut, 12k + 1, 13k, hsurf; K=K)
        k == 8 && (cutRuns[(K, k)] = r)
        k == 2 && K == 4 && @printf("k = 2: %d rows, %d cut, %d aggregated, %d extended nodes\n", r.nrows, r.ncut, r.nmerged, r.next)
        cutMonitor(r)
    end
    @printf("cut cells, hat, K = %d %6.1f s   crest vy %s   p(0,-2) %s\n", K, t, join((@sprintf("%10.6f", m.crest) for m in cutMon[K])),
        join((@sprintf("%10.7f", m.pmid) for m in cutMon[K])))
end
refC = fsMon[(4, :hat)][end].crest; refP = fsMon[(4, :hat)][end].pmid
hCut = 6.0 ./ (12 .* ks .+ 1)
errC = Dict(K => [abs(m.crest - refC) for m in cutMon[K]] for K in (2, 4))
errP = Dict(K => [abs(m.pmid - refP) for m in cutMon[K]] for K in (2, 4))
ordH(e) = [log(e[i] / e[i+1]) / log(hCut[i] / hCut[i+1]) for i in 1:length(e)-1]
for K in (2, 4)
    @printf("K = %d  |crest − ref| %s  orders %s\n       |p − ref|     %s\n", K, fmt(errC[K]), fmto(ordH(errC[K])), fmt(errP[K]))
end

# %%
check("cut cells, K = 2: crest vy converges to the mapped-grid value, order ≥ 1.8 (last pair)", ordH(errC[2])[end] >= 1.8)
check("cut cells, K = 4: crest vy converges to the mapped-grid value, order ≥ 2.7 (last two pairs)", minimum(ordH(errC[4])[2:end]) >= 2.7)
check("cut cells, K = 4, finest grid: crest vy within 1e-4, p(0,−2) within 5e-5 of the mapped grid",
    errC[4][end] < 1e-4 && errP[4][end] < 5e-5)

# %% [markdown]
# Both treatments of the surface converge to the same solution. On the Cartesian grid the
# $K = 4$ scheme converges at **order ≈ 3**, not 4 (the mapped grid gives 4). Not yet
# identified which ingredient limits it: candidates are the cubic extension of the void nodes,
# the aggregation, or the variable material fraction of the cut supports.

# %%
fig = Figure(size=(1150, 420))
rc = cutRuns[(4, 8)]; NxC, NyC = rc.Nx, rc.Ny
xcC = [rc.xy(2i - 1, 1)[1] for i in 1:NxC]; ycC = [rc.xy(1, 2j - 1)[2] for j in 1:NyC]
mat = [ycC[j] <= hsurf(xcC[i]) for i in 1:NxC, j in 1:NyC]
mask(v) = [mat[i, j] ? v[i, j] : NaN for i in 1:NxC, j in 1:NyC]
pC = mask([cutValue(rc, :p, 2i - 1, 2j - 1) for i in 1:NxC, j in 1:NyC])
vxC = mask([(cutValue(rc, :vx, 2i - 2, 2j - 1) + cutValue(rc, :vx, 2i, 2j - 1)) / 2 for i in 1:NxC, j in 1:NyC])
vyC = mask([(cutValue(rc, :vy, 2i - 1, 2j - 2) + cutValue(rc, :vy, 2i - 1, 2j)) / 2 for i in 1:NxC, j in 1:NyC])
xs = range(-3, 3, length=400)
for (col, (f, vals, cmap, rng)) in enumerate((("p", pC, seqc, (0.0, 5.2)), ("vx", vxC, divc, (-0.055, 0.055)), ("vy", vyC, divc, (-0.21, 0.21))))
    ax = Axis(fig[1, 2col-1], title="$f (cut cells, hat, K = 4, $(NxC)×$(NyC))", aspect=DataAspect(), xlabel="x", ylabel="y",
        xgridvisible=false, ygridvisible=false, limits=(-3, 3, -5, 1.2))
    heatmap!(ax, xcC, ycC, vals, colormap=cmap, colorrange=rng, nan_color=:transparent)
    lines!(ax, xs, hsurf.(xs), color=INK, linewidth=1)
    Colorbar(fig[1, 2col], colormap=cmap, limits=rng, width=10)
end
fig

# %%
fig = Figure(size=(760, 420))
ax = Axis(fig[1, 1], xscale=log10, yscale=log10, xlabel="cell size hx", ylabel="|vy(crest) − reference|",
    title="crest velocity: mapped grid vs cut cells (hat)", xgridvisible=false, ygridvisible=false)
hMap = 6.0 ./ Nf[1:3]
for (K, c) in ((2, C1), (4, C2))
    scatterlines!(ax, hMap, [abs(m.crest - refC) for m in fsMon[(K, :hat)][1:3]], color=c, marker=:circle,
        markersize=10, linewidth=2, label="mapped grid, K = $K")
    scatterlines!(ax, hCut, errC[K], color=c, marker=:utriangle, markersize=10, linewidth=2, linestyle=:dash,
        label="cut cells, K = $K")
end
for (k, e0, hh) in ((2, 0.03, hCut), (3, 0.008, hCut), (4, 0.02, hMap))
    lines!(ax, hh, e0 .* (hh ./ hh[1]) .^ k, color=INK, linestyle=:dot, linewidth=1)
    text!(ax, hh[end], e0 * (hh[end] / hh[1])^k, text="h$(k == 2 ? "²" : k == 3 ? "³" : "⁴")", color=INK, align=(:right, :top), fontsize=13)
end
Legend(fig[1, 2], ax, framevisible=false)
fig

# %% [markdown]
# ## 8. Discontinuous viscosity: Schmid & Podladchikov (2003)
#
# A circular inclusion ($r_c = 0.2$, $\eta_c = 100$) in a matrix ($\eta_m = 1$) under pure shear
# ($\dot\varepsilon = -1$), on $[-0.5, 0.5]^2$ with the exact velocity on all sides
# (`Stokes2D_Schmid2003_circle`, default parameters). The inclusion is **not meshed in any
# way**: $\eta$ is sampled at the nodes like a smooth material, and the recipes are those of §3.
# The velocity is continuous with a kink at the interface; the pressure jumps there (it is 0
# inside and of order 4 just outside). This shows the baseline the interface treatment has
# to improve on.

# %%
schmidSol(x, y) = Stokes2D_Schmid2003_circle([x, y])
schmid = StokesProblem(name="Schmid & Podladchikov (2003)", x0=-0.5, Lx=1.0, y0=-0.5, Ly=1.0,
    exact=(x, y) -> (s = schmidSol(x, y); (s.V[1], s.V[2], s.p)), eta=(x, y) -> schmidSol(x, y).η,
    bc=(:exact, :exact, :exact, :exact))
for (K, W, _) in schemes
    t = @elapsed conv[(schmid.name, K, W)] = map(Ns) do N
        r = solveStokes(schmid, N, N; K=K, W=W)
        N == 64 && (keep[(schmid.name, K, W)] = r)
        stokesErrors(r)
    end
    @printf("%-28s K=%d %-6s %5.1f s\n", schmid.name, K, W, t)
end
println("\nL1 errors for N = ", Ns, ", then orders; L∞ of p")
for (K, W, label) in schemes, f in (:vx, :vy, :p)
    e = [getfield(x, f) for x in conv[(schmid.name, K, W)]]
    @printf("  %-20s %-2s %s   %s", label, f, fmt(e), fmto(order(e)))
    f === :p ? @printf("   L∞ %s\n", fmt([x.pInf for x in conv[(schmid.name, K, W)]])) : println()
end

# %%
eS(K, W, f) = [getfield(x, f) for x in conv[(schmid.name, K, W)]]
oHat = [order(eS(2, :hat, f))[end] for f in (:vx, :vy, :p)]
check("Schmid, hat K = 2: first order in L1 for vx, vy and p (last pair: $(fmto(oHat)))", all(o -> 0.8 <= o <= 1.4, oHat))
check("Schmid, hat K = 2: p does not converge in L∞ (> 1 at every N)", all(>(1), eS(2, :hat, :pInf)))
check("Schmid: K = 4 (hat) is less accurate than K = 2 (hat) in vx at N = 128", eS(4, :hat, :vx)[end] > eS(2, :hat, :vx)[end])
check("Schmid: the Dirac schemes do not converge (vx L1 > 1e-2 at N = 128, for K = 2 and 4)",
    eS(2, :dirac, :vx)[end] > 1e-2 && eS(4, :dirac, :vx)[end] > 1e-2)

# %%
fig = Figure(size=(1150, 420))
hs = 1 ./ Ns
for (col, f) in enumerate((:vx, :vy, :p))
    ax = Axis(fig[1, col], xscale=log10, yscale=log10, xlabel="h", ylabel=col == 1 ? "L¹ error" : "",
        title="$(schmid.name): $f", xgridvisible=false, ygridvisible=false,
        xticks=([1/128, 1/64, 1/32, 1/16], ["1/128", "1/64", "1/32", "1/16"]))
    for sc in schemes
        scatterlines!(ax, hs, eS(sc[1], sc[2], f), color=scol[sc], marker=smark[sc], markersize=10, linewidth=2, label=sc[3])
    end
    for (k, e0) in ((1, eS(2, :hat, f)[1] / 2), (2, eS(2, :hat, f)[1] / 4))
        lines!(ax, hs, e0 .* (hs ./ hs[1]) .^ k, color=INK, linestyle=:dash, linewidth=1)
        text!(ax, hs[end], e0 * (hs[end] / hs[1])^k, text=k == 1 ? "h" : "h²", color=INK, align=(:right, :top), fontsize=13)
    end
end
Legend(fig[2, 1:3], fig.content[1], orientation=:horizontal, framevisible=false)
fig

# %%
fig = fieldFigure(schmid, [(2, :hat), (4, :hat), (2, :dirac)])
θc = range(0, 2π, length=200)
for ax in filter(c -> c isa Axis, fig.content)
    lines!(ax, 0.2cos.(θc), 0.2sin.(θc), color=INK, linewidth=0.8)
end
fig

# %% [markdown]
# * With the hat and $K = 2$, velocity and pressure converge at **first order** in $L^1$. The
#   pressure error consists of isolated spikes, $O(10)$, at the nodes next to the interface
#   (the four lobes of the exact pressure); they do not shrink with $h$ (no convergence in
#   $L^\infty$). The velocity error is smooth, largest in a ring around the inclusion.
# * $K = 4$ is no better, rather worse: its wider reconstruction of $\eta$ and of the kinked
#   velocity spans the interface at more rows.
# * The Dirac schemes do not converge: the Dirac recipe of $\partial(\eta\,\partial v)$
#   differentiates the reconstructed $\eta$ across the jump, which gives $O(\Delta\eta/h)$ terms.
#   The hat integrates instead, which keeps the error at $O(h)$.
#
# Recovering the order needs the interface in the recipe: segments that stop at the interface
# plus jump conditions (continuity of $\mathbf v$ and of the traction), as planned for stage 3 of
# `src/cutCells`, or an aligned grid; viscosity averaging is the usual cheaper remedy, but it
# keeps first order.

# %% [markdown]
# ## Summary
#
# * A staggered grid is an OPT recipe on the fine lattice of spacing $h/2$, one recipe per
#   term, each reconstructed from the nodes of its own field. With the Dirac test function and
#   2 / 3 nodes this **is** the MAC scheme; with 4 / 5 nodes the 4th-order staggered scheme;
#   the hat adds the transverse weights $\gamma$ of OPT3, $\Gamma = \gamma\otimes\gamma$ on the force.
# * With boundary nodes in the stencils (one-sided near walls; no ghosts) and natural
#   traction-free conditions from the clipped hat (or a strong traction row with the Dirac),
#   the schemes converge at order 2 and 4 for velocity **and** pressure: Donea (no slip),
#   SolKz (free slip, $\eta$ varying by $10^6$), Donea on a mapped grid.
# * Mapped grids need more nodes than OPT's default for the terms with two derivatives along
#   a staggered direction ($\partial_{\hat y}(\eta a\,\partial_{\hat y}v_y)$ in the $x$-momentum row): with the
#   default the $K = 2$ scheme does not converge and $K = 4$ drops to order 2. The solver takes
#   the node count from the derivative count.
# * The free surface over a Gaussian topography (FSG model, no-slip walls) is well behaved:
#   the hydrostatic state is exact; the four variants self-converge (orders ≈ 2 and ≈ 4) to the
#   same crest velocity $v_y \approx -0.2017$, in line with the FEM result. One exception at the
#   $10^{-5}$ level: the hat $K = 4$ pressure converges slowly, because of the singular corners
#   where the free surface meets the no-slip walls (with free-slip sides it converges with the
#   Dirac).
# * The same free surface on a Cartesian grid with **cut cells** (weak form restricted to the
#   material, void nodes extended, slivers aggregated, as in flexOPT's `src/cutCells`) converges
#   to the same solution: order ≈ 2 with $K = 2$, ≈ 3 with $K = 4$ (4 on the mapped grid).
#   No deformed mesh needed; the price is one order with $K = 4$ (cause open).
# * Linear algebra: UMFPACK needs full partial pivoting on these saddle-point matrices.
# * Discontinuous viscosity (Schmid & Podladchikov inclusion, not meshed): the hat $K = 2$
#   converges at first order (pressure not in $L^\infty$), $K = 4$ is no better and the Dirac
#   schemes do not converge. Next: an interface-aware reconstruction.

# %%
summary()
