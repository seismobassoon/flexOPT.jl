# %% [markdown]
# # giacOPT 9 — Stokes flow in an annulus: polar OPT blocks with angular refinement
#
# A polar grid $(\theta, r)$ maps an annulus onto a rectangle, but with a fixed number of
# cells in $\theta$ the arc length $r\,\Delta\theta$ doubles from $r_1$ to $r_2 = 2r_1$: the cells near
# the outer rim are twice as wide. Keeping the cells square needs more cells in $\theta$ further
# out, so the grid can no longer be one conforming lattice. This is the first step towards
# adaptive mesh refinement (AMR): a **static** refinement, with blocks stacked in $r$ and
# twice as many $\theta$-cells in the outer block (angular doubling). The new ingredient is the
# coarse/fine circle between two blocks; a dynamic AMR (a forest of quadtrees, e.g. p4est as
# in Trixi.jl) would put the same transfer on every coarse/fine face.
#
# **Discretisation** (`dev/giacOPT/lib/AnnulusStokes.jl`):
# * Stokes in polar components, written in flux form on the logical lattice $(\theta, r)$:
#   $$\partial_r(r\sigma_{rr}) + \partial_\theta\sigma_{r\theta} - \sigma_{\theta\theta} = r\,g_r,\qquad
#     \partial_r(r^2\sigma_{r\theta}) + \partial_\theta(r\,\sigma_{\theta\theta}) = r^2 g_\theta,\qquad
#     r\,\partial_r v_r + v_r + \partial_\theta v_\theta = 0,$$
#   $\sigma_{rr} = -p + 2\eta\,\partial_r v_r$, $\sigma_{\theta\theta} = -p + 2\eta(\partial_\theta v_\theta + v_r)/r$,
#   $\sigma_{r\theta} = \eta(\partial_r v_\theta - v_\theta/r + \partial_\theta v_r/r)$. Every term is $\partial_s(m\,\partial_D u)$
#   or $m\,\partial_D u$ with $m = m(\eta, r)$: the OPT recipes of notebook 8 apply unchanged
#   (hat test function, $K = 2$ or $4$, staggered: $v_\theta$ on $\theta$-faces, $v_r$ on $r$-faces).
# * Each block is periodic in $\theta$; the stencils wrap around.
# * **Coarse/fine circle.** A stencil that reaches across the circle reads positions of its
#   own lattice beyond it (ghosts). A ghost value is the Lagrange interpolant ($K + 2$ points)
#   of the neighbouring block's nodes of the same field; the blocks have the same $\Delta r$
#   here, so only $\theta$ is interpolated. The $v_r$ nodes on the circle exist in both blocks:
#   the fine block's carry the momentum rows, the coarse block's are constrained to the
#   interpolant of the fine ones.
#
# Tests use manufactured solutions (no annulus solution in ExactFieldSolutions):
# a stream function gives a divergence-free $\mathbf v$; with $p$ and $\eta$ chosen, the body
# force is $\mathbf g = \nabla\cdot\boldsymbol\sigma$ (automatic differentiation). The velocity is imposed on both rims.

# %%
include("nbsetup.jl")
using SparseArrays, ExactFieldSolutions
include(joinpath(REPO, "dev", "giacOPT", "lib", "StaggeredStokes.jl"))
include(joinpath(REPO, "dev", "giacOPT", "lib", "AnnulusStokes.jl"))
const FD = ExactFieldSolutions.ForwardDiff
C1, C2, C3, C4 = colorant"#257de0", colorant"#f47230", colorant"#00b894", colorant"#f2a600"
INK = colorant"#3d3d3d"; NEUTRAL = colorant"#e8e8e8"
divc = cgrad([colorant"#b8501e", colorant"#f47230", NEUTRAL, colorant"#257de0", colorant"#0f4a96"])
order(e) = [log2(e[i] / e[i+1]) for i in 1:length(e)-1]
fmt(v) = join((@sprintf("%9.2e", x) for x in v))
fmto(v) = join((@sprintf("%5.2f", x) for x in v), " ")
figdir = mkpath(joinpath(pwd(), "figures", "09"))   # the notebook runs in notebooks/giacOPT
"Save a figure as figures/09/<name>.png and return it."
savefig(fig, name) = (save(joinpath(figdir, name * ".png"), fig; px_per_unit=2); fig)

"""
Manufactured solution from a stream function ψ(x), pressure pC(x), viscosity ηC(x) (Cartesian):
returns (exact(x, y) → (v_r, v_θ, p), g(x, y) → (g_x, g_y), eta(x, y)).
"""
function manufactured(ψ, pC, ηC)
    vC(x) = (g = FD.gradient(ψ, x); [g[2], -g[1]])
    σC(x) = (L = FD.jacobian(vC, x); -pC(x) * I(2) + ηC(x) * (L + L'))
    gC(x) = (J1 = FD.jacobian(y -> σC(y)[1, :], x); J2 = FD.jacobian(y -> σC(y)[2, :], x); (J1[1, 1] + J1[2, 2], J2[1, 1] + J2[2, 2]))
    exact(x, y) = (θ = atan(y, x); v = vC([x, y]); (v[1] * cos(θ) + v[2] * sin(θ), -v[1] * sin(θ) + v[2] * cos(θ), pC([x, y])))
    (exact=exact, g=(x, y) -> gC([x, y]), eta=(x, y) -> ηC([x, y]), vC=vC, pC=pC, ηC=ηC)
end

"Residuals of the three polar equations above for a manufactured solution, at (θ, r)."
function polarResiduals(ms, q)
    X(q) = [q[2] * cos(q[1]), q[2] * sin(q[1])]
    vr(q) = (v = ms.vC(X(q)); v[1] * cos(q[1]) + v[2] * sin(q[1])); vt(q) = (v = ms.vC(X(q)); -v[1] * sin(q[1]) + v[2] * cos(q[1]))
    p(q) = ms.pC(X(q)); η(q) = ms.ηC(X(q))
    dθ(f, q) = FD.gradient(f, q)[1]; dr(f, q) = FD.gradient(f, q)[2]
    srr(q) = -p(q) + 2η(q) * dr(vr, q); stt(q) = -p(q) + 2η(q) * (dθ(vt, q) + vr(q)) / q[2]
    srt(q) = η(q) * (dr(vt, q) - vt(q) / q[2] + dθ(vr, q) / q[2])
    g = ms.g(X(q)...); gr = g[1] * cos(q[1]) + g[2] * sin(q[1]); gt = -g[1] * sin(q[1]) + g[2] * cos(q[1])
    (dr(y -> y[2] * srr(y), q) + dθ(srt, q) - stt(q) - q[2] * gr,
     dr(y -> y[2]^2 * srt(y), q) + dθ(y -> y[2] * stt(y), q) - q[2]^2 * gt,
     q[2] * dr(vr, q) + vr(q) + dθ(vt, q))
end

# %% [markdown]
# ## 1. Manufactured solutions
#
# * **Test 1** (smooth everywhere, variable viscosity): $\psi = \sin(1.3x + 0.4)\cos(1.1y - 0.2)\,e^{0.2x}$,
#   $p = \cos(0.9xy) + y/2$, $\eta = 1 + \tfrac12 e^{-0.3(x^2+y^2)}$, on $r \in [1, 2]$.
# * **Test 2** (angular structure growing towards the outer rim, $\eta = 1$):
#   $\psi = 0.02\,(r-1)^4\sin 12\theta$, $p = (r-1)^4\cos 12\theta$, on $r \in [1, 2]$: the angular
#   resolution matters at the outer rim, hardly at the inner one.
#
# Check: both satisfy the polar equations as written in the solver (residuals at random points).

# %%
ms1 = manufactured(x -> sin(1.3x[1] + 0.4) * cos(1.1x[2] - 0.2) * exp(0.2x[1]), x -> cos(0.9x[1] * x[2]) + 0.5x[2],
    x -> 1 + 0.5 * exp(-0.3 * (x[1]^2 + x[2]^2)))
ms2 = manufactured(x -> (r = hypot(x[1], x[2]); 0.02 * (r - 1)^4 * sin(12atan(x[2], x[1]))),
    x -> (r = hypot(x[1], x[2]); (r - 1)^4 * cos(12atan(x[2], x[1]))), x -> 1.0)
resMax = maximum(maximum(abs, polarResiduals(ms, [2π * rand(), 1 + rand()])) for ms in (ms1, ms2), _ in 1:20)
check("manufactured solutions satisfy the polar flux-form equations (max residual $(@sprintf("%.0e", resMax)))", resMax < 1e-10)

# %% [markdown]
# ## 2. Grids
#
# With $N$ cells in $r$ over $[1, 2]$ ($\Delta r = 1/N$):
# * **A**: one block, $6N$ cells in $\theta$ (square at the inner rim, 2:1 at the outer rim);
# * **B**: one block, $12N$ cells in $\theta$ (square at the outer rim, 1:2 at the inner rim);
# * **C**: two blocks, $6N$ cells on $[1, 1.5]$, $12N$ on $[1.5, 2]$: $\tfrac34$ of B's unknowns.

# %%
grids = Dict("A" => N -> (rs=[1.0, 2.0], Nθ=[6N], Nr=[N]), "B" => N -> (rs=[1.0, 2.0], Nθ=[12N], Nr=[N]),
    "C" => N -> (rs=[1.0, 1.5, 2.0], Nθ=[6N, 12N], Nr=[N ÷ 2, N ÷ 2]))
gcol = Dict("A" => C2, "B" => C1, "C" => C3)
glab = Dict("A" => "A: 6N cells in θ", "B" => "B: 12N cells in θ", "C" => "C: 6N | 12N (two blocks)")
function drawMesh!(ax, g)
    for k in eachindex(g.Nθ)
        r1, r2 = g.rs[k], g.rs[k+1]
        for i in 0:g.Nθ[k]-1
            θ = 2π * i / g.Nθ[k]; lines!(ax, [r1 * cos(θ), r2 * cos(θ)], [r1 * sin(θ), r2 * sin(θ)], color=INK, linewidth=0.5)
        end
        for j in 0:g.Nr[k]
            r = r1 + j * (r2 - r1) / g.Nr[k]; t = range(0, 2π, length=400)
            lines!(ax, r .* cos.(t), r .* sin.(t), color=j == 0 && k > 1 ? C2 : INK, linewidth=j == 0 && k > 1 ? 2 : 0.5)
        end
    end
end
fig = Figure(size=(1150, 400))
for (col, (G, Nm)) in enumerate((("A", 4), ("B", 4), ("C", 4)))
    ax = Axis(fig[1, col], aspect=DataAspect(), title="$(glab[G]), N = $Nm", limits=(0, 2.05, 0, 2.05),
        xgridvisible=false, ygridvisible=false)
    drawMesh!(ax, grids[G](Nm))
end
savefig(fig, "grids")

# %% [markdown]
# ## 3. Test 1: convergence, and the coarse/fine circle
#
# Errors: $L^1$ weighted by the cell area $r\,\Delta\theta\,\Delta r$ of the node's block, and $L^\infty$,
# over the unknown nodes; the mean pressure is fixed to that of the exact solution.

# %%
Ns = [8, 16, 32]
runAll(ms) = Dict((G, K) => map(Ns) do N
        r = solveAnnulus(AnnulusProblem(; grids[G](N)..., eta=ms.eta, g=ms.g, exact=ms.exact); K=K)
        merge(annulusErrors(r), (n=length(r.nodes),))
    end for G in ("A", "B", "C"), K in (2, 4))
t1 = @elapsed res1 = runAll(ms1)
@printf("test 1: %.0f s\n", t1)
function report(res)
    for K in (2, 4), G in ("A", "B", "C")
        e = res[(G, K)]
        @printf("K = %d  %s  unknowns %s\n", K, G, join((@sprintf("%7d", x.n) for x in e)))
        for f in (:vr, :vt, :p)
            v = [getfield(x, f) for x in e]
            @printf("           %-2s L1 %s   orders %s\n", f, fmt(v), fmto(order(v)))
        end
    end
end
report(res1)

# %%
for K in (2, 4)
    o = [order([getfield(x, f) for x in res1[("C", K)]])[end] for f in (:vr, :vt, :p)]
    lim = K == 2 ? 1.9 : 3.6
    check("test 1, two blocks (C), K = $K: order ≥ $lim for vr, vt, p ($(fmto(o)))", all(>=(lim), o))
end

# %% [markdown]
# Is the coarse/fine circle a weak spot? Maximum nodal error within $2\Delta r$ of the circle
# $r = 1.5$, against the maximum elsewhere (grid C, $N = 32$):

# %%
bandRatio = Dict{Tuple{Int,Symbol},Float64}()
for K in (2, 4)
    r = solveAnnulus(AnnulusProblem(; grids["C"](32)..., eta=ms1.eta, g=ms1.g, exact=ms1.exact); K=K)
    for f in (:vr, :vt, :p)
        e = [(abs(r.sol[i] - r.exact[i]), r.pos(nd[1], nd[3], nd[4])[2]) for (i, nd) in enumerate(r.nodes) if nd[2] === f]
        band = maximum(v for (v, rr) in e if abs(rr - 1.5) < 2 / 32); rest = maximum(v for (v, rr) in e if abs(rr - 1.5) >= 2 / 32)
        bandRatio[(K, f)] = band / rest
        @printf("K = %d  %-2s near the circle %.2e   elsewhere %.2e   ratio %.2f\n", K, f, band, rest, band / rest)
    end
end
check("the error near the coarse/fine circle is at most 1.5× the error elsewhere (K = 2 and 4)", all(<=(1.5), values(bandRatio)))

# %% [markdown]
# ## 4. Test 2: angular structure near the outer rim
#
# Here the outer rim needs the angular resolution and the inner rim does not: refining only
# the outer block (C) should give nearly B's accuracy with $\tfrac34$ of its unknowns, and A
# (coarse everywhere) should be clearly worse.

# %%
t2 = @elapsed res2 = runAll(ms2)
@printf("test 2: %.0f s\n", t2)
report(res2)
println()
for K in (2, 4), f in (:vr, :vt, :p)
    eA, eB, eC = (getfield(res2[(G, K)][end], f) for G in ("A", "B", "C"))
    @printf("K = %d  %-2s at N = 32:  A/B = %5.1f   C/B = %4.2f\n", K, f, eA / eB, eC / eB)
end

# %%
ratio(G, K, f) = getfield(res2[(G, K)][end], f) / getfield(res2[("B", K)][end], f)
check("test 2, K = 2, N = 32: C within 1.3× of B's error (vr, vt, p) with 3/4 of its unknowns",
    all(f -> ratio("C", 2, f) <= 1.3, (:vr, :vt, :p)) && res2[("C", 2)][end].n < 0.8res2[("B", 2)][end].n)
check("test 2, K = 2, N = 32: A (coarse at the outer rim) at least 3× worse than B", all(f -> ratio("A", 2, f) >= 3, (:vr, :vt, :p)))
check("test 2, K = 4, N = 32: C within 2.5× of B, A at least 10× worse", all(f -> ratio("C", 4, f) <= 2.5 && ratio("A", 4, f) >= 10, (:vr, :vt, :p)))

# %%
fig = Figure(size=(1150, 430))
for (col, f) in enumerate((:vr, :vt, :p))
    ax = Axis(fig[1, col], xscale=log10, yscale=log10, xlabel="number of unknowns", ylabel=col == 1 ? "L¹ error" : "",
        title="test 2: $f", xgridvisible=false, ygridvisible=false)
    for G in ("A", "B", "C"), K in (2, 4)
        e = res2[(G, K)]
        scatterlines!(ax, [x.n for x in e], [getfield(x, f) for x in e], color=gcol[G], marker=K == 2 ? :circle : :diamond,
            linestyle=K == 2 ? :solid : :dash, markersize=9, linewidth=2, label="$(glab[G]), K = $K")
    end
end
Legend(fig[2, 1:3], fig.content[1], orientation=:horizontal, nbanks=2, framevisible=false)
savefig(fig, "test2_error_vs_unknowns")

# %% [markdown]
# ## 5. Fields and errors (test 2, grid C, $K = 2$, $N = 16$)
#
# Cell values (cell-centre $p$; $v_r$, $v_\theta$ averaged from the two faces); the orange circle
# is the coarse/fine circle.

# %%
function cellPolysAnnulus(r)
    pb = r.pb; idm = Dict(nd => i for (i, nd) in enumerate(r.nodes))
    X = 2 .* pb.Nθ
    function val(k, f, I, J)
        i = get(idm, (k, f, mod(I, X[k]), J), 0)
        θ, rr = r.pos(k, I, J); e = pb.exact(rr * cos(θ), rr * sin(θ)); ex = f === :vr ? e[1] : f === :vt ? e[2] : e[3]
        (i > 0 ? r.sol[i] : ex, ex)
    end
    polys = Makie.GeometryBasics.Polygon[]; data = Dict(f => (Float64[], Float64[]) for f in (:vr, :vt, :p))
    for k in eachindex(pb.Nθ), i in 0:pb.Nθ[k]-1, j in 0:pb.Nr[k]-1
        r1 = pb.rs[k] + j * (pb.rs[k+1] - pb.rs[k]) / pb.Nr[k]; r2 = r1 + (pb.rs[k+1] - pb.rs[k]) / pb.Nr[k]
        t = range(2π * i / pb.Nθ[k], 2π * (i + 1) / pb.Nθ[k], length=4)
        push!(polys, Makie.GeometryBasics.Polygon(vcat([Point2f(r1 * cos(s), r1 * sin(s)) for s in t], [Point2f(r2 * cos(s), r2 * sin(s)) for s in reverse(t)])))
        for (f, a, b) in ((:p, (2i + 1, 2j + 1), (2i + 1, 2j + 1)), (:vr, (2i + 1, 2j), (2i + 1, 2j + 2)), (:vt, (2i, 2j + 1), (2i + 2, 2j + 1)))
            (n1, e1) = val(k, f, a...); (n2, e2) = val(k, f, b...)
            push!(data[f][1], (n1 + n2) / 2); push!(data[f][2], ((n1 - e1) + (n2 - e2)) / 2)
        end
    end
    polys, data
end
rC = solveAnnulus(AnnulusProblem(; grids["C"](16)..., eta=ms2.eta, g=ms2.g, exact=ms2.exact); K=2)
polys, data = cellPolysAnnulus(rC)
fig = Figure(size=(1150, 760))
tt = range(0, 2π, length=400)
for (col, f) in enumerate((:p, :vr, :vt)), (row, (lab, v)) in enumerate((("", data[f][1]), ("error of ", data[f][2])))
    m = maximum(abs, v)
    ax = Axis(fig[row, 2col-1], aspect=DataAspect(), title="$lab$f (grid C, K = 2, N = 16)", xgridvisible=false, ygridvisible=false)
    poly!(ax, polys, color=v, colormap=divc, colorrange=(-m, m), strokewidth=0)
    lines!(ax, 1.5cos.(tt), 1.5sin.(tt), color=C2, linewidth=1)
    Colorbar(fig[row, 2col], colormap=divc, limits=(-m, m), width=10, tickformat=row == 2 ? (v -> [@sprintf("%.0e", x) for x in v]) : Makie.automatic)
end
savefig(fig, "test2_fields_errors")

# %% [markdown]
# The solution lives near the outer rim; the error follows it, with no jump at the coarse/fine
# circle.
#
# ## 6. Three levels: two coarse/fine circles
#
# $r \in [0.5, 2]$ with $3N$, $6N$, $12N$ cells in $\theta$ on $[0.5, 1]$, $[1, 1.5]$, $[1.5, 2]$ (the
# cells stay close to square everywhere), test 2's solution rescaled ($(r - 1)^4 \to ((r - 0.5)/1.5)^4$),
# against one block with $12N$ cells.

# %%
ms3 = manufactured(x -> (r = hypot(x[1], x[2]); 0.02 * ((r - 0.5) / 1.5)^4 * sin(12atan(x[2], x[1]))),
    x -> (r = hypot(x[1], x[2]); ((r - 0.5) / 1.5)^4 * cos(12atan(x[2], x[1]))), x -> 1.0)
grid3 = Dict("U" => N -> (rs=[0.5, 2.0], Nθ=[12N], Nr=[3N ÷ 2]), "D" => N -> (rs=[0.5, 1.0, 1.5, 2.0], Nθ=[3N, 6N, 12N], Nr=[N ÷ 2, N ÷ 2, N ÷ 2]))
res3 = Dict((G, K) => map(Ns) do N
        r = solveAnnulus(AnnulusProblem(; grid3[G](N)..., eta=ms3.eta, g=ms3.g, exact=ms3.exact); K=K)
        merge(annulusErrors(r), (n=length(r.nodes),))
    end for G in ("U", "D"), K in (2, 4))
for K in (2, 4), G in ("U", "D")
    e = res3[(G, K)]
    @printf("K = %d  %s  unknowns %s   vr L1 %s  orders %s   p L1 %s\n", K, G, join((@sprintf("%7d", x.n) for x in e)),
        fmt([x.vr for x in e]), fmto(order([x.vr for x in e])), fmt([x.p for x in e]))
end
for K in (2, 4)
    o = [order([getfield(x, f) for x in res3[("D", K)]])[end] for f in (:vr, :vt, :p)]
    lim = K == 2 ? 1.8 : 3.6
    check("three levels, K = $K: order ≥ $lim for vr, vt, p ($(fmto(o)))", all(>=(lim), o))
end

# %% [markdown]
# The three-level grid converges at the expected orders, through two coarse/fine circles.
# It is not more accurate per unknown than the uniform grid here: this solution has the same
# angular wavenumber (12) at every radius, and the innermost block, with $3N$ cells, resolves
# it with only 2–8 cells per wavelength; angular refinement pays when the angular content
# decreases inwards, as in test 2 on $[1, 2]$.
#
# ## Summary
#
# * Stokes in polar components is a flux form with coefficients in $(\eta, r)$: the staggered
#   OPT recipes of notebook 8 apply as they are, at orders 2 and 4.
# * A coarse/fine circle between blocks with different numbers of $\theta$-cells costs neither
#   accuracy nor order: ghosts beyond the circle are interpolated ($K + 2$ points) from the
#   neighbouring block, and the coarse $v_r$ on the circle is constrained to the fine one.
#   The error near the circle is no larger than elsewhere.
# * When the angular resolution is needed only near the outer rim, two blocks give nearly
#   the accuracy of the uniformly fine grid with 3/4 of its unknowns; the gain grows with the
#   number of levels when the inner blocks need less.
# * Next towards AMR: refinement in $r$ as well (non-aligned ghosts: the interpolation already
#   handles both directions), mass conservation across the coarse/fine circle (the flux of a
#   coarse face is the interpolated fine flux, not the sum of the fine fluxes), a forest of
#   quadtrees for dynamic refinement (P4est.jl, as used by Trixi.jl's `P4estMesh`), and
#   free-slip rims for mantle-convection-type models.

# %%
summary()
