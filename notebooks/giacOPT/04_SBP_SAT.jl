# %% [markdown]
# # giacOPT 4 — summation by parts (SBP) and SAT boundary conditions
#
# Problem: $(\kappa u')' = f$ on $[0, 1]$, nodes $x_g = (g-1)h$, $g = 1..N+1$.
#
# GiacOPT gives three rows: the interior row (W = hat), and two **boundary rows** whose
# test function is clipped by the domain edge (half hat on $[0, h]$ at $x = 0$, on
# $[1-h, 1]$ at $x = 1$; paper eq. 54: the moments are integrated over the part of the
# support inside Ω). The natural weak form (eq. 37) leaves the boundary flux
# $\kappa u'$ to the right-hand side: at $x = 0$, $-W(0)\,\kappa u'(0) = -g_0$.
#
# With the piecewise-linear reconstruction (P1 segments, notebook 3) the assembled operator
# is a **second-order SBP operator**:
# * the stiffness $A = -M$ is symmetric negative semi-definite, $M\mathbf 1 = 0$;
# * the row sums of Γ give the diagonal SBP norm $H = h\,\mathrm{diag}(1/2, 1, \dots, 1, 1/2)$;
# * $D_2 = H^{-1}(A + BS)$, with $B = \mathrm{diag}(-1, 0, \dots, 0, 1)$ and $S$ the one-sided
#   boundary derivative, is the narrow-stencil second-order SBP operator
#   $D_2 = H^{-1}(-M + BS)$ (cf. Mattsson 2012), the constant-coefficient one being the
#   textbook $(1,-2,1)/h^2$ in every row;
# * the natural boundary term is exactly the **SAT** penalty for the Neumann condition
#   $\kappa u'(0) = g_0$ with τ = 1: OPT-P1 with the lumped Γ *is* SBP-SAT.
#
# The same construction with the OPT3 reconstruction (quadratic on 3 nodes, also at the
# boundary) is then tested for the same properties.

# %%
include("nbsetup.jl")
po = EQUATIONS["1DpoissonHetero"]
function rowsFor(kind)
    seg(a, b, n) = [[Segment1D(a, b, n)]]
    if kind === :P1
        int = buildRecipe(po, RecipeOptions(points=[3], segments=[[Segment1D(-1, 0, [-1, 0]), Segment1D(0, 1, [0, 1])]]))
        left = buildRecipe(po, RecipeOptions(points=[3], nu=[1], segments=seg(0, 1, [0, 1])))
        right = buildRecipe(po, RecipeOptions(points=[3], nu=[3], segments=seg(-1, 0, [-1, 0])))
    else
        int = buildRecipe(po, RecipeOptions(points=[3]))
        left = buildRecipe(po, RecipeOptions(points=[3], nu=[1], segments=seg(0, 1, [0, 1, 2])))
        right = buildRecipe(po, RecipeOptions(points=[3], nu=[3], segments=seg(-1, 0, [-2, -1, 0])))
    end
    return (int=int, left=left, right=right)
end
rows = Dict(:P1 => rowsFor(:P1), :OPT3 => rowsFor(:OPT3))
for kind in (:P1, :OPT3), side in (:left, :int, :right)
    r = rows[kind][side]
    showStencil(r, title="$kind $side row, A:"); showStencil(r, which=:Γ, title="$kind $side row, Γ:")
end

# %% [markdown]
# Global matrices (physical scaling: $-\int W'\kappa u'\,dx = A(\kappa)/h$,
# $\int W f\,dx = h\,\Gamma f$).

# %%
function globalOperators(kind, N, κ)
    R = rows[kind]
    forms = Dict(s => (rowForm(R[s]), rowForm(R[s]; which=:Γ)) for s in (:left, :int, :right))
    side(g) = g == 1 ? :left : g == N + 1 ? :right : :int
    x = range(0, 1, length=N + 1); h = 1 / N
    A = assemble1D(N + 1, g -> forms[side(g)][1], [κ.(x)]) / h
    Γ = assemble1D(N + 1, g -> forms[side(g)][2], [κ.(x)]) * h
    return A, Γ, collect(x), h
end

# %% [markdown]
# ## 1. SBP structure, P1 reconstruction

# %%
N = 12
for (label, κ) in (("κ = 1", x -> 1.0), ("κ = exp(x)", x -> exp(x)))
    A, Γ, x, h = globalOperators(:P1, N, κ)
    H = Diagonal(vec(sum(Γ, dims=2)))
    println("P1, $label:  ‖A − Aᵀ‖ = ", norm(A - A'), ",  max eig(A) = ", maximum(eigvals(Symmetric(A))),
            ",  ‖A·1‖ = ", norm(A * ones(N + 1)))
    check("P1, $label: A symmetric, negative semi-definite, A·1 = 0",
        norm(A - A') < 1e-12 && maximum(eigvals(Symmetric(A))) < 1e-10 && norm(A * ones(N + 1)) < 1e-10)
    check("P1, $label: Γ symmetric positive definite, row sums = h·diag(1/2,1,…,1,1/2)",
        norm(Γ - Γ') < 1e-14 && minimum(eigvals(Symmetric(Γ))) > 0 &&
        norm(diag(H) - h * [0.5; ones(N - 1); 0.5]) < 1e-14)
    # independent narrow-stencil SBP operator: M from the cell averages κ_{i+1/2} = (κ_i + κ_{i+1})/2
    M = zeros(N + 1, N + 1)
    for i in 1:N
        e = zeros(N + 1); e[i] = 1; e[i+1] = -1
        M .+= (κ(x[i]) + κ(x[i+1])) / 2 * (e * e') / h
    end
    S = zeros(N + 1, N + 1)
    S[1, 1:3] = κ(x[1]) * [-1.5, 2, -0.5] / h; S[end, end-2:end] = κ(x[end]) * [0.5, -2, 1.5] / h
    B = Diagonal([-1; zeros(N - 1); 1])
    check("P1, $label: A = −M (narrow-stencil SBP, cell-averaged κ)", norm(A + M) < 1e-10)
    D2 = H \ (A + B * S)
    if label == "κ = 1"
        textbook = zeros(N + 1, N + 1)
        for g in 2:N; textbook[g, g-1:g+1] = [1, -2, 1] / h^2; end
        textbook[1, 1:3] = [1, -2, 1] / h^2; textbook[end, end-2:end] = [1, -2, 1] / h^2
        println("D2 first rows (× h²):"); display(round.(D2[1:3, 1:5] * h^2, digits=12))
        check("P1, κ = 1: D2 = H⁻¹(A + BS) = textbook 2nd-order SBP (1,−2,1)/h² in every row",
            norm(D2 - textbook) * h^2 < 1e-10)
    end
end

# %% [markdown]
# ## 2. SAT = natural boundary condition
#
# Neumann at $x = 0$ ($\kappa u'(0) = g_0$), Dirichlet at $x = 1$ (imposed strongly in
# both schemes: last row replaced by $u_{N+1} = g_1$).
#
# * **SBP-SAT** (built independently): $H D_2 u + \tau\,e_0\big((\kappa S u)_0 - g_0\big) = H f$, τ = 1.
# * **OPT natural weak form**: $A u - W(0)\,g_0\,e_0 = \Gamma f$, with Γ consistent (full-norm
#   SBP) or lumped to its row sums (= H).

# %%
uex(x) = cos(3x) + x; duex(x) = -3sin(3x) + 1; d2uex(x) = -9cos(3x)
κf(x) = exp(x); dκf(x) = exp(x)
fex(x) = dκf(x) * duex(x) + κf(x) * d2uex(x)

function solveOPT(kind, N; lumped=false)
    A, Γ, x, h = globalOperators(kind, N, κf)
    G = lumped ? Diagonal(vec(sum(Γ, dims=2))) : Γ
    rhs = G * fex.(x); rhs[1] += κf(0) * duex(0)                # + W(0) g0
    K = copy(A); K[end, :] .= 0; K[end, end] = 1; rhs[end] = uex(1)
    return K \ rhs, x, K, rhs
end
function solveSBPSAT(N)
    x = collect(range(0, 1, length=N + 1)); h = 1 / N
    H = Diagonal(h * [0.5; ones(N - 1); 0.5])
    M = zeros(N + 1, N + 1)
    for i in 1:N
        e = zeros(N + 1); e[i] = 1; e[i+1] = -1
        M .+= (κf(x[i]) + κf(x[i+1])) / 2 * (e * e') / h
    end
    S = zeros(N + 1, N + 1)
    S[1, 1:3] = κf(x[1]) * [-1.5, 2, -0.5] / h; S[end, end-2:end] = κf(x[end]) * [0.5, -2, 1.5] / h
    B = Diagonal([-1; zeros(N - 1); 1])
    K = (-M + B * S)                                            # H D2
    K[1, :] .+= S[1, :]                                         # SAT: τ e0 (κ S u)_0 ...
    rhs = H * fex.(x); rhs[1] += κf(0) * duex(0)                # ... − τ e0 g0 (moved right)
    K[end, :] .= 0; K[end, end] = 1; rhs[end] = uex(1)
    return K \ rhs, x, K, rhs
end
_, _, Kopt, bopt = solveOPT(:P1, 16; lumped=true); _, _, Ksbp, bsbp = solveSBPSAT(16)
check("OPT-P1 (lumped Γ) system = SBP-SAT system (matrix and right-hand side)",
    norm(Kopt - Ksbp) < 1e-9 && norm(bopt - bsbp) < 1e-12)

# %% [markdown]
# ## 3. Convergence

# %%
Ns = [8, 16, 32, 64, 128, 256]
variants = [("SBP-SAT (= OPT-P1, lumped Γ)", N -> solveSBPSAT(N)),
            ("OPT-P1, consistent Γ (full-norm SBP)", N -> solveOPT(:P1, N)),
            ("OPT3 (quadratic, OPT3 boundary rows)", N -> solveOPT(:OPT3, N))]
errors = Dict{String,Vector{Float64}}()
for (name, solver) in variants
    errors[name] = [begin u, x = solver(N); maximum(abs.(u .- uex.(x))) end for N in Ns]
    rates = log2.(errors[name][1:end-1] ./ errors[name][2:end])
    @printf("%-40s errors %s\n%-40s rates  %s\n", name, join((@sprintf("%.2e", e) for e in errors[name]), " "),
            "", join((@sprintf("%.2f", r) for r in rates), "  "))
end
rate(name) = log2(errors[name][end-1] / errors[name][end])
check("SBP-SAT and OPT-P1: second order", abs(rate(variants[1][1]) - 2) < 0.1 && abs(rate(variants[2][1]) - 2) < 0.1)

fig = Figure(size=(620, 420))
ax = Axis(fig[1, 1], xscale=log10, yscale=log10, xlabel="N (cells)", ylabel="max nodal error",
          title="(κu')' = f, κ = eˣ, Neumann (natural / SAT) at 0, Dirichlet at 1")
for (name, _) in variants; scatterlines!(ax, Ns, errors[name], label=name); end
lines!(ax, Ns, 0.5 .* errors[variants[1][1]][1] .* (Ns[1] ./ Ns) .^ 2, color=:gray, linestyle=:dash, label="h²")
axislegend(ax, position=:lb); fig

# %% [markdown]
# ## 4. Does the OPT3 reconstruction give an SBP operator too?
#
# With the quadratic reconstruction the interior stiffness is the same as P1 (notebook 3),
# but the boundary rows reconstruct on one-sided quadratics. We measure the SBP
# ingredients: symmetry of A and Γ, A·1 = 0, and the spectrum of Γ⁻¹A (what matters
# for time stepping $\Gamma\dot u = A u$).

# %%
for (label, κ) in (("κ = 1", x -> 1.0), ("κ = exp(x)", x -> exp(x)))
    A, Γ, x, h = globalOperators(:OPT3, N, κ)
    λ = eigvals(Γ \ A)
    @printf("OPT3, %-11s ‖A−Aᵀ‖/‖A‖ = %.1e, ‖Γ−Γᵀ‖/‖Γ‖ = %.1e, ‖A·1‖ = %.0e, max Re λ(Γ⁻¹A) = %.1e, max |Im λ| = %.1e\n",
            label, norm(A - A') / norm(A), norm(Γ - Γ') / norm(Γ), norm(A * ones(N + 1)),
            maximum(real.(λ)), maximum(abs.(imag.(λ))))
    check("OPT3, $label: A·1 = 0 (constants in the null space)", norm(A * ones(N + 1)) < 1e-10)
    check("OPT3, $label: Γ is not symmetric (boundary rows), so not SBP in the strict sense",
        norm(Γ - Γ') / norm(Γ) > 1e-3)
    check("OPT3, $label: spectrum of Γ⁻¹A real and ≤ 0 on this grid (N = $N)",
        maximum(real.(λ)) < 1e-10 && maximum(abs.(imag.(λ))) < 1e-8)
end

# %% [markdown]
# Summary of this section: with the OPT3 boundary rows the stiffness A is symmetric for
# constant κ but not for variable κ, and Γ is never symmetric (its boundary row is
# $(7/24, 1/4, -1/24)$). The SBP energy argument therefore does not apply as is; on this
# grid the spectrum of Γ⁻¹A is still real and non-positive, which is a numerical
# observation, not a proof. The P1 reconstruction at the boundary (section 1) is the one
# with the SBP property.

# %%
summary()
