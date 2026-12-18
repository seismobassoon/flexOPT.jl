# notebooks/giacOPT/nbsetup.jl  (Claude-authored, 18 Dec 2026)
# Shared setup of the giacOPT notebooks: activates dev/giacOPT, loads GiacOPT and the
# flux-form equations, and defines small display / check / assembly helpers.

import Pkg
const REPO = normpath(joinpath(@__DIR__, "..", ".."))
Pkg.activate(joinpath(REPO, "dev", "giacOPT"); io=devnull)
include(joinpath(REPO, "dev", "giacOPT", "lib", "GiacOPT.jl"))
using .GiacOPT, Giac, Printf, LinearAlgebra, CairoMakie
include(joinpath(REPO, "dev", "giacOPT", "equations.jl"))
const Q = Rational{BigInt}

# ------------------------------------------------------------------ display

"Print the non-zero coefficients of a row (offsets from ν)."
function showStencil(r; which=:A, j=1, i=1, title="")
    title != "" && println(title)
    for (k, e) in stencil(r, which === :A ? r.A : r.Γ; j=j, i=i)
        println("  ", rpad(string(length(k) == 1 ? k[1] : k), 14), string(e))
    end
end

"Row as Dict(offset => Giac string)."
rowDict(r; which=:A, j=1, i=1) =
    Dict((length(k) == 1 ? k[1] : k) => string(e) for (k, e) in stencil(r, which === :A ? r.A : r.Γ; j=j, i=i))

# ------------------------------------------------------------------ exact integrals

"""
    gint(f, var, a, b) -> Giac string

∫_a^b f d(var), exact, from the antiderivative (Giac's definite `int` prints a
numerical check for each call, which would flood the notebooks).
"""
function gint(f, var, a, b)
    F = giac_eval("int($(f),$(var))")
    return string(giac_eval("normal(subst($(F),$(var),$(b))-subst($(F),$(var),$(a)))"))
end

# ------------------------------------------------------------------ exact checks

const CHECKS = Ref(0); const FAILS = Ref(0)
"Exact equality of two Giac expressions (strings or GiacExpr)."
gequal(a, b) = string(giac_eval("normal(($(a))-($(b)))")) == "0"

"Record and print a check."
function check(label, ok::Bool)
    CHECKS[] += 1; ok || (FAILS[] += 1)
    println(ok ? "✓ " : "✗ ", label)
    return ok
end

"Compare a row with expected Dict(offset => expression); missing offsets must be 0."
function checkRow(label, r, expected; which=:A, j=1, i=1)
    got = rowDict(r; which=which, j=j, i=i)
    ok = all(gequal(get(got, k, "0"), get(expected, k, "0")) for k in union(keys(got), keys(expected)))
    return check(label, ok)
end

function summary()
    println("\n$(CHECKS[] - FAILS[]) / $(CHECKS[]) checks passed")
    @assert FAILS[] == 0 "some checks failed"
end

# ------------------------------------------------------------------ 1-D truncation error

"""
    truncation1D(r, materials, field, force; order=8, j=1)

Truncation error τ(h) = Σ_k A_k u(kh) - Σ_k Γ_k f(kh) of row j of a 1-D recipe, as a
Giac series in h. `materials`: name => Giac expression in x of the *dimensionless*
coefficient (paper eq. 31: e.g. "kappa" => "exp(x)/h^2" for a flux term).
"""
function truncation1D(r, materials::Dict, field::String, force::String; order=8, j=1)
    pde = r.pde; ν = r.ν[1]; P = length(r.nodes)
    sub = Dict{String,String}()
    for (name, deps) in pde.materials, p in 1:P
        sub[GiacOPT.nodeSymbol(name, deps, pde.coords, (p,))] =
            isempty(deps) ? "($(materials[name]))" : "subst($(materials[name]),x,($(p - ν))*h)"
    end
    τA = join(["($(string(gsubst(e, sub))))*subst($field,x,($(k[1]))*h)" for (k, e) in stencil(r, r.A; j=j)], "+")
    τG = join(["($(string(e)))*subst($force,x,($(k[1]))*h)" for (k, e) in stencil(r, r.Γ; j=j)], "+")
    isempty(τG) && (τG = "0")
    return giac_eval("series(($τA)-($τG), h=0, $order)")
end

"Coefficient of h^p in a Giac series."
seriesCoeff(s, p) = giac_eval("normal(coeff(convert($(s),polynom),h,$p))")

"Lowest power of h with a non-zero coefficient."
function leadingOrder(s; pmax=12)
    for p in 0:pmax
        string(seriesCoeff(s, p)) == "0" || return p
    end
    return pmax + 1
end

# ------------------------------------------------------------------ 1-D global assembly (Float64)

"""
Row of a 1-D recipe as numbers: entries (offset, constant, W[material, local node]),
with the coefficient = constant + Σ W[k,p] · (value of material k at local node p).
"""
struct RowForm
    ν::Int
    entries::Vector{Tuple{Int,Float64,Matrix{Float64}}}
end

function rowForm(r; which=:A, j=1, i=1)
    pde = r.pde; P = length(r.nodes); ν = r.ν[1]
    syms = String[]; where_ = Tuple{Int,Int}[]
    for (k, (name, deps)) in enumerate(pde.materials), p in 1:P
        s = GiacOPT.nodeSymbol(name, deps, pde.coords, (p,))
        s in syms && continue
        push!(syms, s); push!(where_, (k, isempty(deps) ? ν : p))
    end
    entries = Tuple{Int,Float64,Matrix{Float64}}[]
    for (off, e) in stencil(r, which === :A ? r.A : r.Γ; j=j, i=i)
        c, w = linearForm(e, syms)
        W = zeros(max(length(pde.materials), 1), P)
        for (s, (k, p)) in enumerate(where_); W[k, p] += Float64(w[s]); end
        push!(entries, (off[1], Float64(c), W))
    end
    return RowForm(ν, entries)
end

"""
    assemble1D(N, rowOf, matvals; periodic=false) -> Matrix

Global N × N matrix; `rowOf(g)` gives the RowForm of global row g (its ν sits on node
g), `matvals[k]` the nodal values of material k (already made dimensionless).
"""
function assemble1D(N, rowOf, matvals; periodic=false)
    A = zeros(N, N)
    for g in 1:N
        rf = rowOf(g)
        for (off, c, W) in rf.entries
            col = periodic ? mod1(g + off, N) : g + off
            1 <= col <= N || error("row $g reaches outside the domain")
            v = c
            for k in axes(W, 1), p in axes(W, 2)
                iszero(W[k, p]) && continue
                gp = periodic ? mod1(g + p - rf.ν, N) : g + p - rf.ν
                v += W[k, p] * matvals[k][gp]
            end
            A[g, col] += v
        end
    end
    return A
end

println("giacOPT notebook setup: GiacOPT loaded from dev/giacOPT (Giac.jl $(pkgversion(Giac)))")
