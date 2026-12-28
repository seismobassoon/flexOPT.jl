# dev/famousReorg_dec2026/checks/compareRecipes.jl -- compares recipes.jl outputs (old names on src vs new names on
# the mirror), 28 Dec 2026, Claude-authored. Loaded with FLEXOPT_ROOT = the mirror root (same AffineCoefficientRecipe).
#   :negated  A_new(ρω² = −ω²ρ, …) = −A_old(ρ, ω, …) at random material values, Γ_new = Γ_old (same source name);
#   :renamed  bit-identical lhs and rhs;
#   all new   affine form (no Num entry) and build time.
using Serialization, Random, Printf
ROOT = ENV["FLEXOPT_ROOT"]
Sys.isapple() && (using Metal)
include(joinpath(ROOT, "src", "batchFiles", "batchGPU.jl")); include(joinpath(ROOT, "src", "commonBatchs.jl"))
include(joinpath(ROOT, "src", "flexOPT.jl"))
using .commonBatchs, .flexOPT, Symbolics
const F = flexOPT
S = ENV["RECIPE_DIR"]
new = deserialize(joinpath(S, "recipes_new.jls")); old = deserialize(joinpath(S, "recipes_old.jls"))
toNum(x) = x isa F.AffineCoefficientRecipe ? F.affineToSymbolic(x) : Symbolics.Num(x)
varsOf(A) = unique(reduce(vcat, [Symbolics.get_variables(toNum(x)) for x in vec(A)]; init = Any[]))
const ω0 = 0.73
# value of an old-side variable from its printed name (deterministic, so both sides agree)
function baseValue(name::AbstractString)
    startswith(name, "ω") && !startswith(name, "ω²") && return ω0
    startswith(name, "c") && length(name) > 0 && (name == "c" || startswith(name, "c[") || startswith(name, "c_")) && return 1.0
    h = hash(name); return 1 + (h % 10_000) / 10_000
end
# new-side mass fields → value from the old-side names (ρω² = −ω² ρ, ρω²r² = −ω² ρr², κω²r² = −ω² κr²)
function newValue(name::AbstractString)
    for (nw, od) in (("ρω²r²", "ρr²"), ("κω²r²", "κr²"), ("ρω²", "ρ"))
        startswith(name, nw) && return -ω0^2 * baseValue(od * name[nextind(name, lastindex(nw)):end])
    end
    return baseValue(name)
end
evalMat(A, val) = (vs = varsOf(A); d = Dict(v => val(string(v)) for v in vs);
    [ComplexF64(Symbolics.value(Symbolics.substitute(toNum(x), d))) for x in A])
same(a::F.AffineCoefficientRecipe, b::F.AffineCoefficientRecipe) = isequal(a.vars, b.vars) && a.weights == b.weights && a.constant === b.constant
same(a, b) = isequal(a, b)
bitsame(A, B) = size(A) == size(B) && all(same(A[i], B[i]) for i in eachindex(A))
isAffine(A) = all(x -> !(x isa Symbolics.Num) || isempty(Symbolics.get_variables(x)), vec(A))
for c in sort(collect(keys(new)))
    n = new[c]
    hasproperty(n, :err) && (println("CMP $c: NEW ERROR $(n.err)"); continue)
    @printf("CMP %s: new %s %.1f s, affine %s", c, n.eq, n.time, isAffine(n.lhs))
    o = get(old, c, nothing)
    if o === nothing
        println(" (no old counterpart)")
    elseif hasproperty(o, :err)
        println(" | old ERROR $(o.err)")
    elseif n.kind === :renamed
        println(" | old $(o.eq) $(round(o.time, digits = 1)) s | bit-identical lhs $(bitsame(n.lhs, o.lhs)), rhs $(bitsame(n.rhs, o.rhs))")
    else
        An = evalMat(n.lhs, newValue); Ao = evalMat(o.lhs, baseValue)
        Rn = evalMat(n.rhs, newValue); Ro = evalMat(o.rhs, baseValue)
        el = maximum(abs.(An .+ Ao)) / max(maximum(abs.(Ao)), eps())
        er = maximum(abs.(Rn .- Ro)) / max(maximum(abs.(Ro)), eps())
        @printf(" | old %s %.1f s | lhs: |A_new + A_old|/|A_old| = %.1e, rhs: |Γ_new − Γ_old|/|Γ_old| = %.1e\n",
            o.eq, o.time, el, er)
    end
end
