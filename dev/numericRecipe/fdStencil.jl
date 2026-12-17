# dev/numericRecipe/fdStencil.jl (Claude, 17 Dec 2026): what the "FD" schemes of the CMAME benchmarks are
# (strong form, indicator test, supplementary order 0): print A and Γ of 1-D Poisson, homogeneous κ = 1
include(joinpath(@__DIR__, "..", "..", "helpers", "cmame", "cmame_common.jl"))
eq = only(filter(e -> e.equation == "1DpoissonHetero", EQUATIONS))
for (name, P, kind) in (("FD3", 3, :FD), ("OPT3", 3, :OPT), ("FD5", 5, :FD), ("OPT5", 5, :OPT))
    r = cm_quiet(() -> cm_component_recipe(eq, P, kind, 1.0))
    num = compile_recipe(r)
    A = vec([evaluate_coefficient(c, Dict()) for c in num.lhs])
    G = vec([evaluate_coefficient(c, Dict()) for c in num.rhs])
    println(name, "  A: ", round.(A; digits=4), "   Γ: ", round.(G[abs.(G) .> 1e-12]; digits=4))
end
