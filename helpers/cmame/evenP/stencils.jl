# helpers/cmame/evenP/stencils.jl (Claude-authored): homogeneous stencils of even-P schemes,
# historical W on ν vs W centred on μ = ν + 1/2, and their value at kh = π (checkerboard).
include(joinpath(@__DIR__, "..", "cmame_common.jl"))
cm_equation(id) = only(filter(e -> e.equation == id, EQUATIONS))
sc = only(filter(s -> s.name == "homogeneous", MATERIAL_SCENARIOS))
for eqid in ("1DpoissonHetero", "1DsismoFreqHetero"), P in (2, 3, 4, 5), centre in (false, true)
    (centre && isodd(P)) && continue
    ENV["CMAME_EVEN_CENTRE"] = centre ? "1" : "0"
    eq = cm_equation(eqid)
    sch = cm_scheme("OPT$P", P, :OPT)
    num = compile_recipe(cm_quiet(() -> cm_recipe(eq, sch, 1.0)))
    m = cm_mapping(num, eq, sc, [0.0], 1.0, nothing; (eq.equation == "1DsismoFreqHetero" ? (omega=0.5,) : (;))...)
    offs = [o[1] for o in num.offsets]
    a = [real(evaluate_coefficient(num.lhs[j, 1, 1, 1], m)) for j in eachindex(offs)]
    g = [real(evaluate_coefficient(num.rhs[j, 1, 1, 1], Dict{Any,Any}())) for j in eachindex(offs)]
    sym(c) = sum(c[j] * (-1)^offs[j] for j in eachindex(offs))
    println(rpad("$eqid P=$P $(centre ? "W on μ" : "W on ν")", 40), " offsets ", offs,
        "\n    A = ", round.(a; sigdigits=6), "  A(π) = ", round(sym(a); sigdigits=3),
        "\n    Γ = ", round.(g; sigdigits=6), "  Γ(π) = ", round(sym(g); sigdigits=3))
end
