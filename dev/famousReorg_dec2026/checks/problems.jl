# dev/famousReorg_dec2026/checks/problems.jl -- check of famousProblems.jl and the new BCs (28 Dec 2026, Claude-authored)
# FLEXOPT_ROOT = famousReorgRoot. (1) every BC of the gallery (old and new) builds; the _m variants equal the ω
# versions with ρfω² = −ρf ω², mwh = −ω² ρw h; (2) every problem builds, its entries and BCs exist, describeProblem;
# (3) problemMassFields; (4) assembleCoupled on a small block system against a dense reference.
ROOT = ENV["FLEXOPT_ROOT"]
Sys.isapple() && (using Metal)
include(joinpath(ROOT, "src", "batchFiles", "batchGPU.jl")); include(joinpath(ROOT, "src", "commonBatchs.jl"))
include(joinpath(ROOT, "src", "flexOPT.jl"))
using .commonBatchs, .flexOPT, Symbolics, SparseArrays, LinearAlgebra, Random, Printf
const F = flexOPT
bcnames = sort([String(T.parameters[1])[4:end] for m in methods(F.famousBoundaryCondition)
    for T in (m.sig.parameters[2],) if T isa DataType && T <: Val && !isempty(T.parameters)])
for n in bcnames
    r = try F.famousBoundaryConditions(n); "ok" catch e; "ERROR " * first(sprint(showerror, e), 150) end
    println("BC $n: $r")
end
# _m vs ω versions: with ρfω² = −ρf ω² (mwh = −ω² ρw h) substituted, the residuals must be equal symbolically
@variables x z ω ρw h
@variables ρf(x,z) ρfω²(x,z) mwh(x,z)
for (a, b, sub) in (("fluidSolidUPFreq2D", "fluidSolidUPFreq2D_m", Dict(ρfω² => -ρf * ω^2)),
                    ("oceanMassLoadFreq2D", "oceanMassLoadFreq2D_m", Dict(mwh => -ω^2 * ρw * h)))
    A = F.famousBoundaryConditions(a); B = F.famousBoundaryConditions(b)
    d = [Symbolics.simplify(Symbolics.expand(ra - Symbolics.substitute(rb, sub))) for (ra, rb) in zip(A.residuals, B.residuals)]
    println("BC $a vs $b: residual differences after substitution = ", d, ", all zero: ", all(x -> isequal(x, 0), Symbolics.unwrap.(d)))
end
println()
for n in F.famousProblemNames()
    P = F.famousProblems(n)
    miss = String[]
    for d in P.domains
        try F.famousEquations(d.equation) catch; push!(miss, "entry " * d.equation) end
    end
    for c in vcat([i.condition for i in P.interfaces], [b.condition for b in P.boundaries])
        isempty(c) && continue
        try F.famousBoundaryConditions(c) catch; push!(miss, "BC " * c) end
    end
    println("PROBLEM $n: ", isempty(miss) ? "all entries and BCs exist" : "missing: " * join(miss, ", "))
end
print(F.describeProblem(F.famousProblems("2DfluteUP")))
M = F.problemMassFields(Dict(:ρ => [2.0, 3.0], :γ => 0.1, :λ => 1.0), 2.0)
println("problemMassFields ρω² = ", M[:ρω²], " (expected ", -4 .* [2.0, 3.0] .+ im * 2 * 0.1 .* [2.0, 3.0], ")")
rng = MersenneTwister(1); blocks = [sprand(rng, 5, 5, 0.5) + 5I for _ in 1:4]
C = Dict((p, q) => sprand(rng, 5, 5, 0.3) for p in 1:4, q in 1:4 if abs(p - q) == 1)
cp = F.ParameterCoupling(parameters = (:m,), kind = :custom, block = (p, q) -> get(C, (p, q), nothing), reach = 1)
A, off = F.assembleCoupled(blocks, cp)
D = zeros(ComplexF64, 20, 20)
for p in 1:4, q in 1:4
    blk = p == q ? Matrix(blocks[p]) : (haskey(C, (p, q)) ? Matrix(C[(p, q)]) : zeros(5, 5))
    D[off[p]+1:off[p+1], off[q]+1:off[q+1]] .= blk
end
@printf("assembleCoupled vs dense reference: max |Δ| = %.1e\n", maximum(abs, Matrix(A) .- D))
