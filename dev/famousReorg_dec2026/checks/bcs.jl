# dev/famousReorg_dec2026/checks/bcs.jl -- step B2 check of the BC gallery (28 Dec 2026, Claude-authored)
# FLEXOPT_ROOT = the repository (or a test root); BC_OUT = file for the text of every BC. Every BC builds; its text
# (string of every field of the returned object) is saved, to compare old names before and after B2; the _m
# variants equal the ω versions with ρfω² = −ρf ω², mwh = −ω² ρw h.
ROOT = ENV["FLEXOPT_ROOT"]; OUT = ENV["BC_OUT"]
Sys.isapple() && (using Metal)
include(joinpath(ROOT, "src", "batchFiles", "batchGPU.jl")); include(joinpath(ROOT, "src", "commonBatchs.jl"))
include(joinpath(ROOT, "src", "flexOPT.jl"))
using .commonBatchs, .flexOPT, Symbolics, Serialization
const F = flexOPT
bcnames = sort([String(T.parameters[1])[4:end] for m in methods(F.famousBoundaryCondition)
    for T in (m.sig.parameters[2],) if T isa DataType && T <: Val && !isempty(T.parameters)])
txt = Dict{String,String}()
for n in bcnames
    r = try
        b = F.famousBoundaryConditions(n)
        txt[n] = b isa NamedTuple ? join([string(k, " = ", repr(v)) for (k, v) in pairs(b)], "\n") : repr(b)
        "ok"
    catch e; "ERROR " * first(sprint(showerror, e), 150) end
    println("BC $n: $r")
end
println("BCs: $(length(bcnames)), built: $(length(txt))")
serialize(OUT, txt)
@variables x z ω ρw h
@variables ρf(x,z) ρfω²(x,z) mwh(x,z)
for (a, b, sub) in (("fluidSolidUPFreq2D", "fluidSolidUPFreq2D_m", Dict(ρfω² => -ρf * ω^2)),
                    ("oceanMassLoadFreq2D", "oceanMassLoadFreq2D_m", Dict(mwh => -ω^2 * ρw * h)))
    (a in bcnames && b in bcnames) || continue
    A = F.famousBoundaryConditions(a); B = F.famousBoundaryConditions(b)
    d = [Symbolics.simplify(Symbolics.expand(ra - Symbolics.substitute(rb, sub))) for (ra, rb) in zip(A.residuals, B.residuals)]
    println("BC $a vs $b: all residual differences zero: ", all(x -> isequal(x, 0), Symbolics.unwrap.(d)))
end
