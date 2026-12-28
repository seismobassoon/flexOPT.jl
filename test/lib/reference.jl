# test/lib/reference.jl -- comparison of a measured value with test/reference.toml

const REFERENCE = TOML.parsefile(joinpath(@__DIR__, "..", "reference.toml"))
const MEASURED = Pair{String,Float64}[]
const FAILED = String[]
const SKIPPED = String[]

"""
    check(name, value)

Compare `value` with the entry `name = [reference, relative tolerance]` of reference.toml, print one line and
record the test. Both directions count: an error that becomes smaller also means that the numerics changed.
"""
function check(name::AbstractString, value::Real)
    push!(MEASURED, name => Float64(value))
    haskey(REFERENCE, name) || (@printf("   %-58s %.6e   NO REFERENCE\n", name, value); push!(FAILED, name);
        return @test haskey(REFERENCE, name))
    ref, rtol = REFERENCE[name]
    ok = isfinite(value) && abs(value - ref) <= rtol * abs(ref)
    note = ok ? "ok" : !isfinite(value) ? "FAILED (not finite)" : abs(value) < abs(ref) ? "CHANGED (smaller)" : "FAILED (larger)"
    @printf("   %-58s %.6e   reference %.6e ± %g %%   %s\n", name, value, ref, 100rtol, note)
    ok || push!(FAILED, name)
    return @test ok
end

"Theoretical statement: the observed order of convergence is at least `expected - margin`."
function checkOrder(name::AbstractString, observed::Real, expected::Real; margin=0.3)
    ok = observed >= expected - margin
    @printf("   %-58s order %.2f, theory %g   %s\n", name, observed, expected, ok ? "ok" : "FAILED")
    ok || push!(FAILED, name * " (order)")
    return @test ok
end

"Exact property (round-off level): |value| <= bound."
function checkSmall(name::AbstractString, value::Real, bound::Real)
    ok = abs(value) <= bound
    @printf("   %-58s %.1e, bound %.0e   %s\n", name, value, bound, ok ? "ok" : "FAILED")
    ok || push!(FAILED, name)
    return @test ok
end

function skip(name, why)
    println("   ", name, ": skipped, ", why)
    push!(SKIPPED, name)
end

function writeLastRun(file)
    open(file, "w") do io
        println(io, "# measured values of the last run; copy a line into reference.toml only for a change that is wanted")
        for (name, value) in MEASURED
            tol = haskey(REFERENCE, name) ? REFERENCE[name][2] : 0.01
            println(io, "\"", name, "\" = [", value, ", ", tol, "]")
        end
    end
end

function printSummary()
    isempty(SKIPPED) || println("Skipped: ", join(SKIPPED, ", "))
    if isempty(FAILED) && PASSED
        println("RESULT: PASSED. This copy of flexOPT reproduces the reference results.")
    else
        println("RESULT: FAILED. ", isempty(FAILED) ? "A benchmark stopped with an error (see above)." : join(FAILED, "; "))
        println("If you did not change the code, please open an issue with this output: https://github.com/seismobassoon/flexOPT.jl/issues")
    end
end
