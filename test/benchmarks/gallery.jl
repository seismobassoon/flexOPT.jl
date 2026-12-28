# Every entry of famousEquations can be built.
let names = String[], failures = String[]
    for m in methods(flexOPT.famousEquation)
        T = m.sig.parameters[end]
        T isa DataType && T <: Val && !isempty(T.parameters) && T.parameters[1] isa Symbol || continue
        s = String(T.parameters[1]); startswith(s, "eq_") && push!(names, s[4:end])
    end
    sort!(unique!(names))
    for name in names
        try
            flexOPT.famousEquations(name)
        catch err
            push!(failures, name); println("   ", name, ": ", first(sprint(showerror, err), 200))
        end
    end
    println("   ", length(names) - length(failures), " of ", length(names), " entries of famousEquations build")
    @test !isempty(names)
    @test isempty(failures)
    append!(FAILED, "gallery " .* failures)
end
