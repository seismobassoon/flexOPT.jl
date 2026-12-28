# dev/famousReorg_dec2026/checks/entries.jl -- check 0 of the reorganisation (28 Dec 2026, Claude-authored)
#
# Loads flexOPT from FLEXOPT_ROOT (the repository, or a famousReorgRoot test root with the mirror) and writes, for
# every gallery name of NAMES_FILE (one per line), the printed entry (exprs, fields, vars, ext...) or the error, to
# ENTRIES_OUT (Serialization). compareEntries.jl then compares the src run (old names) with the mirror run.
using Serialization
ROOT = ENV["FLEXOPT_ROOT"]; OUT = ENV["ENTRIES_OUT"]
Sys.isapple() && (using Metal)
include(joinpath(ROOT, "src", "batchFiles", "batchGPU.jl"))
include(joinpath(ROOT, "src", "commonBatchs.jl"))
include(joinpath(ROOT, "src", "flexOPT.jl"))
using .commonBatchs, .flexOPT, Symbolics
const F = flexOPT
function allNames()
    ns = String[]
    for m in methods(F.famousEquation)
        T = m.sig.parameters[end]
        (T isa DataType && T <: Val && !isempty(T.parameters) && T.parameters[1] isa Symbol) || continue
        s = String(T.parameters[1]); startswith(s, "eq_") && push!(ns, s[4:end])
    end
    sort(unique(ns))
end
names = ENV["NAMES_FILE"] == "all" ? allNames() : filter(!isempty, strip.(readlines(ENV["NAMES_FILE"])))
res = Dict{String,Any}()
for n in names
    r = try
        e, ext = F.famousEquations(String(n))
        (exprs = string(e.exprs), fields = string(e.fields), vars = string(e.vars), coords = string(e.coordinates),
         ext = string(ext.exprs), extfields = string(ext.fields), extvars = string(ext.vars))
    catch err
        (err = first(sprint(showerror, err), 300),)
    end
    res[String(n)] = r
    println(hasproperty(r, :err) ? "ENTRY $n: ERROR $(r.err)" : "ENTRY $n: ok")
end
serialize(OUT, res)
