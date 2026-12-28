# dev/cutCells/nitsche3D/compareRunsE.jl (as compareRuns.jl, relative differences in e-notation; 22 Dec 2026) <reference log> <logs...>: relative L2 difference of the raw traces of two run3D runs on the same
# box (three components, whole duration), all common receivers (Claude, 21 Dec 2026)
import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."); io=devnull)
using JLD2, Printf, Statistics
rd(f) = (m = match(r"-> (\S+run3D_[0-9a-f]+\.jld2)", read(f, String)); m === nothing && error("no result in $f"); d = load(m[1]); haskey(d, "traces") ? d : first(values(d)))
R = rd(ARGS[1])
for f in ARGS[2:end]
    D = rd(f); ks = sort(collect(intersect(keys(R["traces"]), keys(D["traces"])))); n = min(length(R["times"]), length(D["times"]))
    e = map(ks) do k
        r = R["traces"][k]; d = D["traces"][k]
        sqrt(sum(sum(abs2, getproperty(d, c)[1:n] .- getproperty(r, c)[1:n]) for c in (:u1, :u2, :un)) / sum(sum(abs2, getproperty(r, c)[1:n]) for c in (:u1, :u2, :un)))
    end
    @printf("%s\n   vs %s: ", basename(f), basename(ARGS[1])); for (k, x) in zip(ks, e); @printf("%s %.1e  ", k, x); end; println()
end
