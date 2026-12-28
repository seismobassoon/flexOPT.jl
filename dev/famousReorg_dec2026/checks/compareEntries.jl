# dev/famousReorg_dec2026/checks/compareEntries.jl -- compares entries.jl outputs (src run vs mirror run)
# usage: julia compareEntries.jl entries_src.jls entries_mirror.jls  (needs no flexOPT: strings only)
using Serialization
src = deserialize(ARGS[1]); mir = deserialize(ARGS[2])
include(joinpath(@__DIR__, "..", "tools", "aliasTable.jl"))      # ALIASES, FROZEN (same tables as the new block)
same(a, b) = !hasproperty(a, :err) && !hasproperty(b, :err) && a == b
nok = 0; nbad = 0
for (old, new) in sort(collect(ALIASES))
    haskey(src, old) || continue          # dev-only names (2.5-D) are not in the src run
    a = src[old]; b = get(mir, new, (err = "missing",)); c = get(mir, old, (err = "missing",))
    okn = same(a, b); oka = same(a, c)
    global nok += okn && oka; global nbad += !(okn && oka)
    (okn && oka) || println("ALIAS $old → $new: new same as src $okn, alias same as src $oka")
end
for old in sort(collect(keys(FROZEN)))
    s = same(src[old], get(mir, old, (err = "missing",)))
    global nok += s; global nbad += !s
    s || println("FROZEN $old changed")
end
for n in sort(collect(keys(src)))
    haskey(ALIASES, n) || haskey(FROZEN, n) || (same(src[n], get(mir, n, (err = "missing",))) ? (global nok += 1) : (println("OTHER $n differs"); global nbad += 1))
end
println("entries: $nok identical as expected, $nbad not; mirror names $(length(mir)), src names $(length(src))")
