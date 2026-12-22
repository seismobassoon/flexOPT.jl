# W1: SGT disks (receiver side once, source side once per depth), one file per frequency.
weEv = weEvents(CFG, weR)
weDisks = vcat([(:force, weR)], [(:moment, r) for r in sort(unique(e.S.r for e in weEv); rev=true)])
weSys = weSystems(CFG, weModel)
for (i, (family, rs)) in enumerate(weDisks)
    weJob in (0, i) && computeSGTs(CFG, weVox, weModel, weSys, family, rs)
end
