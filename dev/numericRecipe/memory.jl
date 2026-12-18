# dev/numericRecipe/memory.jl (Claude, 17 Dec 2026): memory of the 3-D OPT5 cut-cell scheme
using flexOPT, Printf
include(joinpath(@__DIR__, "cases.jl"))
p = copy(cases[get(ARGS, 1, "elastic3D_OPT5")])
gb(x) = x / 2^30
@printf("start: maxrss %.1f GB\n", gb(Sys.maxrss()))
t = @elapsed scheme = flexOPT.CutCellScheme(p)
@printf("CutCellScheme %.0f s: maxrss %.1f GB, summarysize %.2f GB\n", t, gb(Sys.maxrss()), gb(Base.summarysize(scheme)))
for (i, b) in enumerate(vcat(scheme.lhs, [scheme.rhs]))
    @printf("block %d: nα %d, table %s %.2f GB, C %s, Cc %s, pieces %s\n", i, length(b.alphaNodes),
        size(b.table), gb(sizeof(b.table)), size(b.C), size(b.Cc), [size(x) for x in b.spacePieces])
    nz = count(>(0), @view b.table[1, :, :])
    @printf("   used table entries %d of %d\n", nz, size(b.table, 2) * size(b.table, 3))
end
