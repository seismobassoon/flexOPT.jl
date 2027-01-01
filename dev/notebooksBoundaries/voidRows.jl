# dev/notebooksBoundaries/voidRows.jl -- how many rows of void ghostFreeSurface needs above the highest solid node
#   SCHEME=OPT3|OPT5 [STRONG=1] julia -t2 --project=. dev/notebooksBoundaries/voidRows.jl
# The equations of the solid nodes under a hill must not depend on the height of the grid: they are applied to one random field
# with n rows of void and compared with 9 rows. Found with Kirishima 3-D, where one row of void halved the amplitude of OPT3.
ENV["CASES"] = ""
source = first(split(read(joinpath(@__DIR__, "rayleigh2D.jl"), String), "# Rayleigh velocity"))
include_string(Main, String(source), joinpath(@__DIR__, "rayleigh2D.jl"))
using Random
hill(p, q) = q - h * (3.4exp(-(p / 5h)^2) + 0.15)              # highest solid node at z = 3h
function applied(rows)
    x = collect(-14:14) .* h; z = collect(-14:3+rows) .* h; o = ones(length(x), length(z))
    s = try
        ghostFreeSurface(recipe, parameters, [o, (vp^2 - 2vs^2) * (dt / h)^2 .* o, vs^2 * (dt / h)^2 .* o], hill, (x, z); strong)
    catch problem
        problem isa ArgumentError ? (return problem.msg) : rethrow()
    end
    NP = s.NpointsSpace; n = 2NP; solid = findall(vec(s.solid)); random(seed) = (Random.seed!(seed); u = zeros(n); for f in 0:1; u[solid .+ f*NP] .= randn(length(solid)); end; u)
    own = [(p - 1) * 2 + f for f in 1:2 for p in solid]
    full(v) = s.extension * v[[p + f * NP for f in 0:1 for p in solid]]      # ghosts from the solid values
    vcat((s.A_unknown*full(random(1)))[own], (s.L_known*vcat(full(random(2)), full(random(3))))[own])
end
reference = applied(9)
for rows in 1:6
    a = applied(rows)
    println("VOID $scheme$(strong ? " strong" : ""), $rows rows: ", a isa String ? "refused ($a)" : @sprintf("relative difference %.1e", norm(a - reference) / norm(reference)))
end
