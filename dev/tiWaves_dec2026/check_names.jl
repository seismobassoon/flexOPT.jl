# Every anisotropic entry exists as Hetero and Homo with the same materials; in a homogeneous medium both
# recipes give the same operator (recipes built for the entries named on the command line).
include(joinpath(@__DIR__, "env.jl"))
names_ = String[]
for tag in ("Time", "Freq")
    append!(names_, ["2DelasticPSV$(tag)Aniso", "2p5Delastic$(tag)Aniso", "2p5Delastic$(tag)AnisoGeneral", "3Delastic$(tag)Aniso"])
end
for L in 1:3
    append!(names_, ["2DviscoelasticPSVTimeAnisoL$L", "2p5DviscoelasticTimeAnisoL$L", "2p5DviscoelasticTimeAnisoGeneralL$L", "3DviscoelasticTimeAnisoL$L"])
end
bare(vars) = sort([String(first(split(string(v), '('))) for v in vars])
for name in names_
    a, b = first(flexOPT.famousEquations(name * "Hetero")), first(flexOPT.famousEquations(name * "Homo"))
    bare(a.vars) == bare(b.vars) || error("$name: different materials")
end
println(length(names_), " pairs Hetero / Homo: same materials")
for name in (isempty(ARGS) ? ["2DelasticPSVTimeAniso", "2DelasticPSVFreqAniso", "2DviscoelasticPSVTimeAnisoL1", "2p5DelasticTimeAniso"] : ARGS)
    n = 9; full(x) = fill(x, n, n); c = map(full, (A=9.0, C=6.0, F=1.8, L=1.6, N=2.6))
    visco = occursin("visco", name); kw = visco ? (yields=[map(x -> 0.1 .* x, c)], rates=[0.2]) : (;)
    built = map(("Hetero", "Homo")) do suffix
        local r, ch
        t = @elapsed ((r, ch) = tiRecipe(name * suffix))
        lin = tiAssemble(r, tiModels(ch.vars; c..., axis=(sind(20), 0.0, cosd(20)), inertia=full(1.3), k=0.4, kw...); shape=(n, n))
        (t, lin.A_unknown)
    end
    A, B = built[1][2], built[2][2]
    ps = [(i - 1) + n * (j - 1) + 1 for i in 3:n-2 for j in 3:n-2]; nf = size(A, 1) ÷ n^2
    rows = [(p - 1) * nf + f for p in ps for f in 1:nf]
    @printf("%-32s Hetero %.1f s, Homo %.1f s, relative difference %.1e\n", name, built[1][1], built[2][1], norm(A[rows, :] - B[rows, :]) / norm(A[rows, :]))
end
