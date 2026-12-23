# Figures of outputs/figures: one column, large type, French labels, drawn from the results already computed (julia --project=. dev/errorFWI/stages/figures_phone.jl).
include("../lib/bootstrap.jl"); include("../lib/recipes.jl"); include("../lib/loadFlexOPT.jl"); include("../lib/sh2D.jl"); using JLD2, Statistics, Printf
include("stepB1.jl"); include("stepB2.jl"); include("stepE.jl"); include("stepF.jl"); include("stepG_seafloor.jl"); include("stepH_marmousi.jl"); include("stepH_water.jl")
const P_OUT = mkpath(joinpath(EF_OUT, "figures")); const OK = (CONVcons=("#D55E00", "CONV"), OPT3w=("#009E73", "OPT3"), OPT5w=("#0072B2", "OPT5")); sv(n, f; px=1.6) = (for k in 1:5; try; save(joinpath(P_OUT, n), f; px_per_unit=px); break; catch e; (k == 5 || !(e isa SystemError)) && rethrow(); sleep(2); end; end; println("saved ", n, " ", filesize(joinpath(P_OUT, n)) ÷ 1000, " kB"))
set_theme!(fontsize=24); leg(gp, el, lab; kw...) = Legend(gp, el, lab; orientation=:horizontal, framevisible=false, tellheight=true, kw...); ln(c, w) = LineElement(color=c, linewidth=w)
const M = simplifiedModel()
function figModel()
    fig = Figure(size=(1000, 1500)); xs = 0:0.5:M_LX/M_D; zs = 0:0.5:M_LZ/M_D; kx(a) = 1.5 + a * M_D / 1e3; kz(b) = 0.4 + b * M_D / 1e3; V = [(r = regionAt(M, x, z); r == 0 ? NaN : vsAt(M, r, x, z) * M.c0) for x in xs, z in zs]
    ax = Axis(fig[1, 1], yreversed=true, title="Vs du modèle simplifié (Marmousi-2)", xlabel="x (km)", ylabel="profondeur (km)"); hm = heatmap!(ax, kx.(xs), kz.(zs), V; nan_color=:lightblue); for k in eachindex(M.z); lines!(ax, kx.(xs), [kz(zAt(M, k, x)) for x in xs]; color=:black, linewidth=3); end
    hlines!(ax, [0.475]; color=:black, linewidth=3); scatter!(ax, [(kx(p[1]), kz(p[2])) for p in M_REC]; color=:white, strokewidth=2, markersize=15); scatter!(ax, [(kx(p[1]), kz(p[2])) for p in M_SRC]; marker=:star5, color=:red, strokecolor=:white, strokewidth=1, markersize=34); limits!(ax, 1.5, 4.5, 3.1, 0.4); Colorbar(fig[1, 2], hm, label="Vs (m/s)")
    leg(fig[2, 1:2], [ln(:black, 3), MarkerElement(marker=:star5, color=:red, markersize=28), MarkerElement(marker=:circle, color=:white, strokewidth=2, markersize=15), PolyElement(color=:lightblue)], ["interface nette", "source", "capteurs", "eau"])
    d = 6.25; G, _ = meshIndex(d); mat = meshMaterials(); i = round(Int, 3000 / d) + 1; zz = 481.25:d:3100; ax = Axis(fig[3, 1:2], yreversed=true, title="Vs à x = 3 km", xlabel="Vs (m/s)", ylabel="profondeur (km)"); lines!(ax, [rockAt(mat, G[i, round(Int, z / d)+1], z)[2] for z in zz], zz ./ 1e3; color=:gray, linewidth=2.5, label="polygones d'origine"); lines!(ax, [vsAt(M, regionAt(M, 120.0, (z - 400) / M_D), 120.0, (z - 400) / M_D) * M.c0 for z in zz], zz ./ 1e3; color=:red, linewidth=3, label="modèle simplifié"); axislegend(ax; position=:lb); rowsize!(fig.layout, 3, Relative(0.36)); sv("1_modele.png", fig)
end
function figWiggles()
    R = mLoad(:OPT5w, :ref, 0.5)["u"]; t = (0:size(R, 2)-1) .* 0.16 .* M_D ./ M.c0
    for (r, z, n) in ((1:11, 500, "2a_traces_500m.png"), (12:22, 2600, "2b_traces_2600m.png")); sc = 0.9 / maximum(abs, R[r, :]); fig = Figure(size=(1000, 1800))
        for (i, (k, lab)) in enumerate(((:none, "Vs = 0 dans l'eau, sans condition"), (:cond, "avec condition au fond marin")))
            ax = Axis(fig[i+1, 1], title="Capteurs à $z m, $lab", xlabel="temps (s)", ylabel="x du capteur (km)", yticks=(1:2:11, string.(1.75 .+ 0.25 .* (0:2:10)))); limits!(ax, 1.4, 3.67, -0.15, 12.1)
            for (n, q) in enumerate(r); lines!(ax, t, n .+ sc .* R[q, :]; color=:black, linewidth=5); for s in keys(OK); y = sc .* mLoad(s, k, 1.0)["u"][q, :]; b = findfirst(>(1.3), abs.(y)); m = b === nothing ? length(y) : b; lines!(ax, t[1:m], n .+ y[1:m]; color=OK[s][1], linewidth=2.4); end; end; end
        leg(fig[1, 1], [ln(:black, 5); [ln(OK[s][1], 3) for s in keys(OK)]], ["référence"; [OK[s][2] for s in keys(OK)]]); sv(n, fig); end
end
function figInterfaces()
    P = joinpath(MARM_MESH, "MESH-default"); rd(f) = split(read(joinpath(P, f), String)); c = parse.(Float64, rd("nodes_coords_file")[2:end]); X, Z = c[1:2:end], maximum(c[2:2:end]) .- c[2:2:end]; e = reshape(parse.(Int, rd("mesh_file")[2:end]), 4, :); m = parse.(Int, rd("materials_file")); mat = meshMaterials(); side = Dict{NTuple{2,Int},Vector{Int}}()
    for q in axes(e, 2), a in 1:4; push!(get!(side, minmax(e[a, q], e[mod1(a + 1, 4), q]), Int[]), m[q]); end; S = []
    for ((a, b), p) in side; length(p) == 2 && p[1] != p[2] && !(240 in p) || continue; z = (Z[a] + Z[b]) / 2; A = rockAt(mat, p[1], z); B = rockAt(mat, p[2], z); push!(S, (a, b, abs(A[3] * A[2] - B[3] * B[2]) / (A[3] * A[2] + B[3] * B[2]))); end
    fig = Figure(size=(1000, 1700)); local l; for (k, t) in enumerate((0.0, 0.05, 0.1, 0.2)); K = filter(s -> s[3] >= t, S); ax = Axis(fig[k, 1], yreversed=true, ylabel="profondeur (km)", xlabel=k == 4 ? "x (km)" : "", title=@sprintf("%s : %.0f km", k == 1 ? "toutes les interfaces" : "coefficient de réflexion SH ≥ $(replace(string(t), "." => ","))", sum(hypot(X[a] - X[b], Z[a] - Z[b]) for (a, b, _) in K) / 1e3)); limits!(ax, 0, 17, 3.5, 0)
        l = linesegments!(ax, [Point2f(X[n] / 1e3, Z[n] / 1e3) for s in K for n in s[1:2]]; color=[s[3] for s in K for _ in 1:2], colorrange=(0, 0.3), colormap=:turbo, linewidth=k == 1 ? 1.3 : 2.4); hlines!(ax, [0.475]; color=:black, linewidth=5); poly!(ax, Rect(1.5, 0.4, 3.0, 2.7); color=:transparent, strokecolor=:magenta, strokewidth=4); end
    Colorbar(fig[5, 1], l; vertical=false, label="coefficient de réflexion SH, incidence normale (noir : fond marin)"); sv("3_interfaces.png", fig; px=1.3)
end
function figSeafloor()
    K = merge([JLD2.load(gFile(θ), "keepT") for θ in (0.0, 25.0)]...); fig = Figure(size=(1000, 1800)); L = (((:OPT3w, false), "#D55E00", 2.6, "OPT3 sans condition"), ((:OPT5w, true), "#0072B2", 2.6, "OPT5 avec condition"), ((:OPT3w, true), "#009E73", 2.6, "OPT3 avec condition"))
    for (i, θ) in enumerate((0.0, 25.0)); x = K[θ, :OPT5w, true][2]; a = 0.45 / maximum(abs, x); ax = Axis(fig[i+1, 1], title="Fond marin incliné de $(Int(θ))°, 10 points par longueur d'onde", xlabel="temps (unité : h / c)", ylabel="numéro du capteur", yticks=1:6); xlims!(ax, 20, 62)
        for r in axes(x, 1); y = K[θ, :OPT5w, true]; lines!(ax, (0:size(x, 2)-1) .* y[3], r .+ a .* x[r, :]; color=:black, linewidth=6); for (k, c, w, _) in L; u, _, dt = K[θ, k...]; lines!(ax, (0:size(u, 2)-1) .* dt, r .+ a .* u[r, :]; color=c, linewidth=w); end; end; end
    leg(fig[1, 1], [ln(:black, 6); [ln(l[2], 3) for l in L]], ["exact"; [l[4] for l in L]]; nbanks=2); sv("4_fond_marin.png", fig)
end
function figNitsche()
    Y = JLD2.load(joinpath(EF_CACHE, "stepH_25.0.jld2"), "out"); e = Y[:exact, 1.0]; a = 0.9 / maximum(abs, e); S, φ, _, _ = interfaceCase(25.0); D = lightDisc(conservativeRecipe(), S, 1.0; C=H_C); m = twoMedia(D, φ, H_A, H_B); A = consFD(D, m...); u = labForward(TimeSim(D.g, Entry[], D.n, A..., lu(A[1]), D.nt, D.dt), gammaSource(D, S, S.src[1]); rec=[node(D, r) for r in S.rec]).traces; println("CONV error ", norm(u - e) / norm(e))
    t = (0:size(e, 2)-1) .* D.dt; T = (("sans traitement de l'interface", (("#D55E00", u), ("#009E73", Y[:OPT3w, :plain, 0, 1.0].u), ("#0072B2", Y[:OPT5w, :plain, 0, 1.0].u))), ("avec Nitsche-OPT", (("#009E73", Y[:OPT3w, :nitsche, 2, 1.0].u), ("#0072B2", Y[:OPT5w, :nitsche, 4, 1.0].u))))
    fig = Figure(size=(1000, 1950)); for (i, (lab, L)) in enumerate(T); ax = Axis(fig[i+1, 1], title="Interface inclinée de 25°, $lab", xlabel="temps (unité : h / c)", ylabel="numéro du capteur", yticks=1:10); limits!(ax, 22, 62, 0.3, 11.2); for r in axes(e, 1); lines!(ax, t, r .+ a .* e[r, :]; color=:black, linewidth=5.5); for (c, y) in L; lines!(ax, t, r .+ a .* y[r, :]; color=c, linewidth=2.4); end; end; end
    leg(fig[1, 1], [ln(:black, 5.5), ln("#D55E00", 3), ln("#009E73", 3), ln("#0072B2", 3)], ["exact", "CONV", "OPT3", "OPT5"]); sv("5_nitsche_interface.png", fig)
end
map2(gp, x, z, A, lim, t; kw...) = (ax = Axis(gp; yreversed=true, aspect=DataAspect(), title=t, kw...); heatmap!(ax, x, z, A; colormap=:balance, colorrange=(-lim, lim)); ax)
function figBiasMarmousi()
    D = e_disc(medium(), :OPT3w, 1); ins = vec(e_inside(D)); P = 100Matrix(basisMatrix(Basis(E_S, 12.0), D))[ins, :]; x, z = (14:58) .* 0.025 .+ E_X0 / 1e3, (14:58) .* 0.025 .+ E_Z0 / 1e3; fig = Figure(size=(1000, 960))
    for q in (1, 2); b, a = [reshape(P * JLD2.load(f_fwi(X, 1e-3, 0.0, q), "m"), 45, 45) for X in (:CONVfd, :OPT3w)]; lim = maximum(abs, b); println("bias rms h/", q, " CONV ", sqrt(mean(abs2, b)), " OPT3 ", sqrt(mean(abs2, a)), " max ", lim)
        for (j, (A, n)) in enumerate(((b, "CONV"), (a, "OPT3"))); map2(fig[q, j], x, z, A, lim, "$n, h = $(q == 1 ? "25" : "12,5") m"; xlabel="x (km)", ylabel=j == 1 ? "profondeur (km)" : "", xticks=9.4:0.4:10.4); end; Colorbar(fig[q, 3], colormap=:balance, colorrange=(-lim, lim), label="erreur sur μ (%)"); end; sv("6_biais_marmousi_lisse.png", fig)
end
function figBiasHomog()
    D = Disc(b_recipe(:OPT3w), B2_S, 1.0); Φ = basisMatrix(b2_basis(), D); f(s) = (r = JLD2.load(b2_file("homog", s)); 100reshape(Φ * (r["m"] - r["mt"]), D.g.nx, D.g.nz)); b, a = f(:CONVfd), f(:OPT3w); i = 15:59; lim = maximum(abs, b[i, i]); println("homog rms CONV ", sqrt(mean(abs2, b[i, i])), " OPT3 ", sqrt(mean(abs2, a[i, i])), " centre ", b[37, 37], " ", a[37, 37])
    fig = Figure(size=(1000, 560)); for (j, (A, n)) in enumerate(((b, "CONV"), (a, "OPT3"))); ax = map2(fig[1, j], 0:72, 0:72, A, lim, "$n, 10 points par λ"; xlabel="x (mailles)", ylabel=j == 1 ? "z (mailles)" : ""); scatter!(ax, B2_S.rec; color=:black, markersize=8); scatter!(ax, B2_S.src; color=:black, marker=:star5, markersize=24); end; Colorbar(fig[1, 3], colormap=:balance, colorrange=(-lim, lim), label="erreur sur μ (%)")
    leg(fig[2, 1:3], [MarkerElement(marker=:star5, color=:black, markersize=22), MarkerElement(marker=:circle, color=:black, markersize=9)], ["sources", "capteurs"]); sv("7_biais_homogene.png", fig)
end
foreach(f -> f(), (figModel, figWiggles, figInterfaces, figSeafloor, figNitsche, figBiasMarmousi, figBiasHomog))
