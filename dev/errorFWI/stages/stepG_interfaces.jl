# Step G2 -- known interfaces of Marmousi-2 (polygon edges of the specfem2d mesh), ranked by their SH contrast. Reads only.
#   run.jl stepG interfaces
include(joinpath(EF_DIR, "lib", "marmousiMesh.jl")); using CairoMakie
function interfaces()
    out = mkpath(joinpath(EF_OUT, "stepG")); P = joinpath(MARM_MESH, "MESH-default"); rd(f) = split(read(joinpath(P, f), String))
    c = parse.(Float64, rd("nodes_coords_file")[2:end]); X, Z = c[1:2:end], maximum(c[2:2:end]) .- c[2:2:end]; e = reshape(parse.(Int, rd("mesh_file")[2:end]), 4, :); m = parse.(Int, rd("materials_file")); mat = meshMaterials()
    side = Dict{NTuple{2,Int},Vector{Int}}(); for q in axes(e, 2), a in 1:4; push!(get!(side, minmax(e[a, q], e[mod1(a + 1, 4), q]), Int[]), m[q]); end
    seg = NamedTuple[]
    for ((a, b), p) in side; length(p) == 2 && p[1] != p[2] || continue; z = (Z[a] + Z[b]) / 2; A, B = rockAt(mat, p[1], z), rockAt(mat, p[2], z); Ia, Ib = A[3] * A[2], B[3] * B[2]
        push!(seg, (; a, b, p=minmax(p...), L=hypot(X[a] - X[b], Z[a] - Z[b]), R=240 in p ? 1.0 : abs(Ia - Ib) / (Ia + Ib), dμ=2abs(A[3] * A[2]^2 - B[3] * B[2]^2) / (A[3] * A[2]^2 + B[3] * B[2]^2), dρ=2abs(A[3] - B[3]) / (A[3] + B[3]))); end
    sea = filter(s -> 240 in s.p, seg); sol = filter(s -> !(240 in s.p), seg); tot = sum(s.L for s in sol); println("sea floor $(sum(s.L for s in sea)) m; solid-solid $(tot/1e3) km, $(length(unique(s.p for s in sol))) pairs of polygons")
    adj = Dict{Int,Set{Int}}(); for q in axes(e, 2), n in e[:, q]; push!(get!(adj, n, Set{Int}()), m[q]); end
    inW(n) = 9000 <= X[n] <= 10800 && 1100 <= Z[n] <= 2900
    println("junctions of 3 or more polygons: $(count(s -> length(s) >= 3, values(adj))) (window of steps E, F: $(count(n -> length(adj[n]) >= 3 && inW(n), keys(adj))))"); rows = NamedTuple[]
    for t in (0.0, 0.01, 0.02, 0.05, 0.1, 0.2); k = filter(s -> s.R >= t, sol); w = filter(s -> inW(s.a), k); deg = Dict{Int,Int}(); for s in k, n in (s.a, s.b); deg[n] = get(deg, n, 0) + 1; end
        push!(rows, (; threshold=t, km=sum(s.L for s in k) / 1e3, percent=100sum(s.L for s in k) / tot, pairs=length(unique(s.p for s in k)), junctions=count(>=(3), values(deg)), ends=count(==(1), values(deg)), window_km=sum(s.L for s in w; init=0.0) / 1e3, window_pairs=length(unique(s.p for s in w)), window_junctions=count(n -> deg[n] >= 3 && inW(n), keys(deg)))); println(rows[end]); end
    open(io -> (println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows)), joinpath(out, "interfaces.csv"), "w")
    # layer thickness: vertical runs of one polygon on a 2.5 m grid
    d = 2.5; G, _ = meshIndex(d); for t in (0.0, 0.05); th = Float64[]; tw = Float64[]
        for i in axes(G, 1)[1:4:end]; j0 = 0; for j in 191:size(G, 2)-1; p, r = G[i, j], G[i, j+1]; p == r && continue; z = (j - 0.5) * d; A, B = rockAt(mat, p, z), rockAt(mat, r, z); I1, I2 = A[2] * A[3], B[2] * B[3]; abs(I1 - I2) / (I1 + I2) >= t || continue; j0 > 0 && (push!(th, (j - j0) * d); 9000 <= (i - 1) * d <= 10800 && 1100 <= z <= 2900 && push!(tw, th[end])); j0 = j; end; end
        println("vertical thickness between interfaces with R >= $t (m), quantiles 1,5,25,50 %: ", quantile(th, [0.01, 0.05, 0.25, 0.5]), " window ", quantile(tw, [0.01, 0.05, 0.25, 0.5]), " below 25 m: ", count(<(25), th) / length(th), " window ", count(<(25), tw) / length(tw)); end
    fig = Figure(size=(1500, 1000)); for (k, t) in enumerate((0.0, 0.05, 0.1)); ax = Axis(fig[k, 1], yreversed=true, aspect=DataAspect(), ylabel="depth (km)", xlabel=k == 3 ? "x (km)" : "", title=k == 1 ? "all known interfaces" : "SH reflection coefficient ≥ $t"); K = filter(s -> s.R >= t, sol)
        global ls = linesegments!(ax, [Point2f(X[n] / 1e3, Z[n] / 1e3) for s in K for n in (s.a, s.b)], color=[s.R for s in K for _ in 1:2], colorrange=(0, 0.3), colormap=:turbo, linewidth=1.2); linesegments!(ax, [Point2f(X[n] / 1e3, Z[n] / 1e3) for s in sea for n in (s.a, s.b)], color=:black, linewidth=3); poly!(ax, Rect(9, 1.1, 1.8, 1.8), color=:transparent, strokecolor=:magenta, strokewidth=2); ylims!(ax, 3.5, 0); xlims!(ax, 0, 17); end
    Colorbar(fig[1:3, 2], ls, label="|R| for SH at normal incidence (black: sea floor)"); save(joinpath(out, "interfaces.png"), fig)
end
