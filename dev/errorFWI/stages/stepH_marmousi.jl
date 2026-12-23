# Step H4 -- simplified Marmousi-2 in SH: water, flat sea floor (475 m) and the five interfaces of the window whose reflection coefficient exceeds 0.2 stay
# sharp, everything between two of them is smoothed (never across). ONE true model for all the operators. Lengths: h = 1 is 12.5 m.
include(joinpath(EF_DIR, "stages", "stepH_multi.jl")); include(joinpath(EF_DIR, "lib", "marmousiMesh.jl")); include(joinpath(EF_DIR, "lib", "marmousi.jl")); using Statistics
const M_X0, M_Z0, M_LX, M_LZ, M_D = 1500.0, 400.0, 3000.0, 2700.0, 12.5; const M_SEA = 475.0; const M_SIG = 50.0; const M_DT = 0.08
struct MModel; z::Vector{Vector{Float64}}; vs::Vector{Matrix{Float64}}; ρ::Vector{Matrix{Float64}}; d::Float64; x0::Float64; c0::Float64; ρ0::Float64; Rmin::Vector{Float64}; end
"Strong interfaces crossing the window (polygon edges chained by common nodes): depth on the x samples."
function strongCurves(xs; thr=0.2)
    P = joinpath(MARM_MESH, "MESH-default"); rd(f) = split(read(joinpath(P, f), String)); c = parse.(Float64, rd("nodes_coords_file")[2:end]); X, Z = c[1:2:end] .- minimum(c[1:2:end]), maximum(c[2:2:end]) .- c[2:2:end]
    e = reshape(parse.(Int, rd("mesh_file")[2:end]), 4, :); m = parse.(Int, rd("materials_file")); mat = meshMaterials(); side = Dict{NTuple{2,Int},Vector{Int}}(); for q in axes(e, 2), a in 1:4; push!(get!(side, minmax(e[a, q], e[mod1(a + 1, 4), q]), Int[]), m[q]); end
    adj = Dict{Int,Vector{Int}}(); R = Dict{NTuple{2,Int},Float64}()
    for ((a, b), p) in side; length(p) == 2 && p[1] != p[2] && !(240 in p) || continue; z = (Z[a] + Z[b]) / 2; A = rockAt(mat, p[1], z); B = rockAt(mat, p[2], z); r = abs(A[2] * A[3] - B[2] * B[3]) / (A[2] * A[3] + B[2] * B[3]); r >= thr || continue; R[(a, b)] = r; push!(get!(adj, a, Int[]), b); push!(get!(adj, b, Int[]), a); end
    seen = Set{Int}(); out = []; for n in keys(adj); n in seen && continue; st = [n]; cc = Int[]; while !isempty(st); k = pop!(st); k in seen && continue; push!(seen, k); push!(cc, k); append!(st, adj[k]); end
        minimum(X[cc]) <= xs[1] && maximum(X[cc]) >= xs[end] || continue; k = sort(cc; by=k -> X[k]); w = [q for q in k if xs[1] - 50 <= X[q] <= xs[end] + 50]; length(unique(round.(X[w]; digits=3))) == length(w) || println("   interface not single-valued in the window")
        any(q -> length(adj[q]) > 2, w) && println("   junction in the window"); S = Set(w); z = [(i = clamp(searchsortedlast(X[k], x), 1, length(k) - 1); Z[k[i]] + (Z[k[i+1]] - Z[k[i]]) * (x - X[k[i]]) / (X[k[i+1]] - X[k[i]])) for x in xs]; push!(out, (; z, R=minimum(r for ((a, b), r) in R if a in S))); end
    return sort(out; by=o -> mean(o.z))
end
function simplifiedModel()
    f = joinpath(EF_CACHE, "stepH_marm_model.jld2"); isfile(f) && (q = JLD2.load(f); return MModel((q[string(k)] for k in fieldnames(MModel))...))
    d = 6.25; x0 = M_X0 - 500; xs = collect(x0:d:M_X0+M_LX+500); nz = round(Int, 3500 / d) + 1; G, _ = meshIndex(d); mat = meshMaterials(); C = filter(o -> minimum(o.z) > M_SEA + 50 && maximum(o.z) < M_Z0 + M_LZ - 60, strongCurves(xs)); i0 = round(Int, x0 / d); nr = length(C) + 1; vs = Matrix{Float64}[]; ρ = Matrix{Float64}[]
    for r in 1:nr; V = zeros(length(xs), nz); W = zeros(length(xs), nz)
        for i in eachindex(xs); a = r == 1 ? M_SEA + 3 : C[r-1].z[i] + 3; b = r == nr ? 3490.0 : C[r].z[i] - 3; ks = [j for j in 1:nz if a <= (j - 1) * d <= b]; isempty(ks) && (ks = [round(Int, (a + b) / 2d) + 1])
            for j in 1:nz; k = clamp(j, ks[1], ks[end]); q = rockAt(mat, G[i+i0, k], (k - 1) * d); V[i, j] = q[2]; W[i, j] = q[3]; end; end
        push!(vs, gaussSmooth(V, M_SIG / d)); push!(ρ, gaussSmooth(W, M_SIG / d)); end
    z = [vec(gaussSmooth(repeat(o.z, 1, 60), M_SIG / d)[:, 30]) for o in C]; M = MModel(z, vs, ρ, d, x0, 1.0, 1.0, [o.R for o in C]); v = Float64[]; w = Float64[]
    for a in 0:12.5:M_LX, b in 0:12.5:M_LZ; r = regionAt(M, a / M_D, b / M_D); r == 0 || (push!(v, vsAt(M, r, a / M_D, b / M_D)); push!(w, ρAt(M, r, a / M_D, b / M_D))); end; M = MModel(z, vs, ρ, d, x0, minimum(v), mean(w), M.Rmin)
    jldsave(f; [k => getfield(M, k) for k in fieldnames(MModel)]...); println(@sprintf("simplified model: %d interfaces, Vs %.0f-%.0f m/s, mean ρ %.0f; smallest original R %s", length(z), extrema(v)..., mean(w), join(round.(M.Rmin; digits=2), " "))); return M
end
spl1(a, u) = (i0 = floor(Int, u); sum(a[i] * bs3(u - i) for i in i0-1:i0+2))
const M_SH = [0.0, 0.0]                                                           # downward shift (in cells of 12.5 m) of the interfaces and rock, and of the sea floor; source and receivers stay on their nodes
zAt(M, k, x) = (spl1(M.z[k], (M_X0 + M_D * x - M.x0) / M.d + 1) - M_Z0) / M_D + M_SH[1]
vsAt(M, r, x, z) = spl(M.vs[r], M.d, M_X0 + M_D * x - M.x0, M_Z0 + M_D * (z - M_SH[1])) / M.c0
ρAt(M, r, x, z) = spl(M.ρ[r], M.d, M_X0 + M_D * x - M.x0, M_Z0 + M_D * (z - M_SH[1])) / M.ρ0
const M_ZS = (M_SEA - M_Z0) / M_D; seaZ() = M_ZS + M_SH[2]
regionAt(M, x, z) = z < seaZ() - 1e-9 ? 0 : 1 + count(k -> z > zAt(M, k, x), eachindex(M.z))
levels(M) = Function[(x, z) -> (z - zAt(M, k, x)) / sqrt(1 + ((zAt(M, k, x + 0.5) - zAt(M, k, x - 0.5)))^2) for k in eachindex(M.z)]
const M_SRC = [(120.0, 72.0)]                                                     # x = 3000 m, depth 1300 m
const M_REC = [[(20.0 + 20i, 8.0) for i in 0:10]; [(20.0 + 20i, 176.0) for i in 0:10]]   # depths 500 m and 2600 m
mSetup(T=112.0) = Setup(M_LX / M_D, M_LZ / M_D, 0.1, 15.0, T, M_SRC, M_REC)
mDisc(s, h; T=112.0) = lightDisc(efRecipe(N_EQ, s, N_Δ), mSetup(T), h; C=M_DT)
shTag() = all(iszero, M_SH) ? "" : @sprintf("_sh%.4f_%.4f", M_SH...)
"One run; kind :ref (Nitsche + sea floor), :cond (sea floor only), :none (one operator, μ = 0 in the water). Traces every 0.16."
function mRun(s, kind, h; q=s === :OPT5w ? 4 : 2, keep=true)
    f = joinpath(EF_CACHE, "stepH_marm_$(s)_$(kind)_q$(q)_$(round(h; digits=4))$(shTag()).jld2"); keep && isfile(f) && return JLD2.load(f, "u")
    M = simplifiedModel(); D = mDisc(s, h); src = gammaSource(D, mSetup(), M_SRC[1]); rec = [node(D, r) for r in M_REC]; t0 = time()
    N = mSystem(M, D, s, kind, q); u, g = marchN(N, src, rec); t1 = time() - t0; st = round(Int, 0.16 / D.dt); u = u[:, 1:st:end]; blown = length(g) < D.nt - 2 ? length(g) : 0
    println(@sprintf("marm %s %s q %d h %.3f: %d nodes, %d steps, %.0f s, max|u| %.3g%s", s, kind, q, h, D.n, D.nt, t1, maximum(abs, u), blown > 0 ? "  DIVERGED at step $blown" : "")); flush(stdout); keep && jldsave(f; u, blown, g, dt=D.dt); return u
end
function mSystem(M, D, s, kind, q)
    pt(f) = gridOf(D, f); G = [(v = pt((x, z) -> vsAt(M, r, x, z)); ρ = pt((x, z) -> ρAt(M, r, x, z)); (μ=ρ .* v .^ 2, ρ=ρ)) for r in 1:length(M.z)+1]
    return operatorSystem(D, seaZ(), levels(M), pt((x, z) -> regionAt(M, x, z)), G, (μ=0.0, ρ=1010 / M.ρ0, slow=1010 / M.ρ0 * (291 / M.c0)^2), s, kind, q)
end
"Operator on a model given by regions (G[r] = (μ, ρ) grids extended everywhere, reg = region of each node, 0 in the water); kinds as mRun."
function operatorSystem(D, zs, φs, reg, G, water, s, kind, q; factor=true)
    sea(x, z) = z - zs + 1e-13; kind === :ref && return nitscheSim(D, φs, G, s; opt=NOpt(; q), sea, factor).sim; F(a) = factor ? lu(a) : nothing
    μ = [reg[i] == 0 ? water.μ : G[reg[i]].μ[i] for i in CartesianIndices(reg)]; ρ = [reg[i] == 0 ? water.ρ : G[reg[i]].ρ[i] for i in CartesianIndices(reg)]
    e = Set(edgeRows(D.g, 1)); free = [k for k in 1:D.n if !(k in e)]; wrap(B, fr=free) = (a = [m[fr, fr] for m in B]; CutSim(a[1], a[2], a[3], F(a[1]), nothing, ones(D.n), fr, D.nt, D.dt, 0.0, 0))
    if kind === :slow; k = [reg[i] == 0 ? water.slow : μ[i] for i in CartesianIndices(reg)]; return wrap(s === :CONVcons ? consFD(D, k, ρ) : recipeFD(D, k, ρ)); end      # ANOTHER model: a slow solid (Vs 291 m/s) instead of the water
    kind === :none && return wrap(s === :CONVcons ? consFD(D, μ, ρ) : recipeFD(D, μ, ρ))
    s === :CONVcons && return wrap(imageFD(D, μ, ρ, round(2zs / D.h) * D.h / 2))      # nearest position the image allows: on a node or half-way
    if s === :CONVfd      # μu'' + μ'u' with u and μ even about the sea floor (a node line): u(-z) = u(z)
        g = D.g; j0 = round(Int, zs / D.h) + 1; m(j) = j < j0 ? min(2j0 - j, g.nz) : j; id(i, j) = i + (j - 1) * g.nx; P = sparse([id(i, j) for i in 1:g.nx for j in 1:g.nz], [id(i, m(j)) for i in 1:g.nx for j in 1:g.nz], 1.0, D.n, D.n)
        return wrap([b * P for b in recipeFD(D, μ[:, [m(j) for j in 1:g.nz]], ρ[:, [m(j) for j in 1:g.nz]])], [id(i, j) for j in j0:g.nz-1 for i in 2:g.nx-1])
    end
    a = [reg[i] == 0 ? G[1].μ[i] : μ[i] for i in CartesianIndices(reg)]; b = [reg[i] == 0 ? G[1].ρ[i] : ρ[i] for i in CartesianIndices(reg)]; return freeSim(D, (x, z) -> -sea(x, z), a, b, s; factor)
end
mLoad(s, k, h) = (q = s === :OPT5w ? 4 : 2; f = joinpath(EF_CACHE, "stepH_marm_$(s)_$(k)_q$(q)_$(round(h; digits=4))$(shTag()).jld2"); isfile(f) ? JLD2.load(f) : nothing)
"Table of the relative L2 differences to the finest reference, growth of the runs that blow up, and the figures."
function marmousiCompare()
    hs = (1.0, 2 / 3, 0.5, 0.4); hr = minimum(h for h in hs if mLoad(:OPT5w, :ref, h) !== nothing); R = mLoad(:OPT5w, :ref, hr)["u"]; rel(u, r) = norm(u[r, :] - R[r, :]) / norm(R[r, :]); rows = NamedTuple[]; println("reference: OPT5 + Nitsche, h = $(12.5hr) m")
    for k in (:ref, :cond, :none, :slow), s in (:OPT5w, :OPT3w, :CONVcons, :CONVfd), h in hs; X = mLoad(s, k, h); (X === nothing || (s, k, h) == (:OPT5w, :ref, hr)) && continue; g = X["g"]; n = length(g); rate = log(g[end] / g[n-n÷5]) / (n ÷ 5)
        push!(rows, (; kind=k, scheme=s, h_m=12.5h, all=rel(X["u"], 1:22), top=rel(X["u"], 1:11), bottom=rel(X["u"], 12:22), log_growth_per_step_end=rate, max_u=maximum(abs, X["u"]))); r = rows[end]; println(@sprintf("cmp %-5s %-9s h %5.2f m  all %.3e  500 m %.3e  2600 m %.3e  growth %.2e max %.3g", k, s, r.h_m, r.all, r.top, r.bottom, rate, r.max_u)); end
    open(io -> (println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows)), joinpath(H_OUT, "marmousi_compare.csv"), "w")
    M = simplifiedModel(); t = (0:size(R, 2)-1) .* 0.16 .* M_D ./ M.c0; fig = Figure(size=(1900, 1300)); sc = [0.9 / maximum(abs, R[r, :]) for r in (1:11, 12:22)]
    col = ((:CONVcons, :red, "CONV (conservative)"), (:OPT3w, :green, "OPT3"), (:OPT5w, :blue, "OPT5"))
    for (j, (k, lab)) in enumerate(((:none, "Vs = 0 in the water, one operator"), (:cond, "traction-free sea floor"))), (i, r) in enumerate((1:11, 12:22))
        ax = Axis(fig[i, j], title="$lab, h = 12.5 m, receivers at $(i == 1 ? 500 : 2600) m depth, raw traces", xlabel="time (s)", ylabel="x (km)", yticks=(1:2:11, string.(round.(1.5 .+ 0.25 .* (1:2:11); digits=2)))); ylims!(ax, -0.5, 12.5)
        for (n, q) in enumerate(r); lines!(ax, t, n .+ sc[i] .* R[q, :]; color=:black, linewidth=3, label="reference"); for (s, c, l) in col; X = mLoad(s, k, 1.0); X === nothing && continue; y = sc[i] .* X["u"][q, :]; b = findfirst(>(1.2), abs.(y)); m = b === nothing ? length(y) : b; lines!(ax, t[1:m], n .+ y[1:m]; color=c, linewidth=1.3, label=l * (maximum(abs, X["u"]) > 0.1 ? " (diverges)" : "")); end; end
        axislegend(ax; unique=true, position=:lt)
    end; save(joinpath(H_OUT, "marmousi_wiggles.png"), fig)
    fig = Figure(size=(1500, 700)); xs = 0:0.5:M_LX/M_D; zs = 0:0.5:M_LZ/M_D; V = [(r = regionAt(M, x, z); r == 0 ? NaN : vsAt(M, r, x, z) * M.c0) for x in xs, z in zs]; ax = Axis(fig[1, 1], yreversed=true, title="simplified Marmousi-2 (common true model): Vs, sharp interfaces in black", xlabel="x (km)", ylabel="depth (km)"); hm = heatmap!(ax, 1.5 .+ xs .* M_D ./ 1e3, 0.4 .+ zs .* M_D ./ 1e3, V; nan_color=:lightblue)
    for k in eachindex(M.z); lines!(ax, 1.5 .+ xs .* M_D ./ 1e3, [0.4 + zAt(M, k, x) * M_D / 1e3 for x in xs]; color=:black); end; hlines!(ax, [0.475]; color=:black, linewidth=2); q(p) = (1.5 + p[1] * M_D / 1e3, 0.4 + p[2] * M_D / 1e3); scatter!(ax, q.(M_REC); color=:white, strokewidth=1, markersize=9); scatter!(ax, q.(M_SRC); marker=:star5, color=:red, markersize=20); Colorbar(fig[1, 2], hm, label="Vs (m/s)")
    d = 6.25; G, _ = meshIndex(d); mat = meshMaterials(); i = round(Int, 3000 / d) + 1; zz = 475:d:3100; ax = Axis(fig[1, 3], yreversed=true, title="Vs at x = 3 km", xlabel="Vs (m/s)", ylabel="depth (km)"); lines!(ax, [rockAt(mat, G[i, round(Int, z / d)+1], z)[2] for z in zz], zz ./ 1e3; color=:gray, label="polygons"); lines!(ax, [vsAt(M, max(1, regionAt(M, 120.0, (z - 400) / M_D)), 120.0, (z - 400) / M_D) * M.c0 for z in zz], zz ./ 1e3; color=:red, label="simplified"); axislegend(ax; position=:lb); colsize!(fig.layout, 3, Relative(0.25)); save(joinpath(H_OUT, "marmousi_model.png"), fig)
end
"Position of the interfaces relative to the grid: errors of CONV and OPT3 (sea floor condition) and OPT3 + Nitsche in the shifted models, each against its own OPT5 + Nitsche reference."
function shiftCompare()
    rows = NamedTuple[]; for (h, sh) in ((1.0, (0.0, 0.0)), (1.0, (0.3, 0.0)), (1.0, (0.6, 0.0)), (1.0, (0.3, 0.3)), (0.5, (0.0, 0.0)), (0.5, (0.15, 0.0)))
        M_SH .= sh; hr = [k for k in (0.5, 2 / 3) if mLoad(:OPT5w, :ref, k) !== nothing]; isempty(hr) && continue; R = mLoad(:OPT5w, :ref, hr[1])["u"]; rel(u, r) = norm(u[r, :] - R[r, :]) / norm(R[r, :])
        for (s, k) in ((:CONVcons, :cond), (:OPT3w, :cond), (:OPT3w, :ref)); X = mLoad(s, k, h); X === nothing && continue
            push!(rows, (; h_m=12.5h, shift_rock_in_h=sh[1] / h, shift_seafloor_in_h=sh[2] / h, scheme=s, kind=k, top=rel(X["u"], 1:11), bottom=rel(X["u"], 12:22), reference_h_m=12.5hr[1])); r = rows[end]; println(@sprintf("shift h %5.2f m rock %.1f h sea floor %.1f h %-8s %-4s 500 m %.3e  2600 m %.3e (reference %.2f m)", r.h_m, r.shift_rock_in_h, r.shift_seafloor_in_h, s, k, r.top, r.bottom, r.reference_h_m)); end
        length(hr) == 2 && any(!=(0), sh) && (X = mLoad(:OPT5w, :ref, hr[2])["u"]; println(@sprintf("shift reference %s: %.2f m against %.2f m: 500 m %.2e, 2600 m %.2e", sh, 12.5hr[2], 12.5hr[1], rel(X, 1:11), rel(X, 12:22)))); end
    M_SH .= 0.0; open(io -> (println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows)), joinpath(H_OUT, "marmousi_shift.csv"), "w")
end
