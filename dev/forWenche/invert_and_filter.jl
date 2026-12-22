# dev/forWenche/invert_and_filter.jl  (Claude-authored, 22 Dec 2026)
#
# Inversion with the A files of step w2, and tomographic filtering of a 3-D model.
# Loads JLD2 only, not flexOPT itself.
#
#     minimise |Cd^-1/2 (d - A m)|² + |m / sigma_m|² + lam² |D m|²        (LSQR)
#
# The same operator applied to d = A m_true gives the filtered model R m_true, with
# R = (A' Cd^-1 A + Cm^-1 + lam² D'D)^-1 A' Cd^-1 A, without ever forming R
# (Ritsema et al. 2007, doi:10.1029/2006JB004566; with data noise: Freissler et al. 2020,
# doi:10.1093/gji/ggaa231).
#
#   julia --project=. -t 32 dev/forWenche/invert_and_filter.jl invert RUN_DIR --sigma-m=0.01 --lam=100 --out=model.h5
#   julia --project=. -t 32 dev/forWenche/invert_and_filter.jl filter RUN_DIR --input=m3d.h5 --sigma-m=0.01 --lam=100 --out=filtered.h5
#   julia --project=. -t 32 dev/forWenche/invert_and_filter.jl spike  RUN_DIR --lat=0 --lon=180 --radius=3600 --par=Vs ... --out=spike.h5
#   julia --project=. -t 32 dev/forWenche/invert_and_filter.jl matrix RUN_DIR ... --out=R.h5            (small N only)
#
# RUN_DIR is the outDir of the configuration.  Other options: --observable=dT|dlnA|both,
# --event-term=2 and --station-term=1 (standard deviations in s, a tenth of them for dlnA; 0 switches
# them off), --iters=2000, --noise and --seed=0 (filter: add one realisation of the data errors).
#
# m3d.h5: dataset "m", N values in the order of A (all the dlnVp, then all the dlnVs), relative to the
# SAME 1-D model as the kernels.  `voxelAverage` averages a 3-D model over the voxels:
#   include(abspath("dev/forWenche/invert_and_filter.jl"))
#   b = readData("RUN_DIR/voxels.h5", "bounds")
#   jldsave("m3d.h5"; m=vcat(voxelAverage(dlnVp, b), voxelAverage(dlnVs, b)))    # dlnVp(r_km, lat_deg, lon_deg)
# Use for filter / spike / matrix exactly the options (weights, sigma_m, lam, terms) of the inversion.
#
# The A files are memory-mapped: the system keeps in memory what fits and reads the rest from disk at
# every iteration.  It works with less memory than the size of A, but then the disk sets the speed.
using JLD2, LinearAlgebra, Printf, Random, SparseArrays

"Dataset `name` of an HDF5 file (written by JLD2 or h5py)."
readData(file, name) = jldopen(io -> io[name], file, "r")

"Volume average of f(r_km, lat_deg, lon_deg) over the voxels; bounds is (6, nvox) as in voxels.h5."
function voxelAverage(f, bounds; n=4)
    x = ((1:n) .- 0.5) ./ n
    return map(eachcol(bounds)) do (r1, r2, la1, la2, lo1, lo2)
        s = w = 0.0
        for a in x, b in x, c in x                          # uniform in sin(latitude): equal areas
            r = r1 + a * (r2 - r1); z = sind(la1) + b * (sind(la2) - sind(la1))
            s += r^2 * f(r, asind(z), lo1 + c * (lo2 - lo1)); w += r^2
        end
        s / w
    end
end

"A block of A as (N, data), memory-mapped when the file allows it."
function mapBlock(file, name)
    jldopen(file, "r") do io
        haskey(io, name) || error("$name is not in $file (amplitude = false in the configuration?)")
        d = JLD2.get_dataset(io, name)
        return JLD2.ismmappable(d) ? JLD2.readmmap(d) : io[name]
    end
end

"""
Groups of points of the unit sphere (3, n) in cubic cells of side `side`: `near(f, p)` calls f(j) for
every point j in the 27 cells around p, so for all those closer than `side`.
"""
function cellSearch(x, side)
    key(p) = ntuple(k -> floor(Int, p[k] / side), 3)
    cells = Dict{NTuple{3,Int},Vector{Int}}()
    for j in axes(x, 2)
        push!(get!(() -> Int[], cells, key(view(x, :, j))), j)
    end
    return function near(f, p)
        k = key(p)
        for o in CartesianIndices((-1:1, -1:1, -1:1)), j in get(cells, k .+ Tuple(o), ())
            f(j)
        end
    end
end

"First differences between neighbouring voxels (same layer: 4 to 6 neighbours; next layer: the nearest)."
function differences(bounds)
    nv = size(bounds, 2)
    la, lo = (bounds[3, :] .+ bounds[4, :]) ./ 2, (bounds[5, :] .+ bounds[6, :]) ./ 2
    x = permutedims(hcat(cosd.(la) .* cosd.(lo), cosd.(la) .* sind.(lo), sind.(la)))
    dist2(i, j) = sum(abs2(x[k, i] - x[k, j]) for k in 1:3)
    layers = [findall(==(r), bounds[1, :]) for r in sort(unique(bounds[1, :]))]
    size1(l) = deg2rad(bounds[4, l[1]] - bounds[3, l[1]])
    pairs = Tuple{Int,Int}[]
    for (i, l) in enumerate(layers)
        reach = 1.3 * size1(l); near = cellSearch(x[:, l], reach)
        for p in l
            near(q -> (l[q] > p && dist2(p, l[q]) <= reach^2 && push!(pairs, (p, l[q]))), view(x, :, p))
        end
        i == length(layers) && continue
        up = layers[i+1]; fine, coarse = length(l) >= length(up) ? (l, up) : (up, l)
        near = cellSearch(x[:, coarse], 1.5 * size1(coarse))
        for p in fine
            best, jb = Inf, 0
            near(view(x, :, p)) do q
                e = dist2(p, coarse[q])
                # equal distances: the smaller index, so that the result does not depend on the search
                (e < best - 1e-12 || (e < best + 1e-12 && coarse[q] < jb)) && ((best, jb) = (min(e, best), coarse[q]))
            end
            jb > 0 && push!(pairs, (p, jb))
        end
    end
    n = length(pairs)
    return sparse(vcat(1:n, 1:n), vcat(first.(pairs), last.(pairs)), vcat(ones(n), -ones(n)), n, nv)
end

"""
Weighted inverse problem.  Unknowns: the N voxel values, then the event and station terms (T).
`P` holds the prior and the smoothing, as extra rows with zero data.
"""
struct TomoProblem
    bounds::Matrix{Float64}
    nv::Int
    N::Int
    blocks::Vector{Matrix{Float32}}      # (N, data), as in the files, not weighted
    used::Vector{Vector{Int}}            # data of each block that have a value and a sigma
    start::Vector{Int}                   # position of each block in the data vector
    chunks::Vector{Tuple{Int,UnitRange{Int}}}
    d::Vector{Float64}                   # weighted data
    sigma::Vector{Float64}
    T::SparseMatrixCSC{Float64,Int}
    termNames::Vector{String}
    P::SparseMatrixCSC{Float64,Int}
end

function TomoProblem(run; observable="dT", sigma_m=0.01, lam=0.0, eventTerm=2.0, stationTerm=1.0)
    observable in ("dT", "dlnA", "both") || error("--observable is dT, dlnA or both")
    sigma_m > 0 || error("--sigma-m must be positive")
    bounds = Matrix{Float64}(readData(joinpath(run, "voxels.h5"), "bounds"))
    nv = size(bounds, 2); N = 2nv
    dir = joinpath(run, "A")
    files = isdir(dir) ? sort(filter(endswith(".h5"), readdir(dir; join=true))) : String[]
    isempty(files) && error("no A files in $dir")
    blocks, used, start, d, sigma = Matrix{Float32}[], Vector{Int}[], Int[], Float64[], Float64[]
    ev, sta = Tuple{String,String}[], Tuple{String,String}[]           # (observable, name) of each datum
    for file in files, o in (observable == "both" ? ("dT", "dlnA") : (observable,))
        di, si, net, st = (readData(file, k) for k in (o == "dT" ? ("dT_s", "sigma_dT_s", "net", "sta") : ("dlnA", "sigma_dlnA", "net", "sta")))
        ok = findall(i -> isfinite(di[i]) && isfinite(si[i]) && si[i] > 0, eachindex(di))
        isempty(ok) && continue
        B = mapBlock(file, "A_" * o)
        size(B) == (N, length(di)) || error("$file does not match voxels.h5")
        push!(blocks, B); push!(used, ok); push!(start, length(d))
        append!(d, di[ok] ./ si[ok]); append!(sigma, si[ok])
        append!(ev, fill((o, splitext(basename(file))[1]), length(ok)))
        append!(sta, [(o, net[i] * "." * st[i]) for i in ok])
    end
    nd = length(d); nd > 0 || error("no datum has both a value and a sigma")
    # event and station terms: extra unknowns, damped to eventTerm / stationTerm
    cols, prior, names = SparseMatrixCSC{Float64,Int}[], Float64[], String[]
    for (what, keys, sd) in (("event", ev, eventTerm), ("station", sta, stationTerm))
        sd > 0 || continue
        u = sort(unique(keys)); at = Dict(k => j for (j, k) in enumerate(u))
        push!(cols, sparse(1:nd, [at[k] for k in keys], 1 ./ sigma, nd, length(u)))
        append!(prior, [k[1] == "dT" ? sd : sd / 10 for k in u]); append!(names, ["$what $(k[2]) $(k[1])" for k in u])
    end
    T = isempty(cols) ? spzeros(nd, 0) : reduce(hcat, cols)
    reg = sparse(I / sigma_m, N, N)
    if lam > 0
        D = differences(bounds); reg = vcat(reg, lam * blockdiag(D, D))
    end
    P = blockdiag(reg, spdiagm(1 ./ prior))
    # pieces of about 32 MB, shared between the threads
    n = max(1, 2^23 ÷ N)
    chunks = [(b, i:min(i + n - 1, length(used[b]))) for b in eachindex(blocks) for i in 1:n:length(used[b])]
    return TomoProblem(bounds, nv, N, blocks, used, start, chunks, d, sigma, T, names, P)
end

"Weighted data Cd^-1/2 A m (no event or station term)."
function forward(q::TomoProblem, m)
    mf = Vector{Float32}(m); y = zeros(length(q.d))
    Threads.@threads :dynamic for (b, r) in q.chunks
        B = q.blocks[b]
        for i in r
            k = q.start[b] + i
            y[k] = dot(view(B, :, q.used[b][i]), mf) / q.sigma[k]
        end
    end
    return y
end

"A' Cd^-1/2 y"
function adjoint(q::TomoProblem, y)
    out = zeros(q.N); key = ReentrantLock()
    todo = Channel{Tuple{Int,UnitRange{Int}}}(Inf); foreach(c -> put!(todo, c), q.chunks); close(todo)
    @sync for _ in 1:Threads.nthreads()
        Threads.@spawn begin
            mine = zeros(q.N); part = zeros(Float32, q.N)
            for (b, r) in todo
                fill!(part, 0)
                for i in r
                    k = q.start[b] + i
                    axpy!(Float32(y[k] / q.sigma[k]), view(q.blocks[b], :, q.used[b][i]), part)
                end
                mine .+= part
            end
            lock(() -> (out .+= mine), key)
        end
    end
    return out
end

"""
LSQR (Paige & Saunders 1982, doi:10.1145/355984.355989): minimise |b - K x| with K and K' given as functions.
Stops when |r| <= tol (|K||x| + |b|) or |K'r| <= tol |K||r|.  Returns (x, iterations, converged).
"""
function lsqr(K, Kt, b; tol=1e-8, iters=2000)
    bnorm = beta = norm(b); u = beta > 0 ? b ./ beta : copy(b)
    v = Kt(u); alpha = norm(v); x = zeros(length(v))
    alpha * beta == 0 && return x, 0, true
    v ./= alpha; w = copy(v); phibar, rhobar, anorm2 = beta, alpha, 0.0
    for it in 1:iters
        anorm2 += alpha^2
        u .= K(v) .- alpha .* u; beta = norm(u); beta > 0 && (u ./= beta)
        anorm2 += beta^2
        v .= Kt(u) .- beta .* v; alpha = norm(v); alpha > 0 && (v ./= alpha)
        rho = hypot(rhobar, beta); c, s = rhobar / rho, beta / rho
        theta = s * alpha; rhobar = -c * alpha
        phi = c * phibar; phibar *= s
        x .+= (phi / rho) .* w; w .= v .- (theta / rho) .* w
        anorm = sqrt(anorm2)                                # phibar = |r|, phibar alpha |c| = |K'r|
        (phibar <= tol * (anorm * norm(x) + bnorm) || alpha * abs(c) <= tol * anorm) && return x, it, true
    end
    return x, iters, false
end

"Model and event / station terms for the weighted data dw."
function solve(q::TomoProblem, dw; iters=2000, tol=1e-8, verbose=true)
    nd = length(q.d)
    K(v) = (m = view(v, 1:q.N); vcat(forward(q, m) .+ q.T * view(v, q.N+1:length(v)), q.P * v))
    Kt(y) = (yd = view(y, 1:nd); vcat(adjoint(q, yd), q.T' * yd) .+ q.P' * view(y, nd+1:length(y)))
    x, it, ok = lsqr(K, Kt, vcat(dw, zeros(size(q.P, 1))); tol, iters)
    verbose && println("LSQR: $it iterations", ok ? "" : "  NOT CONVERGED: increase --iters")
    return x[1:q.N], x[q.N+1:end]
end

"R m_true; with noise, one realisation of N(0, sigma) data errors is added to A m_true."
function filterModel(q::TomoProblem, m_true; noise=false, seed=0, kw...)
    dw = forward(q, m_true)
    noise && (dw .+= randn(Xoshiro(seed), length(dw)))
    return solve(q, dw; kw...)[1]
end

"Explicit R (N, N), only for small problems."
function resolutionMatrix(q::TomoProblem)
    M = size(q.P, 2); M <= 30000 || error("$M unknowns: R would be too large, use filter or spike")
    At = reduce(hcat, [Float64.(B[:, u]) for (B, u) in zip(q.blocks, q.used)]) ./ q.sigma'
    A = hcat(permutedims(At), Matrix(q.T)); G = A' * A
    return (cholesky(Symmetric(G + Matrix(q.P' * q.P))) \ G[:, 1:q.N])[1:q.N, :]
end

function invertAndFilterMain(args)
    names = ("out", "input", "observable", "sigma-m", "lam", "event-term", "station-term", "iters", "seed", "noise", "lat", "lon", "radius", "par")
    usage = "usage: invert_and_filter.jl invert|filter|spike|matrix RUN_DIR --out=FILE [options]; see the top of the file"
    length(args) >= 2 && args[1] in ("invert", "filter", "spike", "matrix") || error(usage)
    action, run = args[1], args[2]; opt = Dict{String,String}()
    for a in args[3:end]
        k, v = a == "--noise" ? ("noise", "true") : startswith(a, "--") && occursin('=', a) ? split(a[3:end], '='; limit=2) : error("$a: write options as --name=value")
        k in names || error("unknown option --$k"); opt[k] = v
    end
    need(k) = get(() -> error("--$k=... is needed for $action"), opt, k)
    num(k, default) = parse(Float64, get(opt, k, string(default)))
    out = need("out"); iters = parse(Int, get(opt, "iters", "2000"))
    BLAS.set_num_threads(1)                                 # the threads work on different pieces of A
    q = TomoProblem(run; observable=get(opt, "observable", "dT"), sigma_m=num("sigma-m", 0.01), lam=num("lam", 0),
                    eventTerm=num("event-term", 2), stationTerm=num("station-term", 1))
    @printf("%d data, %d unknowns + %d event / station terms; A: %.3g GB, free memory %.3g GB, %d threads\n", length(q.d), q.N,
            length(q.termNames), sum(sizeof, q.blocks) / 1e9, Sys.free_memory() / 1e9, Threads.nthreads())
    res = Dict{String,Any}("bounds" => q.bounds)
    if action == "invert"
        m, t = solve(q, q.d; iters); r = q.d .- forward(q, m) .- q.T * t
        @printf("variance reduction %.1f %%, chi2/n %.2f\n", 100 * (1 - sum(abs2, r) / sum(abs2, q.d)), sum(abs2, r) / length(r))
        merge!(res, Dict("m" => m, "terms" => t, "term_names" => q.termNames, "residual" => r .* q.sigma))
    elseif action == "matrix"
        BLAS.set_num_threads(Threads.nthreads()); res["R"] = resolutionMatrix(q)      # R[i, j]: output i, input j
    else
        if action == "filter"
            x = vec(Float64.(readData(need("input"), "m"))); length(x) == q.N || error("$(opt["input"]): $(q.N) values expected")
        else
            la, lo, r = parse(Float64, need("lat")), mod(parse(Float64, need("lon")), 360), parse(Float64, need("radius"))
            par = get(opt, "par", "Vs"); par in ("Vp", "Vs") || error("--par is Vp or Vs")
            j = findfirst(b -> b[1] <= r < b[2] && b[3] <= la <= b[4] && b[5] <= lo <= b[6], eachcol(q.bounds))
            isnothing(j) && error("no voxel there")
            x = zeros(q.N); x[j+(par == "Vs" ? q.nv : 0)] = 1       # gives a column of R: how this voxel is smeared
        end
        res["m_input"] = x
        res["m"] = filterModel(q, x; noise=haskey(opt, "noise"), seed=parse(Int, get(opt, "seed", "0")), iters)
    end
    jldopen(io -> foreach(k -> io[k] = res[k], sort(collect(keys(res)))), out, "w")
    println("-> ", out)
end

abspath(PROGRAM_FILE) == @__FILE__() && invertAndFilterMain(ARGS)
