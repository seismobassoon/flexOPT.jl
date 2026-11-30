# dev/stencilKernel/checkSpMV.jl -- validation + timing of the fast sparse products
# (performance step 2: src/numSolvers/stencilOperator.jl, 2a ThreadedCSR, 2b StencilOperator)
#
#   julia --project=. -t auto dev/stencilKernel/checkSpMV.jl [--big] [operator.jld2]
#
# 1. real operator from the volume-operator cache (data/operators/*.jld2, newest by
#    default): A, L, R, and A restricted to a subset of points (as the condensed Ar of
#    run3D), for α,β ∈ {(true,false), (-1,0), (1,1), (2.5,0.5)}:
#    csr and stencil must be == to mul! on the SparseMatrixCSC.
# 2. synthetic 2-D (9 and 25 points) and 3-D (27 and 125 points) operators, 2 or 3 fields,
#    random coefficients at every point (heterogeneous media), plus a few rows with
#    entries outside the stencil (must go through the CSR fallback): same test.
# 3. timings (min of 5) csc vs csr vs stencil, 3-D 27 points, 3 fields, 3 blocks
#    (shape 48³ by default, --big: 96³ = 0.88 M points, ~2.6 GB per matrix).
if !@isdefined(flexopt_root)
    import Pkg
    global flexopt_root = abspath(joinpath(@__DIR__, "..", ".."))
    Pkg.activate(flexopt_root)
end
using SparseArrays, LinearAlgebra, Random, JLD2, Printf
# only the file under test, not the whole flexOPT module (seconds instead of minutes)
module SK
include(joinpath(Main.flexopt_root, "src", "numSolvers", "stencilOperator.jl"))
end
using .SK: ThreadedCSR, StencilOperator

const ABS = [(true, false), (-1.0, 0.0), (1.0, 1.0), (2.5, 0.5)]
allOK = true

"y == for every (α, β); returns (ok, max |Δ|)."
function compare(Acsc, op, rng)
    ok = true; worst = 0.0
    for (α, β) in ABS
        x = randn(rng, size(Acsc, 2)); y0 = randn(rng, size(Acsc, 1)); y1 = copy(y0)
        mul!(y0, Acsc, x, α, β); mul!(y1, op, x, α, β)
        ok &= (y0 == y1); worst = max(worst, maximum(abs, y0 .- y1))
    end
    ok, worst
end

function report(label, Acsc, ops)
    rng = MersenneTwister(1)
    for (name, op) in ops
        ok, worst = compare(Acsc, op, rng)
        extra = op isa StencilOperator ? @sprintf("  (%d stencil points, %d CSR rows)",
            SK.nRegularPoints(op), SK.nIrregularRows(op)) : ""
        @printf("  %-34s %-8s %s  max|Δ| = %.1e%s\n", label, name, ok ? "BIT-IDENTICAL" : "DIFFERENT    ", worst, extra)
        global allOK &= ok
    end
end

println("threads: ", Threads.nthreads())

# ---------------------------------------------------------------- 1. real cached operator
files = filter(f -> endswith(f, ".jld2"), ARGS)
if isempty(files)
    dir = joinpath(flexopt_root, "data", "operators")
    cand = isdir(dir) ? filter(f -> endswith(f, ".jld2"), readdir(dir; join=true)) : String[]
    files = isempty(cand) ? String[] : [cand[argmax(mtime.(cand))]]
end
for file in files
    println("\n== cached operator ", basename(file))
    d = load(file, "volume")
    shape = Tuple(d["spaceShape"]); NF = d["NField"]; NP = d["NpointsSpace"]
    radius = 1
    for (name, M) in (("A", d["A"]), ("L", d["L"]), ("R", d["R"]))
        report("$name $(size(M)) nnz $(nnz(M))", M, [("csr", ThreadedCSR(M)),
            ("stencil", StencilOperator(M, shape; NE=NF, radius=radius))])
    end
    # condensed-like: rows and columns of the points below the top two layers
    CI = CartesianIndices(shape)
    pts = [p for p in 1:NP if CI[p][length(shape)] <= shape[end] - 2]
    rows = [(p - 1) * NF + e for p in pts for e in 1:NF]
    cols = [p + (f - 1) * NP for f in 1:NF for p in pts]
    Ar = d["A"][rows, cols]
    report("A restricted $(size(Ar))", Ar, [("csr", ThreadedCSR(Ar)),
        ("stencil", StencilOperator(Ar, shape; NE=NF, radius=radius, rowPoints=pts, colPoints=pts))])
end

# ---------------------------------------------------------------- 2. synthetic operators
"Random stencil operator: rows e+NE(p-1), columns p+NP(b-1); `nOdd` rows get a far entry."
function syntheticOperator(shape, radius, NE, NB; nOdd=5, rng=MersenneTwister(2))
    NP = prod(shape); CI = CartesianIndices(shape); LI = LinearIndices(shape)
    offs = SK.stencilOffsets(length(shape), radius)
    I = Int[]; J = Int[]; V = Float64[]
    nb = length(offs) * NE * NB * NP
    sizehint!(I, nb); sizehint!(J, nb); sizehint!(V, nb)
    for p in 1:NP, e in 1:NE, b in 1:NB, o in offs
        q = Tuple(CI[p]) .+ o
        all(1 .<= q .<= shape) || continue
        push!(I, e + NE * (p - 1)); push!(J, LI[q...] + NP * (b - 1)); push!(V, randn(rng))
    end
    for _ in 1:nOdd                                   # far entries: CSR fallback
        push!(I, rand(rng, 1:NE*NP)); push!(J, rand(rng, 1:NB*NP)); push!(V, randn(rng))
    end
    sparse(I, J, V, NE * NP, NB * NP)
end

println("\n== synthetic operators (random coefficients at every point)")
for (shape, radius, NE, NB) in (((40, 30), 1, 2, 2), ((40, 30), 2, 2, 4), ((14, 12, 10), 1, 3, 3),
                                 ((14, 12, 10), 2, 3, 6), ((14, 12, 10), 1, 3, 9))
    M = syntheticOperator(shape, radius, NE, NB)
    report("$(length(shape))-D $(2radius+1)^$(length(shape)) NE=$NE NB=$NB", M,
        [("csr", ThreadedCSR(M)), ("stencil", StencilOperator(M, shape; NE=NE, radius=radius))])
end

# ---------------------------------------------------------------- 3. timings
n = "--big" in ARGS ? 96 : 48
shape = (n, n, n)
println("\n== timings, 3-D 27 points, 3 equations, 3 blocks, shape $shape ($(round(prod(shape) / 1e6; digits=2)) M points)")
tb = @elapsed M = syntheticOperator(shape, 1, 3, 3; nOdd=0)
@printf("  matrix built in %.0f s, nnz %.1f M, %.2f GB (CSC)\n", tb, nnz(M) / 1e6, (12 * nnz(M)) / 1e9)
t1 = @elapsed Mcsr = ThreadedCSR(M)
t2 = @elapsed Mst = StencilOperator(M, shape; NE=3, radius=1)
@printf("  conversion: csr %.1f s, stencil %.1f s\n", t1, t2)
x = randn(size(M, 2)); y = zeros(size(M, 1))
times = Dict{String,Float64}()
for (name, op) in (("csc", M), ("csr", Mcsr), ("stencil", Mst))
    mul!(y, op, x, -1.0, 1.0)                       # compile
    times[name] = minimum(@elapsed(mul!(y, op, x, -1.0, 1.0)) for _ in 1:5)
end
for name in ("csc", "csr", "stencil")
    @printf("  %-8s %8.1f ms   ×%.1f vs csc\n", name, 1e3 * times[name], times["csc"] / times[name])
end
y0 = zeros(size(M, 1)); y1 = zeros(size(M, 1)); y2 = zeros(size(M, 1))
mul!(y0, M, x); mul!(y1, Mcsr, x); mul!(y2, Mst, x)
ok = y0 == y1 == y2
println("  big operator: csr and stencil ", ok ? "BIT-IDENTICAL" : "DIFFERENT", " to csc")
global allOK &= ok

println(allOK ? "\nALL PRODUCTS BIT-IDENTICAL TO SparseMatrixCSC mul!" : "\nSOME PRODUCTS DIFFER (see above)")
