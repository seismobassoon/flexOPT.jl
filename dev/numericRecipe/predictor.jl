# dev/numericRecipe/predictor.jl  (Claude, 17 Dec 2026)
# Offline study of the predictor of the explicit (lumped) march of dev/cutCells/run3D.jl, on the
# condensed future-time system A_r of a run dumped with FLEXOPT_DUMP_AR=<file>.
# Richardson correction: x ← x + Q (b - A x); it converges iff ρ(I - Q A) < 1.
# Q candidates (owner's idea, 17 Dec: keep A around the centre instead of lumping it to the centre):
#   centre   : the row of A summed into the 3×3 block of its own point (current predictorBlocks)
#   P27      : A kept on the 27 points |Δi|,|Δj|,|Δk| ≤ 1; the rest of the row added to the centre
#   P27near  : idem, but each far entry moved to the nearest point of the 27 (offset clamped to ±1)
#   for P27*: exact inverse (LU, reference), and m Jacobi sweeps with the centre blocks (explicit)
# ρ is estimated by power iteration on the error e ← (I - Q A) e.
# Run: julia --project=. -t 8 dev/numericRecipe/predictor.jl dev/numericRecipe/data/Ar_opt5_tiny.jld2
using JLD2, SparseArrays, LinearAlgebra, Printf, Random

d = load(ARGS[1]); A = d["Ar"]; NF = d["NF"]; Ns = d["Ns"]; idx = d["solidIdx"]
n = size(A, 1)
pointOfRow(r) = (r - 1) ÷ NF + 1;  fieldOfRow(r) = (r - 1) % NF + 1
pointOfCol(c) = (c - 1) % Ns + 1;  fieldOfCol(c) = (c - 1) ÷ Ns + 1
colOf(p, f) = p + Ns * (f - 1)
pos = Dict(idx[p] => p for p in 1:Ns)
@printf("A: %d unknowns, nnz %d (%.0f per row)\n", n, nnz(A), nnz(A) / n)

"Sparse Q⁻¹ (same layout as A) built from the entries of A, `keep(rowPoint, colPoint)` -> target point or 0 (centre)."
function truncated(A, target)
    I_, J_, V_ = Int[], Int[], Float64[]
    rv, nz = rowvals(A), nonzeros(A)
    for c in 1:size(A, 2), k in nzrange(A, c)
        r = rv[k]; p = pointOfRow(r); q = pointOfCol(c); f = fieldOfCol(c)
        t = target(p, q)
        push!(I_, r); push!(J_, colOf(t == 0 ? p : t, f)); push!(V_, nz[k])
    end
    sparse(I_, J_, V_, size(A)...)
end
cheb(p, q) = maximum(abs.(idx[p] .- idx[q]))
centreOnly(p, q) = p
keep27(p, q) = cheb(p, q) <= 1 ? q : 0
function near27(p, q)
    o = clamp.(idx[q] .- idx[p], -1, 1)
    get(pos, idx[p] .+ o, p)                  # nearest of the 27 (the centre if it is void)
end

Pc = truncated(A, centreOnly); P27 = truncated(A, keep27); P27n = truncated(A, near27)
blockOf(M, p) = lu(Matrix(M[[(p-1)*NF+e for e in 1:NF], [colOf(p, f) for f in 1:NF]]))
blocks = [blockOf(Pc, p) for p in 1:Ns]          # lumped centre blocks (row sums)
blocksD = [blockOf(A, p) for p in 1:Ns]          # true diagonal blocks of A (= of P27)
function applyCentre!(y, r; B=blocks)            # y = B⁻¹ r (block diagonal)
    Threads.@threads for p in 1:Ns
        v = B[p] \ r[(p-1)*NF+1:p*NF]
        for f in 1:NF; y[colOf(p, f)] = v[f]; end
    end
    y
end
"m block-Jacobi sweeps for P y = r (true diagonal blocks), started from the lumped centre guess"
function jacobi!(y, P, r, m)
    applyCentre!(y, r); tmp = similar(y); res = similar(r)
    for _ in 1:m
        mul!(res, P, y); res .= r .- res
        applyCentre!(tmp, res; B=blocksD); y .+= tmp
    end
    y
end
function rho(applyQ!; iters=150)
    Random.seed!(1); e = randn(n); e ./= norm(e); t = similar(e); q = similar(e)
    growth = 1.0
    for k in 1:iters
        mul!(t, A, e); applyQ!(q, t); e .-= q
        growth = norm(e); e ./= growth
        !isfinite(growth) && return Inf
    end
    growth
end
results = Tuple{String,Float64,String}[]
push!(results, ("centre (current)", rho((y, r) -> applyCentre!(y, r)), "1 A-product per correction"))
push!(results, ("true diagonal blocks", rho((y, r) -> applyCentre!(y, r; B=blocksD)), "block Jacobi on A"))
F27 = lu(P27); F27n = lu(P27n)
push!(results, ("P27, exact inverse", rho((y, r) -> (y .= F27 \ r)), "reference"))
push!(results, ("P27near, exact inverse", rho((y, r) -> (y .= F27n \ r)), "reference"))
for m in (1, 2, 4, 8)
    push!(results, ("P27 + $m Jacobi sweeps", rho((y, r) -> jacobi!(y, P27, r, m)), "$(m) P27-products (nnz $(round(Int, nnz(P27)/n))/row)"))
    push!(results, ("P27near + $m Jacobi sweeps", rho((y, r) -> jacobi!(y, P27n, r, m)), "$(m) P27-products"))
end
@printf("\n%-28s %10s   %s\n", "predictor Q", "ρ(I-QA)", "cost")
for (name, ρ, cost) in results
    @printf("%-28s %10.3f   %s\n", name, ρ, cost)
end
