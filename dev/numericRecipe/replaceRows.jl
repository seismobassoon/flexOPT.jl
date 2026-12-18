# dev/numericRecipe/replaceRows.jl (Claude, 17 Dec 2026): CSC row replacement = triplet version
using flexOPT, SparseArrays, Random
Random.seed!(3)
worst = 0.0
for trial in 1:50
    m, n = rand(5:300), rand(5:300)
    A = sprand(m, n, rand() * 0.3)
    trial % 5 == 0 && (A.nzval[1:min(3, end)] .= 0.0)         # stored zeros
    rows = unique(rand(1:m, rand(0:m)))
    rep = Dict(r => [(rand(1:n), rand() < 0.1 ? 0.0 : randn()) for _ in 1:rand(0:8)] for r in rows)
    B1 = flexOPT._replace_sparse_rows(A, rep); B2 = flexOPT._replace_sparse_rows_triplets(A, rep)
    Z1 = flexOPT._zero_sparse_rows(A, rows); Z2 = flexOPT._zero_sparse_rows_triplets(A, rows)
    (B1 == B2 && nnz(B1) == nnz(B2) && Z1 == Z2 && nnz(Z1) == nnz(Z2)) || error("mismatch at trial $trial")
    global worst = max(worst, maximum(abs, B1 - B2; init=0.0))
end
println("50 random cases: identical (structure and values), max diff $worst")
A = sprand(400_000, 400_000, 3e-4); rep = Dict(r => [(rand(1:400_000), 1.0) for _ in 1:300] for r in 1:5000)
GC.gc(); t1 = @timed flexOPT._replace_sparse_rows(A, rep)
GC.gc(); t2 = @timed flexOPT._replace_sparse_rows_triplets(A, rep)
println("nnz $(nnz(A) ÷ 10^6) M: csc $(round(t1.time, digits=2)) s, $(round(t1.bytes / 2^30, digits=2)) GiB; triplets $(round(t2.time, digits=2)) s, $(round(t2.bytes / 2^30, digits=2)) GiB")
