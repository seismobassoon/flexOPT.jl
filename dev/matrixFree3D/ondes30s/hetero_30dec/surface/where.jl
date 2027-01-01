# Where the growing mode sits, and the control without surface (interior rows only, field 0 beyond both ends): where.jl
include("column.jl"); BLAS.set_num_threads(1)
for f in filter(endswith(".jls"), readdir(joinpath(@__DIR__, "outputs"); join=true))
    occursin("op_", f) || continue
    d = deserialize(f); rows, n = columnRows(d); near = d.P27 !== nothing
    b = scan(rows, n; near27=near, corr=(2,), implicit=false)[2]
    A, L1, L2 = (bloch(rows[m], n, b[2], b[3]) for m in 1:3); g, vals, V = growth(A, L1, L2, predictor(rows[1], n, b[2], b[3]; near27=near), 2)
    m = argmax(abs.(vals)); a = [norm(V[3(i-1).+(1:3), m]) for i in 1:n]; a ./= maximum(a)
    @printf("%s: growth %.2e, angle/step %.3f rad; |u| from the surface down: %s\n   growing eigenvalues (>1e-5): %d\n", basename(f), g, angle(vals[m]), join([@sprintf("%.2f", x) for x in reverse(a)[1:8]], " "), count(>(1 + 1e-5), abs.(vals)))
    # control: the rows of the middle node copied to every level
    mid = n ÷ 2; ctl = [[(3(i - 1) + (r - 1) % 3 + 1, dx, dy, c + 3(i - mid), v) for i in 1:n for (r, dx, dy, c, v) in rows[q] if (r - 1) ÷ 3 + 1 == mid && 1 <= c + 3(i - mid) <= 3n] for q in 1:3]
    c = scan(ctl, n; near27=near, ks=range(0, π, 9)); @printf("   control, no surface: 2 corr. %.1e, 4 corr. %.1e, implicit %.1e\n", c[2][1], c[4][1], c[:implicit][1])
end
