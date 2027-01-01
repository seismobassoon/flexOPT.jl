# Growing modes of layer3D with the Nitsche interface rows of the repository (ghosts at the free surface): where do they sit?
include("column.jl"); BLAS.set_num_threads(2); d = deserialize(joinpath(@__DIR__, "outputs", "op_nitsche_OPT3.jls")); rows, n = columnRows(d); println("nz ", n, "  levels ", [d.op.level[k] for k in 1:3])
const MODES = Dict{Int,Vector{Tuple{Float64,Float64,Float64}}}()
for ks in range(0, π, 9), ky in range(0, π, 9)
    ky > ks && continue; ks == 0 && continue
    A, L1, L2 = (bloch(rows[m], n, ks, ky) for m in 1:3); _, v, V = growth(A, L1, L2, predictor(rows[1], n, ks, ky), 2)
    for m in findall(>(1 + 1e-5), abs.(v)); angle(v[m]) < 0 && continue; a = [norm(V[3(i-1).+(1:3), m]) for i in 1:n]; push!(get!(MODES, argmax(a), Tuple{Float64,Float64,Float64}[]), (abs(v[m]) - 1, ks, ky)); end
end
for (k, l) in sort(collect(MODES)); @printf("  plane %2d (%2d below the surface): %3d growing modes, largest %.1e at (%.2f, %.2f)\n", k, n - k, length(l), maximum(l)...); end
