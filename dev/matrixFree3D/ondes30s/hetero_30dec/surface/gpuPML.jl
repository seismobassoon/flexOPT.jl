# The two PML kernels on Metal against the CPU, same random arrays.   gpuPML.jl
include("layers.jl"); include("layerMarch.jl"); using Metal, Random; Random.seed!(3); n = (20, 18, 12); N = n .+ 2; T = Float32; nx, nxy = Int32(N[1]), Int32(N[1] * N[2]); L = (6, 5)
u, um = randn(T, 3prod(N)), randn(T, 3prod(N)); ri = rand(T, prod(N)); rtop = rand(T, prod(N)); rest = Dict{Int,Function}(4 => (v, i, j) -> 0.1v, 5 => (v, i, j) -> 0.05v); Cf(v, i, j, k) = 0.1v + 0.01k
function go(B)
    dev(v) = (a = KA.allocate(B, eltype(v), size(v)); copyto!(a, v); a); sl = pmlSlabs(B, T, n, L, Cf, rest, [1, 4, 5, 12]); y = dev(zeros(T, 3prod(N))); du, dm, r, rt = dev(u), dev(um), dev(ri), dev(rtop); PM, PF = k_pmlMemory!(B, (32, 4, 2)), k_pmlForce!(B, (32, 4, 2)); n3, Lp = Int32.(n), Int32.(L)
    for _ in 1:2; for q in sl; PM(q.U, q.V, q.fx, q.fy, du, dm, q.i0, q.j0, n3, Lp, (T(0.3), T(0.01), T(0.003)), nx, nxy, q.corner; ndrange=size(q.U)[2:4]); end; end
    for q in sl; PF(y, du, q.U, q.V, q.fx, q.fy, q.C, q.R, q.ks, r, rt, q.i0, q.j0, n3, Lp, (T(0.3), T(0.01), T(0.003)), nx, nxy, q.corner, q.cut; ndrange=(length(q.I), length(q.J), n[3])); end
    KA.synchronize(B); println("arrays: ", typeof(sl[1].U), " ", typeof(y)); (reshape(Array(y), 3, N...), [map(Array, (q.U, q.V, q.fx, q.fy, q.C, q.R, q.ks)) for q in sl])
end
a, b = go(KA.CPU()), go(Metal.MetalBackend()); for s in 1:4; println("slab $s: ", join([@sprintf("%s %.1e", nm, maximum(abs, x .- y)) for (nm, x, y) in zip(("U", "V", "fx", "fy", "C", "R", "ks"), a[2][s], b[2][s])], "  ")); end
d = abs.(a[1] .- b[1]); println("force: largest value ", maximum(abs, a[1]), ", difference per component ", [maximum(d[c, :, :, :]) for c in 1:3], "; per plane ", round.([maximum(d[:, :, :, k]) for k in 2:N[3]-1]; sigdigits=2))
