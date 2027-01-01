include("layers.jl"); BLAS.set_num_threads(1); W = W3()
src = read(joinpath(@__DIR__, "testLayers.jl"), String); include_string(Main, src[findfirst("mat(rho", src)[1]:findfirst("println(\"== stab", src)[1]-1])
r, n = plate(18, [lm, tz, lid, crust], [4.0, 9.0, 14.0]; s=s0(10.9)); b = scan(r, n; ks=range(0, π, 9), corr=(2,), implicit=false)[2]; println(b)
A, L1, L2 = (bloch(r[m], n, b[2], b[3]) for m in 1:3); Q = predictor(r[1], n, b[2], b[3])
println("asym A ", norm(A - A') / norm(A), " L1-A ", norm(L1 - A) / norm(A), " Q ", norm(Q - Q') / norm(Q), " eig QA ", extrema(real.(eigvals(Q * A))))
g, v, V = growth(A, L1, L2, Q, 2); m = argmax(abs.(v)); a = [norm(V[3(i-1).+(1:3), m]) for i in 1:n]; println("angle ", angle(v[m]), " profile ", round.(a ./ maximum(a); digits=2))
D = abs.(A - A'); for I in sortperm(vec(D); rev=true)[1:4]; c = CartesianIndices(D)[I]; println(Tuple(c), " ", A[c], " ", A[c[2], c[1]]); end
