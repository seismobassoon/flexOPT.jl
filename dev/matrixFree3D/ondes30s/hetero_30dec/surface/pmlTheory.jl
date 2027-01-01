# Free plate (thickness 1, beta 1, P-SV) filled with a uniform layer: largest growth Re p over all real k, for the forms rho p (p + d) u + [k^2 C / sx^2 + A / sz^2 + k B / (sx sz)] u = 0,
# sx = 1 + z / (p + al), sz = 1 + m z / (p + al): al = frequency shift (CFS), m = multi-axial part, d = c z = velocity damping. No discretisation in x or t.   pmlTheory.jl
using LinearAlgebra, Printf; BLAS.set_num_threads(1)
function plate(nu; n=10); l = 2nu / (1 - 2nu); h = 1 / n; A, B, C, M = (zeros(2n + 2, 2n + 2) for _ in 1:4); S = [1 -1; -1 1] / h; Q = [2 1; 1 2] * h / 6; D = [-1 1; -1 1] / 2
    for i in 1:n; X = [2i - 1, 2i + 1]; Z = [2i, 2i + 2]; A[X, X] .+= S; A[Z, Z] .+= (l + 2) * S; C[X, X] .+= (l + 2) * Q; C[Z, Z] .+= Q; G = l * D' .- D; B[Z, X] .-= G; B[X, Z] .-= G'; M[X, X] .+= Q; M[Z, Z] .+= Q; end
    L = inv(cholesky(Symmetric(M)).L); (L * A * L', L * B * L', L * C * L'); end
pm(a, b) = (c = zeros(length(a) + length(b) - 1); for i in eachindex(a), j in eachindex(b); c[i+j-1] += a[i] * b[j]; end; c)
function grow((A, B, C), k, z, al, m, d)
    sx, sz, q = [al + z, 1.0], [al + m * z, 1.0], [al, 1.0]; N = size(A, 1); T = m == 0 ? 4 : 6          # polynomials in p, multiplied by (sx sz)^2 or, without m, sx^2
    a, b, c, e = m == 0 ? (pm(sx, sx), pm(q, sx), pm(q, q), pm([0.0, d, 1.0], pm(sx, sx))) : (pm(pm(q, q), pm(sx, sx)), pm(pm(q, q), pm(sx, sz)), pm(pm(q, q), pm(sz, sz)), pm([0.0, d, 1.0], pm(pm(sx, sx), pm(sz, sz))))
    P = [zeros(N, N) for _ in 0:T]; for (i, v) in enumerate(a); P[i] .+= v .* A; end; for (i, v) in enumerate(b); P[i] .+= k * v .* B; end; for (i, v) in enumerate(c); P[i] .+= k^2 * v .* C; end; for (i, v) in enumerate(e), j in 1:N; P[i][j, j] += v; end
    F = zeros(T * N, T * N); for i in 1:T-1, j in 1:N; F[(i-1)*N+j, i*N+j] = 1; end; for i in 1:T; F[(T-1)*N+1:T*N, (i-1)*N+1:i*N] .= -P[i]; end; v = eigvals!(F); i = argmax(real.(v)); real(v[i]), abs(imag(v[i]))
end
if abspath(PROGRAM_FILE) == @__FILE__
    pl = Dict(nu => plate(nu) for nu in (0.25, 0.3)); ks = exp.(range(log(0.1), log(60), 32)); zs = (0.5, 1.5, 5.0, 15.0, 50.0)
    forms = [("PML", 0.0, 0.0, 0.0); [("PML, d = $c z", 0.0, 0.0, c) for c in (0.1, 0.3, 1.0)]; [("multi-axial m $m", 0.0, m, 0.0) for m in (0.05, 0.1, 0.2, 0.3, 0.5)]; [("shift al $a", a, 0.0, 0.0) for a in (2.0, 5.0, 15.0)]; [("shift al 5, d $c z", 5.0, 0.0, c) for c in (0.03, 0.1)]; ("shift al 5, m 0.1", 5.0, 0.1, 0.0)]
    for (nm, al, m, c) in forms, nu in (0.25, 0.3); o = String[]
        for z in zs; r = Vector{Tuple{Float64,Float64,Float64}}(undef, length(ks)); Threads.@threads for i in eachindex(ks); g = grow(pl[nu], ks[i], z, al, m, c * z); r[i] = (g[1], g[2], ks[i]); end; b = maximum(r); push!(o, @sprintf("%+.4f (w %.1f k %.1f)", b...)); end
        @printf("%-22s nu %.2f, zeta %s: %s\n", nm, nu, string(zs), join(o, "  ")); flush(stdout); end
end
