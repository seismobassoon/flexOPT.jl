# helpers/cmame/paper_figures/bandSolverBench.jl (Claude-authored, Dec 2026): per-(ω, l) cost of the
# spherical frequency loop, sparse assembly + UMFPACK LU (as in dev/spherical1Delastic/lib/sources1D.jl)
# vs an in-place banded LU without pivoting (as tipsv/tish). Random band matrix n = 2145, half band 9.
# Run: julia --project=. -t 1 helpers/cmame/paper_figures/bandSolverBench.jl  (13 Dec 2026, M1 Max: 9.8 ms vs 0.89 ms)

using SparseArrays, LinearAlgebra, Random
Random.seed!(1)
n = 2145; b = 9   # P-SV OPT5 h=5 km: 2 fields x 5 points, interleaved -> half bandwidth ~9
mk() = (A = spdiagm([k => randn(n - abs(k)) .+ 0im for k in -b:b]...); A + A')
T, H0, Hk, HL = mk(), mk(), mk(), mk()
T += 50I
rhs = randn(ComplexF64, n, 4)
op(ω, l) = (Λ = l * (l + 1); ω^2 .* T .+ H0 .+ sqrt(Λ) .* Hk .+ Λ .* HL)
f1(ω, l) = lu(op(ω, l)) \ rhs
f1(0.1 + 0.001im, 3)
t1 = @elapsed for l in 1:200; f1(0.1 + 0.001im, l); end
# banded: band storage, no pivoting (complex symmetric as in DSM), preallocated
function bandLU!(B, n, b)       # B[b+1+i-j, j] = A[i,j]
    @inbounds for k in 1:n-1
        piv = B[b+1, k]
        for i in k+1:min(k+b, n)
            m = B[b+1+i-k, k] / piv; B[b+1+i-k, k] = m
            for j in k+1:min(k+b, n)
                B[b+1+i-j, j] -= m * B[b+1+k-j, j]
            end
        end
    end
end
function bandSolve!(B, x, n, b)
    @inbounds for c in axes(x, 2)
        for k in 1:n, i in k+1:min(k+b, n); x[i, c] -= B[b+1+i-k, k] * x[k, c]; end
        for k in n:-1:1
            x[k, c] /= B[b+1, k]
            for i in max(1, k-b):k-1; x[i, c] -= B[b+1+i-k, k] * x[k, c]; end
        end
    end
end
Bs = [zeros(ComplexF64, 2b+1, n) for _ in 1:4]
for (B, M) in zip(Bs, (T, H0, Hk, HL)), j in 1:n, i in max(1,j-b):min(n,j+b); B[b+1+i-j, j] = M[i, j]; end
B = similar(Bs[1]); x = similar(rhs)
function f2!(B, x, ω, l)
    Λ = l * (l + 1); s = sqrt(Λ)
    @. B = ω^2 * Bs[1] + Bs[2] + s * Bs[3] + Λ * Bs[4]
    bandLU!(B, n, b); x .= rhs; bandSolve!(B, x, n, b)
end
f2!(B, x, 0.1 + 0.001im, 3)
println("check ", norm(x - f1(0.1 + 0.001im, 3)) / norm(x))
t2 = @elapsed for l in 1:200; f2!(B, x, 0.1 + 0.001im, l); end
println("sparse assemble+UMFPACK: ", round(1e3t1/200, digits=3), " ms per (ω,l);  banded in place: ", round(1e3t2/200, digits=3), " ms")
