# Discrete adjoint of the time march A₊u(n+1) + A₀u(n) + A₋u(n-1) = b(n) of a CutSim (any operator of operatorSystem: Vs = 0 in the water, image,
# cut cells + ghosts, Nitsche). The marched matrices are the reduced ones (E'ME, X'MX), so their plain transposes give the exact adjoint: no adjoint
# boundary or interface condition has to be written.
#   Parameters m: μ = μ_true (1 + Φ m) in every region, ρ fixed. ∂A/∂m_k: basis functions whose rows cannot meet are perturbed together (one "colour"),
#   dA = (A(+ε) - A(-ε)) / 2ε. A is affine in μ for every operator without Nitsche (difference exact); with Nitsche X depends on μ too (relative error ~ ε²).
"March storing the free unknowns: traces (nrec × nt) and U (nfree × nt). f(b, n) adds the right-hand side."
function forwardStore(T::CutSim, f!, ir; T0=Float64)
    n = length(T.free); U = zeros(T0, n, T.nt); um, u, b = zeros(n), zeros(n), zeros(n); tr = zeros(length(ir), T.nt)
    for it in 2:T.nt-1
        mul!(b, T.A0, u, -1.0, 0.0); mul!(b, T.Am, um, -1.0, 1.0); f!(b, it); up = T.F \ b; um, u = u, up; U[:, it+1] .= u; tr[:, it+1] .= u[ir]
    end
    return tr, U
end
freeIndex(T::CutSim, ks) = (p = Dict(k => i for (i, k) in enumerate(T.free)); [p[k] for k in ks])
srcRHS(T::CutSim, src) = (i = freeIndex(T, first.(src)); (b, n) -> for (k, (_, w)) in zip(i, src); b[k] += w[n]; end)
"Λ (nfree × nt): A₊ᵀλ(k-1) = -g(k) - A₀ᵀλ(k) - A₋ᵀλ(k+1), g = residual r at the receivers (J = ½ Σ r²)."
function adjointStore(T::CutSim, r, ir)
    n = length(T.free); Λ = zeros(n, T.nt); Ft = transpose(T.F); b, l1, l2 = zeros(n), zeros(n), zeros(n)
    for k in T.nt:-1:3
        mul!(b, transpose(T.A0), l1, -1.0, 0.0); mul!(b, transpose(T.Am), l2, -1.0, 1.0); for (j, i) in enumerate(ir); b[i] -= r[j, k]; end
        l = Ft \ b; l2, l1 = l1, l; Λ[:, k-1] .= l
    end
    return Λ
end
"Colours of the tensor basis (P × P): functions of one colour are P spacings apart. Returns the colours and, for each row (free node), its function of each colour."
function basisColours(B::Basis, D::Disc, free; P=6)
    nx, nz = length(B.xs), length(B.zs); id(i, j) = i + (j - 1) * nx; xz(k) = (mod(k - 1, D.g.nx) * D.h, div(k - 1, D.g.nx) * D.h); near(x, xs, c) = (I = c:P:length(xs); isempty(I) ? 0 : I[argmin(abs.(xs[I] .- x))])
    return [([id(i, j) for i in a:P:nx for j in b:P:nz], [(p = xz(k); i = near(p[1], B.xs, a); j = near(p[2], B.zs, b); i == 0 || j == 0 ? 0 : id(i, j)) for k in free]) for a in 1:P for b in 1:P if a <= nx && b <= nz]
end
"[(dA₊, dA₀, dA₋), owner of each row] per colour, around the coefficients m. system(μfactor) assembles the operator without factorisation."
function colourDerivatives(system, B::Basis, D::Disc, Φ, m, free; ε=1e-4, P=6)
    map(basisColours(B, D, free; P)) do (ks, own); e = zeros(length(m)); e[ks] .= ε; f(x) = reshape(1 .+ Φ * x, D.g.nx, D.g.nz); p, q = system(f(m + e)), system(f(m - e)); ((p.Ap - q.Ap) / 2ε, (p.A0 - q.A0) / 2ε, (p.Am - q.Am) / 2ε), own; end
end
"dJ/dm_k = Σ_n λ(n)ᵀ (dA₊u(n+1) + dA₀u(n) + dA₋u(n-1))."
function adjointGradient(dAs, U, Λ, K)
    g = zeros(K); n, nt = size(U); y = zeros(n)
    for ((a, b, c), own) in dAs; z = zeros(n); for k in 2:nt-1; mul!(y, a, view(U, :, k + 1)); mul!(y, b, view(U, :, k), 1.0, 1.0); mul!(y, c, view(U, :, k - 1), 1.0, 1.0); z .+= y .* view(Λ, :, k); end
        for i in 1:n; own[i] > 0 && (g[own[i]] += z[i]); end; end
    return g
end
"J v: linearised march for the direction v (same dA as the gradient)."
function linearised(T::CutSim, dAs, U, v, ir)
    w = [(o > 0 ? v[o] : 0.0) for o in dAs[1][2]]; S = [spzeros(length(w), length(w)) for _ in 1:3]
    for (A, own) in dAs; W = Diagonal([o > 0 ? v[o] : 0.0 for o in own]); for t in 1:3; S[t] += W * A[t]; end; end
    return forwardStore(T, (b, n) -> (mul!(b, S[1], view(U, :, n + 1), -1.0, 1.0); mul!(b, S[2], view(U, :, n), -1.0, 1.0); mul!(b, S[3], view(U, :, n - 1), -1.0, 1.0)), ir)[1]
end
"Same gradient, cheaper: the products λ_i(n) u_j(n+s) are summed over time on the sparsity pattern of the dA (cost of about one product by A per step), then contracted once with all dA."
patternOf(dAs, t) = (P = mapreduce(x -> (A = copy(x[1][t]); fill!(A.nzval, 1.0); A), +, dAs); fill!(P.nzval, 0.0); P)
function correlateBlock!(C, U, Λ, s, steps)
    rv, nz = C.rowval, C.nzval
    Threads.@threads for j in axes(C, 2)
        @inbounds for n in steps; u = U[j, n+s]; @simd for p in nzrange(C, j); nz[p] += u * Λ[rv[p], n]; end; end
    end
end
function correlationGradient(dAs, U, Λ, K; blocks=64)
    g = zeros(K); Cs = [patternOf(dAs, t) for t in 1:3]
    nt = size(U, 2); for lo in 2:blocks:nt-1, (t, s) in zip(1:3, (1, 0, -1)); hi = min(lo + blocks - 1, nt - 1); correlateBlock!(Cs[t], U, Λ, s, lo:hi); end
    for (A3, own) in dAs, t in 1:3; A, C = A3[t], Cs[t]; for j in axes(A, 2), p in nzrange(A, j); i = A.rowval[p]; own[i] > 0 && (g[own[i]] += A.nzval[p] * C[i, j]); end; end
    return g
end
