# dev/matrixFree3D/hetero/surface/column.jl  (Claude, 22 Dec 2026)
# Flat surface: Bloch analysis of the explicit march. The condensed rows of the centre column of a small box are summed over x, y with
# exp(i(kx dx + ky dy)): (3 nz) x (3 nz) matrices A, L1, L2, Q per horizontal wavenumber. One step (k corrections) is
#   x = 2u - um;  k times: x += Q(-(L1 um + L2 u) - A x)     -> amplification matrix G on (u, um); growth = log(max|eig G|) per step.
using SparseArrays, LinearAlgebra, Printf, Serialization
"Condensed rows of the centre column: list of (row, dx, dy, kz', field, value) for A, L1, L2."
function columnRows(d)
    o = d.op; NP, NF = o.NP, o.NF; Ns = length(o.pts); CI = CartesianIndices(o.shape); LI = LinearIndices(o.shape)
    Et = sparse(transpose(o.E)); irr = Dict(r => j for (j, r) in enumerate(o.irrRows)); red = zeros(Int, NP); red[o.pts] .= 1:Ns
    ic, jc = cld(o.shape[1], 2), cld(o.shape[2], 2)
    ks = [k for k in 1:o.shape[3] if red[LI[ic, jc, k]] > 0]; pos = Dict(k => i for (i, k) in enumerate(ks))
    G = [sparse(transpose(o.gT))]                                  # columns = condensed rows
    out = [Tuple{Int,Int,Int,Int,Float64}[] for _ in 1:3]
    function emit(m, row, col, v)                                   # full column -> condensed
        for kk in nzrange(Et, col)
            c = rowvals(Et)[kk]; I = CI[o.pts[(c - 1) % Ns + 1]]; f = (c - 1) ÷ Ns + 1
            push!(out[m], (row, I[1] - ic, I[2] - jc, 3(pos[I[3]] - 1) + f, v * nonzeros(Et)[kk]))
        end
    end
    for (i, k) in enumerate(ks), e in 1:3
        s = red[LI[ic, jc, k]]; r = 3(s - 1) + e; row = 3(i - 1) + e
        if o.irregular[s]
            j = irr[r]
            for kk in nzrange(o.SA, j); emit(1, row, rowvals(o.SA)[kk], nonzeros(o.SA)[kk]); end
            for kk in nzrange(o.SL, j); c = rowvals(o.SL)[kk]; emit(2 + (c - 1) ÷ (3NP), row, (c - 1) % (3NP) + 1, nonzeros(o.SL)[kk]); end
        else
            for (q, of) in enumerate(o.cioff), f in 1:3
                J = CartesianIndex(ic, jc, k) + of; checkbounds(Bool, LI, J) || continue
                c = LI[J] + (f - 1) * NP; l = o.level[s]
                emit(1, row, c, o.stA[e, f, q, l]); emit(2, row, c, o.stL[e, f, q, 1, l]); emit(3, row, c, o.stL[e, f, q, 2, l])
            end
        end
        for kk in nzrange(G[1], r)
            v = rowvals(G[1])[kk]; w = nonzeros(G[1])[kk]
            for m in nzrange(o.gA, v); emit(1, row, rowvals(o.gA)[m], w * nonzeros(o.gA)[m]); end
            for m in nzrange(o.gL, v); c = rowvals(o.gL)[m]; emit(2 + (c - 1) ÷ (3NP), row, (c - 1) % (3NP) + 1, w * nonzeros(o.gL)[m]); end
        end
    end
    out, length(ks)
end
bloch(rows, n, kx, ky) = (M = zeros(ComplexF64, 3n, 3n); for (r, dx, dy, c, v) in rows; M[r, c] += v * cis(kx * dx + ky * dy); end; M)
"Centre predictor: inverse of the row sums per field; near27: folded rows, `sweeps` Jacobi sweeps."
function predictor(rowsA, n, kx, ky; near27=false, sweeps=2)
    C = zeros(3n, 3n); D = zeros(3n, 3n); P = zeros(ComplexF64, 3n, 3n)
    for (r, dx, dy, c, v) in rowsA
        i = (r - 1) ÷ 3; f = (c - 1) % 3 + 1; j = (c - 1) ÷ 3
        C[r, 3i+f] += v; dx == 0 && dy == 0 && i == j && (D[r, c] += v)
        t = i + clamp(j - i, -1, 1); P[r, 3t+f] += v * cis(kx * clamp(dx, -1, 1) + ky * clamp(dy, -1, 1))
    end
    Ci = inv(C); near27 || return complex(Ci)
    Di = inv(D); Q = complex(Ci); for _ in 1:sweeps; Q = Q + Di * (I - P * Q); end
    Q
end
"max |eig| of one step - 1, and the vector"
function growth(A, L1, L2, Q, k)
    N = size(A, 1); Id = Matrix{ComplexF64}(I, N, N); X = [2Id -Id]
    for _ in 1:k; X = X - Q * ([L2 L1] + A * X); end
    F = eigen([X; Id zeros(N, N)]); m = argmax(abs.(F.values)); abs(F.values[m]) - 1, F.values, F.vectors
end
"implicit: eigenvalues of A x + L2 u + L1 um = 0"
implicitGrowth(A, L1, L2) = (N = size(A, 1); maximum(abs, eigvals([-(A \ L2) -(A \ L1); Matrix(I, N, N) zeros(N, N)])) - 1)
function scan(rows, n; ks=range(0, π, 17), corr=(2, 4), near27=false, implicit=true)
    best = Dict{Any,Any}()
    for kx in ks, ky in ks
        kx == ky == 0 && continue; ky > kx && continue
        A, L1, L2 = (bloch(rows[m], n, kx, ky) for m in 1:3); Q = predictor(rows[1], n, kx, ky; near27)
        for c in corr; g = growth(A, L1, L2, Q, c)[1]; g > get(best, c, (-Inf,))[1] && (best[c] = (g, kx, ky)); end
        implicit && (g = implicitGrowth(A, L1, L2); g > get(best, :implicit, (-Inf,))[1] && (best[:implicit] = (g, kx, ky)))
    end
    best
end
if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(2)
    for f in ARGS
        d = deserialize(f); rows, n = columnRows(d); b = scan(rows, n; near27=d.P27 !== nothing)
        for (c, v) in sort(collect(b); by=x -> string(x[1])); @printf("%-34s nz %d  %-9s: max|G|-1 = %.2e at (kx, ky)dx = (%.2f, %.2f)\n", basename(f), n, c isa Int ? "$c corr." : c, v...); end
    end
end
