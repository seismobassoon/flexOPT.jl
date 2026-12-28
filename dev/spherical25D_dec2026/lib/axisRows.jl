# dev/spherical25D_dec2026/lib/axisRows.jl -- rows of the columns next to the axis, integrated on s > 0 only
# (prototype, 21 Dec 2026; N. Fuji's OK for dev/ only; theory to be reviewed by him: axisRows_note.tex. NOT RUN YET.)
#
# Why. (1) The present rows integrate W_i with the SIGNED weight s on both sides of the axis; folded onto s > 0 this
# tests with W_i(s) − p W_i(−s), p = parity of the field, instead of W_i(s) + p W_i(−s): zero on the axis for the even
# fields (U_z of m = 0, U_+ of m = 1), non-zero for the odd ones, the opposite of what the regular fields do.
# (2) The rows of s = ½ and 3/2 interpolate the fields λ/s, μ/s … across their pole. Both touch the first two columns only.
#
# Here, for the test columns s = −½, ½, 3/2:
#   * the weak form is integrated over {s ≥ 0} ∩ {φ ≤ 0}: the axis is a straight cut, with no flux through it (s = 0);
#   * the row of s = −½ is KEPT (its hat overlaps 0 < s < ½); E'(…)E folds it on the row of s = ½ with the parity of
#     its own field, as every ghost row;
#   * the trial field is the polynomial of the regular expansion of order m through the nodes s = ½, 3/2, … :
#         U_± = (U_s ∓ U_φ)/2 :  U_+ ~ s^|m−1|,  U_- ~ s^(m+1),  U_z, χ ~ s^m,   then even powers
#     (U_φ ∝ −sin mφ in our convention, so U_+ is Nissen-Meyer et al.'s u_+). U/s is then a polynomial: the 1/s terms
#     are integrated exactly and never as a material;
#   * the smooth moduli (without s or 1/s) are interpolated cell by cell; the weight s is exact.
# trial = :row (each row its own expansion, as the recipe) | :cell (the two rows sharing a cell use the same one, the
# mean of both: rigid motions are then in the left null space cell by cell in s).
# Not the recipe's own Taylor inversion: 5 nodes in z, 3 (s = ±½) or 4 (s = 3/2) columns, tensor interpolation. The check
# against the recipe on an interior column is in axis_rows_check.jl.

using LinearAlgebra, SparseArrays

"Gauss points of the reference triangle (Duffy), weights summing to 1/2"
function _triGauss(n)
    x, w = gaussLegendre01(n)
    return [(a, b * (1 - a), wa * wb * (1 - a)) for (a, wa) in zip(x, w) for (b, wb) in zip(x, w)]
end

"clip a polygon (list of points) to {f ≤ 0}, f linear on it"
function _clip(poly, f)
    out = Tuple{Float64,Float64}[]; n = length(poly)
    for i in 1:n
        p, q = poly[i], poly[mod1(i + 1, n)]; fp, fq = f(p), f(q)
        fp <= 0 && push!(out, p)
        (fp <= 0) != (fq <= 0) && (t = fp / (fp - fq); push!(out, (p[1] + t * (q[1] - p[1]), p[2] + t * (q[2] - p[2]))))
    end
    return out
end

"linear φ on a triangle → (function, gradient)"
function _linearOn(V, φV)
    M = [V[2][1]-V[1][1] V[2][2]-V[1][2]; V[3][1]-V[1][1] V[3][2]-V[1][2]]
    g = M \ [φV[2] - φV[1], φV[3] - φV[1]]
    return (p -> φV[1] + g[1] * (p[1] - V[1][1]) + g[2] * (p[2] - V[1][2])), g
end

"quadrature (s, z, weight) of {φ ≤ 0} ∩ {s ≥ 0} in the cell whose lower node is c (grid units; φ linear per Kuhn triangle)"
function _cellQuad(φ, c, sC, zC, tri; both = false)      # both: s < 0 kept too, the axis cell in two halves
    out = NTuple{3,Float64}[]; s0, z0 = sC[c[1]], zC[c[2]]
    φc = (φ[c[1], c[2]], φ[c[1]+1, c[2]], φ[c[1], c[2]+1], φ[c[1]+1, c[2]+1]); all(>(0), φc) && return out
    for verts in flexOPT.kuhnSimplices(2)
        V = [(Float64(v[1]), Float64(v[2])) for v in verts]; φV = [Float64(φ[c[1]+v[1], c[2]+v[2]]) for v in verts]
        poly = V
        any(>(0), φV) && (poly = _clip(poly, _linearOn(V, φV)[1]))
        right = s0 < 0 && !isempty(poly) && !(both && s0 <= -1) ? _clip(poly, p -> -(s0 + p[1])) : poly
        left = both && -1 < s0 < 0 && !isempty(poly) ? _clip(poly, p -> s0 + p[1]) : empty(poly)
        for poly in (right, left), q in 2:length(poly)-1
            a, b, d = poly[1], poly[q], poly[q+1]
            J = abs((b[1] - a[1]) * (d[2] - a[2]) - (d[1] - a[1]) * (b[2] - a[2])); J < 1e-14 && continue
            for (x, y, w) in tri
                push!(out, (s0 + a[1] + x * (b[1] - a[1]) + y * (d[1] - a[1]), z0 + a[2] + x * (b[2] - a[2]) + y * (d[2] - a[2]), w * J))
            end
        end
    end
    return out
end

"quadrature (s, z, weight, n_s, n_z) of {φ = 0} ∩ {s ≥ 0} in a cell, n out of the φ ≤ 0 side (the same Γ_h)"
function _cellGammaQuad(φ, c, sC, zC, g01; both = false)
    out = NTuple{5,Float64}[]; s0, z0 = sC[c[1]], zC[c[2]]
    for verts in flexOPT.kuhnSimplices(2)
        V = [(Float64(v[1]), Float64(v[2])) for v in verts]; φV = [Float64(φ[c[1]+v[1], c[2]+v[2]]) for v in verts]
        ins = findall(<=(0), φV); ou = findall(>(0), φV); (isempty(ins) || isempty(ou)) && continue
        cr(i, j) = (t = φV[i] / (φV[i] - φV[j]); (V[i][1] + t * (V[j][1] - V[i][1]), V[i][2] + t * (V[j][2] - V[i][2])))
        P, Q = length(ins) == 1 ? (cr(ins[1], ou[1]), cr(ins[1], ou[2])) : (cr(ins[1], ou[1]), cr(ins[2], ou[1]))
        g = _linearOn(V, φV)[2]; n = g ./ norm(g)
        fP, fQ = s0 + P[1], s0 + Q[1]; segs = [(P, Q)]
        if fP * fQ < 0
            t = fP / (fP - fQ); X = (P[1] + t * (Q[1] - P[1]), P[2] + t * (Q[2] - P[2])); segs = [(P, X), (X, Q)]
        end
        for (A, B) in segs
            !both && 2s0 + A[1] + B[1] <= 0 && continue
            L = hypot(B[1] - A[1], B[2] - A[2]); L < 1e-15 && continue
            for (t, w) in zip(g01...)
                push!(out, (s0 + A[1] + t * (B[1] - A[1]), z0 + A[2] + t * (B[2] - A[2]), w * L, n[1], n[2]))
            end
        end
    end
    return out
end

"one s-expansion: grid columns `cols` at `s`, one exponent list per channel; c[ch][q, j] = coefficient of s^e[ch][q] for node j"
struct AxisTrial
    cols::Vector{Int}
    e::Vector{Vector{Int}}
    c::Vector{Matrix{Float64}}
end
function AxisTrial(cols, sC, exps)
    s = sC[cols]
    AxisTrial(collect(cols), exps, [inv([s[j]^e[q] for j in eachindex(s), q in eachindex(e)]) for e in exps])
end
"regular expansion of order m through the first nc columns s = ½ … (channels +, −, z)"
regularTrial(m, nc, iR, sC) = AxisTrial(iR:iR+nc-1, sC, [collect(l .+ 2 .* (0:nc-1)) for l in (abs(m - 1), m + 1, m)])
"plain polynomial through the 5 columns around i (no axis structure), for the check in the interior"
plainTrial(i, sC) = AxisTrial(i-2:i+2, sC, [collect(0:4) for _ in 1:3])

"g, ∂s g, g/s of every node of the expansion, channel ch, at s > 0"
function _evalS!(g, dg, gs, T::AxisTrial, ch, s)
    for j in eachindex(T.cols)
        a = b = d = 0.0
        for (q, e) in enumerate(T.e[ch])
            k = T.c[ch][q, j]; a += k * s^e; d += k * s^(e - 1); e > 0 && (b += k * e * s^(e - 1))
        end
        g[j] = a; dg[j] = b; gs[j] = d
    end
end

const _VZ5 = inv([Float64(ζ)^q for ζ in -2:2, q in 0:4])          # Lagrange polynomials on ζ = −2 … 2
_evalZ!(h, dh, ζ) = for k in 1:5
    h[k] = sum(_VZ5[q+1, k] * ζ^q for q in 0:4); dh[k] = sum(_VZ5[q+1, k] * q * ζ^(q - 1) for q in 1:4)
end
const _VM6 = inv([Float64(t)^q for t in -2:3, q in 0:5])          # material: the 6 nodes centred on the cell
_matW!(h, t) = for k in 1:6; h[k] = sum(_VM6[q+1, k] * t^q for q in 0:5); end

"expansions used by the test column i in the cell of lower column il: [(weight, AxisTrial)]"
function _trialsOf(i, il, iR, m, sC, trial, T3, T4)
    own = i <= iR ? T3 : T4
    (trial === :cell && il == iR) && return ((0.5, T3), (0.5, T4))
    return ((1.0, own),)
end

"""
    axisSolidRows(m, φ, sC, zC, C, ρ; trial = :row, cols = nothing) -> (K, M)   field-blocked 3Np × 3Np

Rows of the columns s = −½, ½, 3/2 (all three fields): ∫ s ε(W)·C·ε(U) and ∫ s ρ W·U over {φ ≤ 0, s ≥ 0}.
C: Dict of nodal arrays :C11 … :C66 (:C43 for C34) without s, ρ nodal. `cols` = other columns with a plain expansion (check).
"""
function axisSolidRows(m, φ, sC, zC, C, ρ; trial::Symbol = :row, cols = nothing, nq = 10)
    trial in (:row, :cell) || error("trial = :row | :cell")
    n1, n2 = length(sC), length(zC); Np = n1 * n2; LI = LinearIndices((n1, n2)); iR = findfirst(==(0.5), sC); iR >= 3 || error("ng ≥ 2")
    T3, T4 = regularTrial(m, 3, iR, sC), regularTrial(m, 4, iR, sC); tri = _triGauss(nq)
    ks = (:C11, :C12, :C13, :C14, :C22, :C23, :C24, :C33, :C43, :C44, :C55, :C56, :C66); arr = [C[k] for k in ks]
    pos = ((1, 1), (1, 2), (1, 3), (1, 4), (2, 2), (2, 3), (2, 4), (3, 3), (3, 4), (4, 4), (5, 5), (5, 6), (6, 6))
    Ki, Kj, Kv, Mv = Int[], Int[], Float64[], Float64[]
    g, dg, gs = zeros(5), zeros(5), zeros(5); h, dh = zeros(5), zeros(5); ma, mb = zeros(6), zeros(6)
    D = zeros(6, 6); quad = Dict{Tuple{Int,Int},Vector{NTuple{3,Float64}}}()
    for i in (cols === nothing ? (iR-1:iR+1) : cols), k in 4:n2-3
        acc = Dict{AxisTrial,Tuple{Matrix{Float64},Matrix{Float64}}}(); hit = false
        for il in i-1:i, kl in k-1:k
            sC[il+1] <= 0 && continue                                          # the cell lies in s < 0
            Q = get!(() -> _cellQuad(φ, (il, kl), sC, zC, tri), quad, (il, kl)); isempty(Q) && continue; hit = true
            Ts = cols === nothing ? _trialsOf(i, il, iR, m, sC, trial, T3, T4) : ((1.0, plainTrial(i, sC)),)
            for (wT, T) in Ts
                nc = length(T.cols)
                AK, AM = get!(() -> (zeros(3, 15nc), zeros(3, 15nc)), acc, T)
                Bu = zeros(6, 15nc); Nu = zeros(3, 15nc); DB = zeros(6, 15nc); Bw = zeros(6, 3)
                for (s, z, w) in Q
                    fill!(D, 0.0); _matW!(ma, s - sC[il]); _matW!(mb, z - zC[kl]); r = 0.0
                    for b in 1:6, a in 1:6
                        J = CartesianIndex(clamp(il - 3 + a, 1, n1), clamp(kl - 3 + b, 1, n2)); v = ma[a] * mb[b]; r += v * ρ[J]
                        for q in eachindex(arr); D[pos[q]...] += v * arr[q][J]; end
                    end
                    for (p, q) in pos; D[q, p] = D[p, q]; end
                    # test: W = hat(s − s_i) hat(z − z_k) on each field
                    xs, xz = s - sC[i], z - zC[k]; Hs, Hz = 1 - abs(xs), 1 - abs(xz); dHs, dHz = -sign(xs) * Hz, -sign(xz) * Hs
                    W = Hs * Hz; Ws = W / s; fill!(Bw, 0.0)
                    Bw[1, 1] = dHs; Bw[3, 1] = Ws; Bw[4, 1] = dHz; Bw[5, 1] = -m * Ws
                    Bw[3, 2] = m * Ws; Bw[5, 2] = dHs - Ws; Bw[6, 2] = dHz
                    Bw[2, 3] = dHz; Bw[4, 3] = dHs; Bw[6, 3] = -m * Ws
                    # trial: channels +: (U_s, U_φ) = (g, −g); −: (g, g); nodal U_s = 1 → (½, ½), U_φ = 1 → (−½, ½)
                    _evalZ!(h, dh, xz); fill!(Bu, 0.0); fill!(Nu, 0.0)
                    for ch in 1:3
                        _evalS!(g, dg, gs, T, ch, s)
                        for kk in 1:5, j in 1:nc
                            f, fs, fz = g[j] * h[kk], dg[j] * h[kk], g[j] * dh[kk]; fo = gs[j] * h[kk]; n0 = (j - 1) + nc * (kk - 1)
                            if ch == 3
                                q = n0 + 1 + 10nc; Bu[2, q] += fz; Bu[4, q] += fs; m > 0 && (Bu[6, q] -= m * fo); Nu[3, q] += f
                            else
                                σ = ch == 1 ? -1.0 : 1.0                       # U_φ = σ g
                                for (fl, a) in ((1, 0.5), (2, 0.5σ))
                                    q = n0 + 1 + 5nc * (fl - 1); hoop = 1 + σ * m; h5 = m + σ
                                    Bu[1, q] += a * fs; hoop != 0 && (Bu[3, q] += a * hoop * fo); Bu[4, q] += a * fz
                                    Bu[5, q] += a * σ * fs; h5 != 0 && (Bu[5, q] -= a * h5 * fo); Bu[6, q] += a * σ * fz
                                    Nu[1, q] += a * f; Nu[2, q] += a * σ * f
                                end
                            end
                        end
                    end
                    mul!(DB, D, Bu); mul!(AK, Bw', DB, wT * w * s, 1.0); AM .+= (wT * w * s * r * W) .* Nu
                end
            end
        end
        hit || continue
        for (T, (AK, AM)) in acc, fl in 1:3, kk in 1:5, (j, jc) in enumerate(T.cols)
            q = j + length(T.cols) * (kk - 1) + 5length(T.cols) * (fl - 1); col = LI[jc, k-3+kk] + (fl - 1) * Np
            for f in 1:3
                push!(Ki, LI[i, k] + (f - 1) * Np); push!(Kj, col); push!(Kv, AK[f, q]); push!(Mv, AM[f, q])
            end
        end
    end
    return sparse(Ki, Kj, Kv, 3Np, 3Np), sparse(Ki, Kj, Mv, 3Np, 3Np)
end

"rows of the fluid potential next to the axis: ∫ s/ρ (∇W·∇χ + m² Wχ/s²) and ∫ s/κ Wχ; iρ, iκ: nodal 1/ρ, 1/κ"
function axisFluidRows(m, φ, sC, zC, iρ, iκ; trial::Symbol = :row, nq = 10)
    n1, n2 = length(sC), length(zC); Np = n1 * n2; LI = LinearIndices((n1, n2)); iR = findfirst(==(0.5), sC)
    T3, T4 = regularTrial(m, 3, iR, sC), regularTrial(m, 4, iR, sC); tri = _triGauss(nq)
    Ki, Kj, Kv, Mv = Int[], Int[], Float64[], Float64[]
    g, dg, gs = zeros(5), zeros(5), zeros(5); h, dh = zeros(5), zeros(5); ma, mb = zeros(6), zeros(6)
    for i in iR-1:iR+1, k in 4:n2-3, il in i-1:i, kl in k-1:k
        sC[il+1] <= 0 && continue
        Q = _cellQuad(φ, (il, kl), sC, zC, tri); isempty(Q) && continue
        for (wT, T) in _trialsOf(i, il, iR, m, sC, trial, T3, T4)
            nc = length(T.cols); AK, AM = zeros(nc, 5), zeros(nc, 5)
            for (s, z, w) in Q
                _matW!(ma, s - sC[il]); _matW!(mb, z - zC[kl]); a1 = a2 = 0.0
                for b in 1:6, a in 1:6
                    J = CartesianIndex(clamp(il - 3 + a, 1, n1), clamp(kl - 3 + b, 1, n2)); v = ma[a] * mb[b]; a1 += v * iρ[J]; a2 += v * iκ[J]
                end
                xs, xz = s - sC[i], z - zC[k]; Hs, Hz = 1 - abs(xs), 1 - abs(xz); W = Hs * Hz
                _evalZ!(h, dh, xz); _evalS!(g, dg, gs, T, 3, s); c = wT * w * s
                for kk in 1:5, j in 1:nc
                    v = -sign(xs) * Hz * dg[j] * h[kk] - sign(xz) * Hs * g[j] * dh[kk]
                    m > 0 && (v += m^2 * W / s * gs[j] * h[kk])
                    AK[j, kk] += c * a1 * v; AM[j, kk] += c * a2 * W * g[j] * h[kk]
                end
            end
            for kk in 1:5, (j, jc) in enumerate(T.cols)
                push!(Ki, LI[i, k]); push!(Kj, LI[jc, k-3+kk]); push!(Kv, AK[j, kk]); push!(Mv, AM[j, kk])
            end
        end
    end
    return sparse(Ki, Kj, Kv, Np, Np), sparse(Ki, Kj, Mv, Np, Np)
end

"""
    axisCouplingRows(m, φf, sC, zC; trial) -> (BS (3Np × Np), BF (Np × 3Np))

Solid rows ∮ s W χ n_s and fluid rows ∮ s W u·n_s next to the axis over Γ_h of the fluid level set φf, n_s = −n(φf) out
of the solid; χ and u by their regular expansions.
"""
function axisCouplingRows(m, φ, sC, zC; trial::Symbol = :row)
    n1, n2 = length(sC), length(zC); Np = n1 * n2; LI = LinearIndices((n1, n2)); iR = findfirst(==(0.5), sC)
    T3, T4 = regularTrial(m, 3, iR, sC), regularTrial(m, 4, iR, sC); g01 = gaussLegendre01(12)
    Si, Sj, Sv, Fi, Fj, Fv = Int[], Int[], Float64[], Int[], Int[], Float64[]
    g, dg, gs = zeros(5), zeros(5), zeros(5); h, dh = zeros(5), zeros(5)
    for i in iR-1:iR+1, k in 4:n2-3, il in i-1:i, kl in k-1:k
        sC[il+1] <= 0 && continue
        Q = _cellGammaQuad(φ, (il, kl), sC, zC, g01); isempty(Q) && continue
        for (wT, T) in _trialsOf(i, il, iR, m, sC, trial, T3, T4), (s, z, w, ns, nz) in Q
            xz = z - zC[k]; c = -wT * w * s * (1 - abs(s - sC[i])) * (1 - abs(xz)); _evalZ!(h, dh, xz); r = LI[i, k]
            for ch in 1:3
                _evalS!(g, dg, gs, T, ch, s)
                for kk in 1:5, (j, jc) in enumerate(T.cols)
                    l = LI[jc, k-3+kk]; v = c * g[j] * h[kk]
                    if ch == 3
                        push!(Si, r); push!(Sj, l); push!(Sv, v * ns); push!(Si, r + 2Np); push!(Sj, l); push!(Sv, v * nz)
                        push!(Fi, r); push!(Fj, l + 2Np); push!(Fv, v * nz)
                    else                                                       # U_s = U_+ + U_-
                        push!(Fi, r); push!(Fj, l); push!(Fv, 0.5v * ns)
                        push!(Fi, r); push!(Fj, l + Np); push!(Fv, (ch == 1 ? -0.5 : 0.5) * v * ns)
                    end
                end
            end
        end
    end
    return sparse(Si, Sj, Sv, 3Np, Np), sparse(Fi, Fj, Fv, Np, 3Np)
end

"field-blocked copy of a prepared operator (rows (node − 1) NF + f → node + (f − 1) Np)"
_blocked(A, Np, NF) = NF == 1 ? A : sparse([lp + (f - 1) * Np for lp in 1:Np for f in 1:NF],
    [(lp - 1) * NF + f for lp in 1:Np for f in 1:NF], ones(NF * Np), NF * Np, NF * Np) * A

"E'(mask·A + R)E with A the recipe rows of the far columns (mask) and R the field-blocked rows next to the axis"
foldReduce(A, R, E, farMask, NF) = E' * (Diagonal(repeat(farMask, NF)) * _blocked(A, length(farMask), NF) + R) * E

"""
    momentRHS25DHat(sys, M, rs)

M:∇w(0, z_s) of the FOLDED test functions themselves (axis = :fold): the pure Galerkin source of Nissen-Meyer et al. 2007,
eqs 5–7, no fit and no rescaling. On 0 < s < ½ the folded hats of s = ±½ are 2s (odd field) or 1 (even field).
"""
function momentRHS25DHat(sys, M, rs)
    Mxx, Myy, Mzz, Mxz, _, _ = M; m = sys.m; Np = sys.Np; LI = LinearIndices(sys.shape)
    zc = rs / sys.dx; k = searchsortedlast(sys.zC, zc); a = zc - sys.zC[k]; i = findfirst(==(0.5), sys.sC); r = zeros(3Np)
    for (kk, H, dH) in ((k, 1 - a, -1.0), (k + 1, a, 1.0))
        l = LI[i, kk]
        if m == 0
            r[l] += (Mxx + Myy) * 2H; r[l+2Np] += Mzz * dH
        elseif m == 1
            r[l] += 2Mxz * 0.5dH; r[l+Np] -= 2Mxz * 0.5dH; r[l+2Np] += 2Mxz * 2H
        else
            r[l] += 2 * (Mxx - Myy) * 0.5 * 2H; r[l+Np] -= 2 * (Mxx - Myy) * 0.5 * 2H
        end
    end
    c = 1 / (sys.ρ0 * sys.v0^2 * sys.dx^3) / 2π
    return vcat(sys.EE' * (c .* r), zeros(sys.Nf))
end

"the exact M:∇w(0, z_s) read on the NEAREST columns s = ½ … 5/2 (to use with axis = :fold)"
momentRHS25DNear(sys, M, rs) = momentRHS25DRegular(sys, M, rs; sMin = 0.0, sMax = 3.0, zHalf = 3.0, degree = 5, σ = 2.0)
