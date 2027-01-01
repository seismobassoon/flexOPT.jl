# dev/matrixFree3D/hetero/surface/pml.jl  (Claude, 22-23 Dec 2026)
# Matched layers on the four sides (x, y) of layerMarch, with flat free surfaces and cut gaps going through them. s_a = 1 + zeta_a/(p + al) (p = d/dt), al = frequency shift. Momentum times s_x s_y, plus a very weak damping mix (zeta_x + zeta_y):
#   rho [s_x s_y p^2 + mix (zeta_x + zeta_y) p] u = -[(s_y/s_x) K_xx + (s_x/s_y) K_yy + s_x s_y K_zz + s_y K_xz + s_x K_yz + K_xy] u
# Why: waves whose group and phase velocities are opposed grow in a PML. PREM (P-SV, free surface and CMB) has them near 460 s (cg/cp = -0.02), thin plates too; SH has none. With al between that wave and the band used (0.05 1/s; 30 s is 0.21 1/s)
# the layer hardly acts on them (growth 1e-5 per step instead of 1e-4) and a damping of 0.1 to 0.3 % of zeta turns this into decay (pmlPrem.jl), without a visible reflection. Waves of 100 s and more are absorbed less. Tried and dropped: damping alone
# (al = 0), multi-axial layers (stable, but they reflect 1 to 2.5 % per 1 % of zeta put on z). The weights are those of the column node, as in the mass (with the row node: not symmetric, growth 5 times larger).
# In the layers the whole stiffness is rebuilt from tensor products with the weights of the OPT3 rows (1/12, 10/12, 1/12 across; gap by gap in z, one material per gap) and replaces the march rows
# there, so that the terms that must cancel at low frequency do so exactly. Same rows as the march to 5e-4 without damping, to 4e-3 with a 3 % gradient per plane (checkPML.jl). stepCheck.jl: march against the matrix of one step (pmlStep.jl).
# No closures in the kernels: a version with closures gave wrong values on Metal (right on the CPU); gpuPML.jl compares the two.
# Memory: U = u/(p + al), V = U/(p + al) (corners), fx, fy = (s_y/s_x - 1) d_x u, (s_x/s_y - 1) d_y u on the edges, in slabs that contain only the layers. Material: column of the row node (constant along the normal of the layer).
# The water oscillator is only damped in the layers. Z = (largest zeta dt, al dt, mix).
@inline zetaP(i::Int32, n::Int32, L::Int32, Z::T) where {T} = (x = max(L + Int32(1) - i, i - (n - L), Int32(0)); L == Int32(0) ? zero(T) : T(x * x) * Z / T(L)^2)          # zeta dt at a node
@inline zetaE(i::Int32, n::Int32, L::Int32, Z::T) where {T} = (x = max(T(L) + T(0.5) - T(i), T(i) + T(0.5) - T(n - L), zero(T)); L == Int32(0) ? zero(T) : x * x * Z / T(L)^2)  # edge i, i + 1
@kernel function k_pmlMemory!(U, V, fx, fy, @Const(u), @Const(um), i0::Int32, j0::Int32, n::NTuple{3,Int32}, L::NTuple{2,Int32}, Z, nx::Int32, nxy::Int32, corner::Bool)
    a, b, k = @index(Global, NTuple); T = eltype(U); i = Int32(a) + i0; j = Int32(b) + j0; q = Int32(3) * (i + j * nx + Int32(k) * nxy)       # i, j = 0 .. n + 1 (0 and n + 1: halo, u = 0)
    zx, zy = zetaP(i, n[1], L[1], Z[1]), zetaP(j, n[2], L[2], Z[1]); ex, ey = zetaE(i, n[1], L[1], Z[1]), zetaE(j, n[2], L[2], Z[1]); H = T(0.5); al = Z[2]; o = one(T); g1 = (o - H * al) / (o + H * al); g2 = H / (o + H * al); hx = H * (ex + al); hy = H * (ey + al)
    @inbounds for c in Int32(1):Int32(3)
        s = u[q+c] + um[q+c]; Uo = U[c, a, b, k]; Un = g1 * Uo + g2 * s; U[c, a, b, k] = Un; corner && (V[c, a, b, k] = g1 * V[c, a, b, k] + g2 * (Uo + Un))
        dx = i <= n[1] ? u[q+Int32(3)+c] + um[q+Int32(3)+c] - s : zero(T); dy = j <= n[2] ? u[q+Int32(3)*nx+c] + um[q+Int32(3)*nx+c] - s : zero(T)
        fx[c, a, b, k] = ((o - hx) * fx[c, a, b, k] + H * (zy - ex) * dx) / (o + hx); fy[c, a, b, k] = ((o - hy) * fy[c, a, b, k] + H * (zx - ey) * dy) / (o + hy)
    end
end
# values at a node (x, y, z) of the slab, three components: u + A U; valV: P V
@inline val3(u, U, o::Int32, nx::Int32, nxy::Int32, A, x::Int32, y::Int32, z::Int32) = @inbounds (q = o + Int32(3) * (x + y * nx + z * nxy); (u[q+Int32(1)] + A * U[1, x, y, z], u[q+Int32(2)] + A * U[2, x, y, z], u[q+Int32(3)] + A * U[3, x, y, z]))
@inline valV(V, P, corner::Bool, x::Int32, y::Int32, z::Int32) = @inbounds corner ? (P * V[1, x, y, z], P * V[2, x, y, z], P * V[3, x, y, z]) : (zero(P), zero(P), zero(P))
@inline pick3(z::NTuple{3}, t::Int32) = t == Int32(0) ? z[2] : t < Int32(0) ? z[1] : z[3]
@inline add3(a, w, b) = (a[1] + w * b[1], a[2] + w * b[2], a[3] + w * b[3]); @inline sub3(a, b) = (a[1] - b[1], a[2] - b[2], a[3] - b[3])
@inline function edgeDiff(u, f, o::Int32, nx::Int32, nxy::Int32, d::Int32, dx::Int32, dy::Int32, x::Int32, y::Int32, z::Int32)      # (edge before) - (edge after) node x, y; d = offset of the next node
    q = o + Int32(3) * (x + y * nx + z * nxy); x1, y1 = x - dx, y - dy
    @inbounds (f[1, x1, y1, z] - f[1, x, y, z] + eltype(u)(2) * u[q+Int32(1)] - u[q-d+Int32(1)] - u[q+d+Int32(1)], f[2, x1, y1, z] - f[2, x, y, z] + eltype(u)(2) * u[q+Int32(2)] - u[q-d+Int32(2)] - u[q+d+Int32(2)],
        f[3, x1, y1, z] - f[3, x, y, z] + eltype(u)(2) * u[q+Int32(3)] - u[q-d+Int32(3)] - u[q+d+Int32(3)])
end
"one gap: k2 = other plane, sg = -1 below, +1 above"
@inline function pmlGap(u::AbstractArray{T}, U, V, fx, fy, lam::T, mu::T, f::T, x::T, o::Int32, nx::Int32, nxy::Int32, a::Int32, b::Int32, k::Int32, k2::Int32, sg::T, zx::NTuple{3,T}, zy::NTuple{3,T}, corner::Bool, own::Bool) where {T}
    r1 = r2 = r3 = zero(T); M = lam + T(2) * mu; I0, I1, I3 = Int32(0), Int32(1), Int32(3)
    for t in Int32(-1):I1
        w = t == I0 ? T(10 / 12) : T(1 / 12); w6 = t == I0 ? T(2 / 3) : T(1 / 6); wb = own ? w6 : w
        g = edgeDiff(u, fx, o, nx, nxy, I3, I1, I0, a, b + t, k); h = edgeDiff(u, fx, o, nx, nxy, I3, I1, I0, a, b + t, k2); c1 = w * T(5 / 12); c2 = w * T(1 / 12)                # K_xx
        r1 += M * (c1 * g[1] + c2 * h[1]); r2 += mu * (c1 * g[2] + c2 * h[2]); r3 += mu * (c1 * g[3] + c2 * h[3])
        g = edgeDiff(u, fy, o, nx, nxy, I3 * nx, I0, I1, a + t, b, k); h = edgeDiff(u, fy, o, nx, nxy, I3 * nx, I0, I1, a + t, b, k2)                                               # K_yy
        r1 += mu * (c1 * g[1] + c2 * h[1]); r2 += M * (c1 * g[2] + c2 * h[2]); r3 += mu * (c1 * g[3] + c2 * h[3])
        for t2 in Int32(-1):I1                                                                                                                                                   # K_zz
            w2 = w * (t2 == I0 ? T(10 / 12) : T(1 / 12)); zs, zp = pick3(zx, t2) + pick3(zy, t), pick3(zx, t2) * pick3(zy, t)
            d = sub3(val3(u, U, o, nx, nxy, zs, a + t2, b + t, k), val3(u, U, o, nx, nxy, zs, a + t2, b + t, k2)); d = add3(d, one(T), sub3(valV(V, zp, corner, a + t2, b + t, k), valV(V, zp, corner, a + t2, b + t, k2))); r1 += w2 * mu * d[1]; r2 += w2 * mu * d[2]; r3 += w2 * M * d[3]
        end
        zyt, zxt = pick3(zy, t), pick3(zx, t)
        for s in Int32(-1):Int32(2):I1                                                                                                                                           # K_xz, K_yz, cross terms of a cut gap
            c = T(s) * T(0.25); e = c * w6
            A = val3(u, U, o, nx, nxy, zyt, a + s, b + t, k); B = val3(u, U, o, nx, nxy, zyt, a + s, b + t, k2); dz = sg * (w * B[3] - wb * A[3]); sm = sg * (w * B[3] + wb * A[3]); r1 -= c * (lam * dz + mu * sm) + e * sg * (f * (B[3] - A[3]) + x * (B[3] + A[3]))
            dz = sg * (w * B[1] - wb * A[1]); sm = sg * (w * B[1] + wb * A[1]); r3 -= c * (mu * dz + lam * sm) + e * sg * (x * (B[1] - A[1]) + f * (B[1] + A[1]))
            A = val3(u, U, o, nx, nxy, zxt, a + t, b + s, k); B = val3(u, U, o, nx, nxy, zxt, a + t, b + s, k2); dz = sg * (w * B[3] - wb * A[3]); sm = sg * (w * B[3] + wb * A[3]); r2 -= c * (lam * dz + mu * sm) + e * sg * (f * (B[3] - A[3]) + x * (B[3] + A[3]))
            dz = sg * (w * B[2] - wb * A[2]); sm = sg * (w * B[2] + wb * A[2]); r3 -= c * (mu * dz + lam * sm) + e * sg * (x * (B[2] - A[2]) + f * (B[2] + A[2]))
            if t != I0                                                                                                                                                           # K_xy
                q = o + I3 * (a + s + (b + t) * nx + k * nxy); q2 = o + I3 * (a + s + (b + t) * nx + k2 * nxy); e = -T(s * t) * T(0.25) * (lam + mu)
                @inbounds r1 += e * (T(5 / 12) * u[q+Int32(2)] + T(1 / 12) * u[q2+Int32(2)]); @inbounds r2 += e * (T(5 / 12) * u[q+I1] + T(1 / 12) * u[q2+I1])
            end
        end
    end
    (r1, r2, r3)
end
"rest of the cut gaps lumped on plane k: (a, n, l, b)"
@inline function pmlRest(u::AbstractArray{T}, fx, fy, A::T, N::T, L::T, B::T, o::Int32, nx::Int32, nxy::Int32, a::Int32, b::Int32, k::Int32) where {T}
    r1 = r2 = r3 = zero(T); I0, I1, I3 = Int32(0), Int32(1), Int32(3)
    for t in Int32(-1):I1
        w = t == I0 ? T(2 / 3) : T(1 / 6); g = edgeDiff(u, fx, o, nx, nxy, I3, I1, I0, a, b + t, k); h = edgeDiff(u, fy, o, nx, nxy, I3 * nx, I0, I1, a + t, b, k)
        r1 += w * (A * g[1] + N * h[1]); r2 += w * (N * g[2] + A * h[2]); r3 += w * L * (g[3] + h[3])
        t == I0 && continue
        for s in Int32(-1):Int32(2):I1; q = o + I3 * (a + s + (b + t) * nx + k * nxy); e = -T(s * t) * T(0.25) * (B + N); @inbounds r1 += e * u[q+Int32(2)]; @inbounds r2 += e * u[q+I1]; end
    end
    (r1, r2, r3)
end
"stiffness rows (times s_x s_y) at (a, b, k) of the slab arrays, u at offset o + 3a + 3b nx + 3k nxy. C = (lam, mu, f, x) of the gap above plane k; R = (a, n, l, b) of the cut gaps lumped on a plane; zx, zy at the nodes -1, 0, 1"
@inline function pmlRow(u::AbstractArray{T}, U, V, fx, fy, C, R, o::Int32, nx::Int32, nxy::Int32, r::Int32, a::Int32, b::Int32, ca::Int32, cb::Int32, k::Int32, nz::Int32, zx::NTuple{3,T}, zy::NTuple{3,T}, corner::Bool, own::Bool, cut::Bool) where {T}
    s = (zero(T), zero(T), zero(T)); I1 = Int32(1)
    @inbounds begin
        if k > I1; g = k - I1; s = add3(s, one(T), pmlGap(u, U, V, fx, fy, C[1, ca, cb, g], C[2, ca, cb, g], cut ? C[3, ca, cb, g] : zero(T), cut ? C[4, ca, cb, g] : zero(T), o, nx, nxy, a, b, k, k - I1, -one(T), zx, zy, corner, own)); end
        if k < nz; s = add3(s, one(T), pmlGap(u, U, V, fx, fy, C[1, ca, cb, k], C[2, ca, cb, k], cut ? C[3, ca, cb, k] : zero(T), cut ? C[4, ca, cb, k] : zero(T), o, nx, nxy, a, b, k, k + I1, one(T), zx, zy, corner, own)); end
        if r > Int32(0); s = add3(s, one(T), pmlRest(u, fx, fy, R[1, ca, cb, r], R[2, ca, cb, r], R[3, ca, cb, r], R[4, ca, cb, r], o, nx, nxy, a, b, k)); end
    end
    s
end
@kernel function k_pmlForce!(y, @Const(u), @Const(U), @Const(V), @Const(fx), @Const(fy), @Const(C), @Const(R), @Const(ks), @Const(ri), @Const(riz), i0::Int32, j0::Int32, n::NTuple{3,Int32}, L::NTuple{2,Int32}, Z, nx::Int32, nxy::Int32, corner::Bool, cut::Bool)
    x, w, k = @index(Global, NTuple); I1 = Int32(1); a = Int32(x) + I1; b = Int32(w) + I1; i = a + i0; j = b + j0; p = i + j * nx + Int32(k) * nxy; q = Int32(3) * p
    @inbounds begin
        zx = (zetaP(i - I1, n[1], L[1], Z[1]), zetaP(i, n[1], L[1], Z[1]), zetaP(i + I1, n[1], L[1], Z[1])); zy = (zetaP(j - I1, n[2], L[2], Z[1]), zetaP(j, n[2], L[2], Z[1]), zetaP(j + I1, n[2], L[2], Z[1])); r = ri[p+I1]
        o = pmlRow(u, U, V, fx, fy, C, R, Int32(3) * (i0 + j0 * nx), nx, nxy, max(ks[k], Int32(0)), a, b, Int32(x), Int32(w), Int32(k), n[3], zx, zy, corner, ks[k] >= Int32(0), cut)
        y[q+I1] = -r * o[1]; y[q+Int32(2)] = -r * o[2]; y[q+Int32(3)] = -riz[p+I1] * o[3]
    end
end
"""rest of s_x s_y p^2 u (S p u and P u are in edgeFactors), added to the new level AFTER the second OPT3 step. Inside y it went through the approximate inverse 2 - D^-1 A of the mass, which belongs to the stiffness only: the terms P u and -2 al P U, which
must balance, then had different factors for short waves, and three components grew in the corners (4e-3 per step, corner3c.jl)."""
@kernel function k_pmlRest!(um, @Const(u), @Const(U), @Const(V), i0::Int32, j0::Int32, n::NTuple{3,Int32}, L::NTuple{2,Int32}, Z, nx::Int32, nxy::Int32, corner::Bool)
    x, w, k = @index(Global, NTuple); T = eltype(um); a = Int32(x) + Int32(1); b = Int32(w) + Int32(1); i = a + i0; j = b + j0; q = Int32(3) * (i + j * nx + Int32(k) * nxy); zx, zy = zetaP(i, n[1], L[1], Z[1]), zetaP(j, n[2], L[2], Z[1])
    al = Z[2]; S, P = zx + zy, zx * zy; g = one(T) / (one(T) + T(0.5) * (one(T) + Z[3]) * S); m0, m1, m2 = al * S, al * (T(2) * P - al * S), al * al * P
    @inbounds for c in Int32(1):Int32(3); v = corner ? V[c, a, b, k] : zero(T); um[q+c] += g * (m0 * u[q+c] + m1 * U[c, a, b, k] - m2 * v); end
end
"slabs of the layers: rows (i range, j range); two along x with the corners, two along y. The arrays have one more node on each side."
function pmlSlabs(backend, T, n, L, C, rest, special; Cq=nothing, restq=rest)      # Cq, restq: anelastic moduli (atten.jl), same layout
    n1, n2 = n[1], n[2]; Lx, Ly = L; rows = Tuple{UnitRange{Int},UnitRange{Int},Bool}[]; Ex, Ey = Lx > 0 ? Lx + 1 : 0, Ly > 0 ? Ly + 1 : 0      # one row more: the first undamped row sees the weights of its neighbours
    Lx > 0 && append!(rows, [(1:Ex, 1:n2, Ly > 0), (n1-Ex+1:n1, 1:n2, Ly > 0)]); Ly > 0 && append!(rows, [(Ex+1:n1-Ex, 1:Ey, false), (Ex+1:n1-Ex, n2-Ey+1:n2, false)])
    dev(v) = (a = KA.allocate(backend, eltype(v), size(v)); copyto!(a, v); a); cut = !isempty(rest); sp = sort(collect(keys(rest))); ks = fill(Int32(-1), n[3]); ks[special] .= 0; for (s, k) in enumerate(sp); ks[k] = s; end
    map(rows) do (I, J, corner)
        sz = (3, length(I) + 2, length(J) + 2, n[3]); z() = KA.zeros(backend, T, sz...); zc() = corner ? z() : KA.zeros(backend, T, 3, 1, 1, 1)
        (; I, J, corner, cut, U=z(), V=zc(), fx=z(), fy=z(), C=dev(T[C(v, i, j, k) for v in 1:(cut ? 4 : 2), i in I, j in J, k in 1:max(1, n[3] - 1)]), R=dev(isempty(sp) ? zeros(T, 4, 1, 1, 1) : T[rest[k](v, i, j) for v in 1:4, i in I, j in J, k in sp]), Cq=Cq === nothing ? nothing : dev(T[Cq(v, i, j, k) for v in 1:(cut ? 4 : 2), i in I, j in J, k in 1:max(1, n[3] - 1)]), Rq=Cq === nothing ? nothing : dev(isempty(sp) ? zeros(T, 4, 1, 1, 1) : T[restq[k](v, i, j) for v in 1:4, i in I, j in J, k in sp]), ks=dev(ks), i0=Int32(first(I) - 2), j0=Int32(first(J) - 2))
    end
end
pmlBytes(sl) = isempty(sl) ? 0 : sum(sizeof(s.U) + sizeof(s.V) + sizeof(s.fx) + sizeof(s.fy) + sizeof(s.C) + sizeof(s.R) + (s.Cq === nothing ? 0 : sizeof(s.Cq) + sizeof(s.Rq)) for s in sl)
