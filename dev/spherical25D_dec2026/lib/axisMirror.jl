# dev/spherical25D_dec2026/lib/axisMirror.jl -- the axis as a mirror (idea of N. Fuji, 21 Dec 2026). NOT RUN YET.
#
# Near the axis the unknowns are the smooth EVEN fields a, b, c of the regular expansion (U_φ ∝ −sin mφ):
#     U_s = s^p a + s^q b,  U_φ = −s^p a + s^q b,  U_z = s^m c,  χ = s^m d,     p = |m−1|, q = m+1
# (U_+ = s^p a, U_- = s^q b), and so are the test functions. The strains are then polynomials in s times a, b, c and their
# derivatives: no 1/s is left. The axis is an interior line of the extended plane, the weight is |s| (even), and the rows of
# s = ½, 3/2 are ordinary OPT rows of the equation in (a, b, c), with the recipe's own Taylor inversions.
# Every power of s and |s| is put in the MOMENTS (exact, the axis cell being integrated in two halves); the recipe
# interpolates the smooth moduli only: for m = 2 the products reach |s| s⁶, which five nodes cannot interpolate.
#
# Slots of one field f: (∂s f, ∂z f, f). Weak form Σ_{αβ} ∫ |s| s^n K^(n)_αβ α(w) β(u); one call of the cut-row engine per n.

using Symbolics

"generic symmetric second-order entry with nf fields: K_αβ (upper triangle of the 3nf slots), diagonal inertia J_f"
function mirrorEntry(nf::Integer)
    ns = 3nf; K = Matrix{Any}(undef, ns, ns); vars = Any[]
    J = [only(@variables $(Symbol("Jm", f))(x, y)) for f in 1:nf]; append!(vars, J)
    for β in 1:ns, α in 1:β
        v = only(@variables $(Symbol("Km", α, "x", β))(x, y)); K[α, β] = v; K[β, α] = v; push!(vars, v)
    end
    U = Tuple(only(@variables $(Symbol("um", f))(x, y)) for f in 1:nf); F = Tuple(only(@variables $(Symbol("fm", f))(x, y)) for f in 1:nf)
    ∂s, ∂z = ∇₂[1], ∇₂[2]
    slot = Any[]; for u in U; push!(slot, ∂s(u), ∂z(u), u); end
    flux(α) = sum(K[α, β] * slot[β] for β in 1:ns)
    exprs = Tuple(J[f] * U[f] - (∂s(flux(3f - 2)) + ∂z(flux(3f - 1))) + flux(3f) for f in 1:nf)
    coordinates = (x, y); ∂, ∂² = usefulPartials(coordinates)
    nf == 1 && return exprs[1], U[1], Tuple(vars), F[1], F[1], F[1], coordinates, ∂, ∂²
    return exprs, U, Tuple(vars), F, F, F, coordinates, ∂, ∂²
end
for nf in (1, 3)
    name = Symbol("eq_2p5DaxisMirror_nf$(nf)")
    @eval flexOPT.famousEquation(::Val{$(QuoteNode(name))}) = mirrorEntry($nf)
end
"position of K_αβ (α ≤ β) in the material list: after the nf inertia fields"
_mirrorSlot(nf, α, β) = ((α, β) = minmax(α, β); nf + (β * (β - 1)) ÷ 2 + α)

"strain coefficients of the solid: (I, slot, coefficient, power of s); I: 1 ss, 2 zz, 3 φφ, 4 sz, 5 sφ, 6 φz"
function _mirrorStrain(m)
    p, q = abs(m - 1), m + 1
    B = [(1, 1, 1, p), (1, 3, p, p - 1), (3, 3, 1 - m, p - 1), (4, 2, 1, p), (5, 1, -1, p), (5, 3, -(p + m - 1), p - 1), (6, 2, -1, p),
         (1, 4, 1, q), (1, 6, q, q - 1), (3, 6, 1 + m, q - 1), (4, 5, 1, q), (5, 4, 1, q), (6, 5, 1, q),
         (2, 8, 1, m), (4, 7, 1, m), (4, 9, m, m - 1), (6, 9, -m, m - 1)]
    B = filter(b -> b[3] != 0, B); all(b -> b[4] >= 0, B) || error("1/s left for m = $m")
    return B
end

"∫ |s| s^n t₁^a t₂^b over {φ ≤ 0} of a cell (t = 2y − 1, both sides of the axis), or over Γ_h with n_d (d = 1, 2)"
function _mirrorMoments(φ, c, sC, zC, n, pmax; d = 0, tri, g01)
    M = zeros(pmax + 1, pmax + 1); sc, zc = sC[c[1]] + 0.5, zC[c[2]] + 0.5
    function add(s, z, w)
        v = w * abs(s) * s^n; t1 = 2 * (s - sc); t2 = 2 * (z - zc)
        for b in 0:pmax, a in 0:pmax; M[a+1, b+1] += v * t1^a * t2^b; end
    end
    if d == 0
        for (s, z, w) in _cellQuad(φ, c, sC, zC, tri; both = true); add(s, z, w); end
    else
        for (s, z, w, ns, nz) in _cellGammaQuad(φ, c, sC, zC, g01; both = true); add(s, z, w * (d == 1 ? ns : nz)); end
    end
    return M
end

"thread-safe moment lookup of one power n (whole cells are shared along z)"
function _mirrorLookup(φ, sC, zC, n, pmax; d = 0)
    n1, n2 = size(φ); tri = _triGauss(14); g01 = gaussLegendre01(16); cache = Dict{Tuple{Int,Int},Matrix{Float64}}(); lk = ReentrantLock()
    return function (c)
        i, k = Tuple(c); (1 <= i < n1 && 1 <= k < n2) || return zeros(pmax + 1, pmax + 1)
        whole = φ[i, k] <= 0 && φ[i+1, k] <= 0 && φ[i, k+1] <= 0 && φ[i+1, k+1] <= 0
        d > 0 && whole && return zeros(pmax + 1, pmax + 1)
        lock(lk) do
            get!(() -> _mirrorMoments(φ, (i, k), sC, zC, n, pmax; d = d, tri = tri, g01 = g01), cache, whole ? (i, 0) : (i, k))
        end
    end
end

"rows of nf even fields from the material lists per power: models[n] = Vector of nodal arrays (inertia, K_αβ)"
function _mirrorRows(nf, models::Dict{Int}, φ, sC, zC, nodes; pts = 5)
    sch = flexOPT.CutCellScheme(freqParams25D("2p5DaxisMirror_nf$(nf)"; pts = pts)); Np = length(φ)
    prep = (timePointsUsedForOneStep = 1, NpointsSpace = Np, NField = nf, NForceField = nf, spaceShape = size(φ))
    Ri, Rj, Rv = Int[], Int[], Float64[]
    for (n, mod) in models
        rows = flexOPT._cutCellRowsWithMoments(sch, _mirrorLookup(φ, sC, zC, n, sch.maxDegree), nodes, mod, prep).A
        for (r, es) in rows, (c, v) in es
            push!(Ri, (r - 1) ÷ nf + 1 + mod1(r, nf) * Np - Np); push!(Rj, c); push!(Rv, v)
        end
    end
    return sparse(Ri, Rj, Rv, nf * Np, nf * Np)
end

"test nodes s = ½, 3/2 whose support meets the material (φ ≤ 0)"
function _mirrorNodes(φ, sC)
    iR = findfirst(==(0.5), sC); n2 = size(φ, 2)
    return [CartesianIndex(i, k) for i in iR:iR+1 for k in 4:n2-3 if any(φ[i-1:i+1, k-1:k+1] .<= 0)]
end

"nodal change of unknowns (U_s, U_φ, U_z) → (a, b, c), field-blocked; signed s, so that mirror nodes follow the parities"
function _mirrorT(m, shape, sC)
    Np = prod(shape); s = [sC[I[1]] for I in vec(CartesianIndices(shape))]; p, q = abs(m - 1), m + 1; D(e) = spdiagm(0 => Float64.(s) .^ (-e)); Z = spzeros(Np, Np)
    return [0.5D(p) -0.5D(p) Z; 0.5D(q) 0.5D(q) Z; Z Z D(m)], D(m)
end

"mirror rows of the solid, field-blocked in (U_s, U_φ, U_z): (K, M). C: nodal moduli without s (:C43 for C34); ρ nodal"
function mirrorSolidRows(m, φ, sC, zC, C, ρ; pts = 5, stiffness = true, mass = true)
    key(I, K) = ((I, K) = minmax(I, K); (I, K) == (3, 4) ? :C43 : Symbol("C", I, K))
    nodes = _mirrorNodes(φ, sC); T, _ = _mirrorT(m, size(φ), sC); nv = 3 + 45; zer = zeros(size(φ)); Np = length(φ)
    fresh() = Any[zer for _ in 1:nv]; K = spzeros(3Np, 3Np); M = spzeros(3Np, 3Np)
    if stiffness
        mods = Dict{Int,Vector{Any}}(); B = _mirrorStrain(m)
        for (I, α, ca, ea) in B, (J, β, cb, eb) in B
            α <= β && haskey(C, key(I, J)) || continue                      # the pairs (I ≤ 4, J ≥ 5) vanish by the mirror plane
            l = _mirrorSlot(3, α, β); v = get!(fresh, mods, ea + eb); v[l] = v[l] .+ (ca * cb) .* C[key(I, J)]
        end
        K = T' * _mirrorRows(3, mods, φ, sC, zC, nodes; pts = pts) * T
    end
    if mass
        mods = Dict{Int,Vector{Any}}()
        for (f, e, c) in ((1, 2abs(m - 1), 2.0), (2, 2m + 2, 2.0), (3, 2m, 1.0)); get!(fresh, mods, e)[f] = c .* ρ; end
        M = T' * _mirrorRows(3, mods, φ, sC, zC, nodes; pts = pts) * T
    end
    return K, M
end

"mirror rows of the fluid potential: (K, M); iρ, iκ nodal 1/ρ, 1/κ"
function mirrorFluidRows(m, φ, sC, zC, iρ, iκ; pts = 5)
    nodes = _mirrorNodes(φ, sC); _, Tz = _mirrorT(m, size(φ), sC); zer = zeros(size(φ)); fresh() = Any[zer for _ in 1:7]
    mods = Dict{Int,Vector{Any}}(); l(α, β) = _mirrorSlot(1, α, β)
    v = get!(fresh, mods, 2m); v[l(1, 1)] = iρ; v[l(2, 2)] = iρ                                   # |∇(s^m d)|² + m² χ²/s²
    m > 0 && (get!(fresh, mods, 2m - 1)[l(1, 3)] = m .* iρ; get!(fresh, mods, 2m - 2)[l(3, 3)] = 2m^2 .* iρ)
    mm = Dict{Int,Vector{Any}}(2m => fresh()); mm[2m][1] = iκ
    return Tz' * _mirrorRows(1, mods, φ, sC, zC, nodes; pts = pts) * Tz, Tz' * _mirrorRows(1, mm, φ, sC, zC, nodes; pts = pts) * Tz
end

"mirror coupling rows: solid ∮ |s| W χ n_s (3Np × Np) and fluid ∮ |s| W u·n_s (Np × 3Np); φ = fluid level set, n_s = −n(φ)"
function mirrorCouplingRows(m, φ, sC, zC; pts = 5)
    nodes = _mirrorNodes(φ, sC); T, Tz = _mirrorT(m, size(φ), sC); Np = length(φ); p, q = abs(m - 1), m + 1
    bV = boundaryScheme(freqParams25D("2p5DaxisMirror_nf1"; pts = pts), :value)
    prep = (timePointsUsedForOneStep = 1, NpointsSpace = Np, NField = 1, NForceField = 1, spaceShape = size(φ))
    models = Any[ones(size(φ)), (zeros(size(φ)) for _ in 1:6)...]                     # the zero-order term J d alone
    V(n, d) = -rowsToSparse(boundaryRows(bV, _mirrorLookup(φ, sC, zC, n, bV.maxDegree; d = d), nodes, models, prep), Np)
    Va, Vb, Vc = V(p + m, 1), V(q + m, 1), V(2m, 2)
    return T' * vcat(Va, Vb, Vc) * Tz, Tz' * hcat(Va, Vb, Vc) * T
end

"""
    momentRHS25DMirror(sys, M, rs)

M:∇w(0, z_s) in the even fields, at the centre of the mirrored stencil (columns ±½, ±3/2, ±5/2; 6 nodes in z), exact limits:
m = 0: Mzz ∂z c + (Mxx + Myy)(a + b);  m = 1: 2 Mxz (∂z a + c);  m = 2: 2 (Mxx − Myy) a   (× 1/2π). No s-derivative is left.
"""
function momentRHS25DMirror(sys, M, rs)
    Mxx, Myy, Mzz, Mxz, _, _ = M; m = sys.m; p, q = abs(m - 1), m + 1; Np = sys.Np; LI = LinearIndices(sys.shape)
    zc = rs / sys.dx; k0 = searchsortedlast(sys.zC, zc); i0 = findfirst(==(0.5), sys.sC); s = sys.sC[i0:i0+2]
    e = [s[j]^(2r) for r in 0:2, j in 1:3] \ [1.0, 0.0, 0.0]                               # even interpolation to s = 0
    V = inv([Float64(t)^r for t in -2:3, r in 0:5]); t = zc - sys.zC[k0]
    H = [sum(V[r+1, k] * t^r for r in 0:5) for k in 1:6]; dH = [sum(V[r+1, k] * r * t^(r - 1) for r in 1:5) for k in 1:6]
    r = zeros(3Np)
    for j in 1:3, k in 1:6
        l = LI[i0+j-1, k0-3+k]; ia, ib, ic = 0.5 * s[j]^(-p), 0.5 * s[j]^(-q), s[j]^(-m)     # a = ia (U_s − U_φ), b = ib (U_s + U_φ)
        va, vb, vc = m == 0 ? ((Mxx + Myy) * H[k], (Mxx + Myy) * H[k], Mzz * dH[k]) :
                     m == 1 ? (2Mxz * dH[k], 0.0, 2Mxz * H[k]) : (2 * (Mxx - Myy) * H[k], 0.0, 0.0)
        r[l] += e[j] * (ia * va + ib * vb); r[l+Np] += e[j] * (ib * vb - ia * va); r[l+2Np] += e[j] * ic * vc
    end
    return vcat(sys.EE' * (r ./ (2π * sys.ρ0 * sys.v0^2 * sys.dx^3)), zeros(sys.Nf))
end
