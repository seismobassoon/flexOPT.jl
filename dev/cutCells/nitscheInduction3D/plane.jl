# Nitsche-OPT for an interface φ(x, z) = 0, plane or curved, that does not vary along y: schemes, one-side operators, extension and assembly (2-D or 3-D fields).
include("nitscheInduction.jl"); using ForwardDiff

"Gauss-Legendre on [0, 1]; moments ∫ s₁^a s₂^b (1, n_x, n_z) dΓ of the interface in one cell, n out of φ ≤ 0 (from boundaryMoments.jl, N. Fuji Dec 2026)."
gl(n) = (E = eigen(SymTridiagonal(zeros(n), [k/sqrt(4k^2-1) for k in 1:n-1])); ((E.values .+ 1) ./ 2, E.vectors[1, :] .^ 2))
function interfaceMoments(φc, p)
    B = [zeros(p+1, p+1) for _ in 1:3]; yq, wq = gl(p+2)
    for verts in flexOPT.kuhnSimplices(2)
        V = [SVector{2,Float64}(Float64.(v)) for v in verts]; f = [Float64(φc[CartesianIndex(v .+ 1)]) for v in verts]
        ins = [i for i in 1:3 if f[i] <= 0]; out = [i for i in 1:3 if f[i] > 0]; (isempty(ins) || isempty(out)) && continue
        cr(i, j) = V[i] + f[i]/(f[i]-f[j])*(V[j]-V[i])
        P, Q = length(ins) == 1 ? (cr(ins[1], out[1]), cr(ins[1], out[2])) : (cr(out[1], ins[1]), cr(out[1], ins[2]))
        L = norm(Q-P); L < 1e-15 && continue; g = [(V[2]-V[1])'; (V[3]-V[1])'] \ [f[2]-f[1], f[3]-f[1]]; nn = (1.0, g[1]/norm(g), g[2]/norm(g))
        for (t, w) in zip(yq, wq); y = P + t*(Q-P); for a in 0:p, b in 0:p; v = w*L*(2y[1]-1)^a*(2y[2]-1)^b; for q in 1:3; B[q][a+1, b+1] += v*nn[q]; end; end; end
    end
    B
end
"Interface: `φ(x, z)`, close to the signed distance, positive on the upper side (sea)."
planeInterface(nv, d0) = (x, z) -> nv[1]*x + nv[3]*z - d0
foot(φ, p) = (for _ in 1:4; g = ForwardDiff.gradient(q -> φ(q[1], q[2]), [p...]); p = p .- φ(p...)/sum(abs2, g) .* (g[1], g[2]); end; p)
"Schemes of the interface terms along x and z."
function tiltedSchemes()
    eq = "3DinductionAPsiFreq"; sc = "3DnitscheScalarFreq"
    (rec=volumeRecipe(eq), scalar=volumeRecipe(sc), cut=flexOPT.CutCellScheme(optParameters(eq)), value=interfaceScheme(sc, :value),
     flux=Dict(d => interfaceScheme(eq, :flux; axis=d) for d in (1, 3)), testgrad=Dict(d => interfaceScheme(sc, :testgrad; axis=d) for d in (1, 3)))
end
"""
Operators of one side for test functions on one y plane: rows (x, z), columns (x, y, z) on 5 y planes, blocked by field.
`m`: number or array (x, z), extended across the interface. Everything is linear in m.
"""
function sideTilted(S, n, φ0, below, m)
    n5 = (n[1], 5, n[2]); Np = prod(n5); LI = LinearIndices(n5); φ = below ? (p -> φ0(p[1], p[3])) : (p -> -φ0(p[1], p[3]))
    axes3 = ntuple(d -> collect(0.0:n5[d]-1), 3); ν = ones(n5); z0 = zeros(n5); mm = m isa Number ? fill(Float64(m), n5) : [m[i, k] for i in 1:n[1], j in 1:5, k in 1:n[2]]
    pK = prepared(S.rec, [ν, z0]); pM = prepared(S.rec, [z0, mm]); pS = prepared(S.scalar, [ν, z0])
    geom = flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(φ, axes3); maxDegree=S.cut.maxDegree)
    corner(i, k) = [φ((i-1.0+a, 0.0, k-1.0+b)) for a in -1:1 for b in -1:1]; inside(i, k) = 1 < i < n[1] && 1 < k < n[2]
    near = [CartesianIndex(i, 3, k) for i in 1:n[1], k in 1:n[2] if inside(i, k) && minimum(corner(i, k)) <= 0 < maximum(corner(i, k))]
    far = [inside(i, k) && maximum(corner(i, k)) <= 0 for i in 1:n[1], k in 1:n[2]][:]
    cell = Dict{Tuple{Int,Int},Any}(); lk = ReentrantLock(); mom1(k) = isodd(k) ? 0.0 : 1/(k+1)
    bm(p, q) = c -> lock(lk) do                          # q = 1: plain, 2: times n_x, 3: times n_z
        get!(cell, (c[1], c[3])) do
            B = interfaceMoments([φ0(c[1]-1.0+a, c[3]-1.0+b) for a in 0:1, b in 0:1], p); [B[q][i, k]*mom1(j) for i in 1:p+1, j in 0:p, k in 1:p+1]
        end
    end
    mid = [LI[i, 3, k] for i in 1:n[1], k in 1:n[2]][:]; rows(NF) = vcat([mid .+ (f-1)*Np for f in 1:NF]...); F = Diagonal(repeat(Float64.(far), 4))
    br(s, p, mod, NF, q=1) = (empty!(cell); toSparse(flexOPT._cutCellRowsWithMoments(s, bm(s.maxDegree, q), near, mod, p).A, Np, NF)[rows(NF), :])
    keep3 = Diagonal(repeat(Float64.([1 < q[1] < n5[1] && 1 < q[3] < n5[3] && q[2] == 3 for q in CartesianIndices(n5)][:]), 4))
    cr(p, mod) = flexOPT.cutCellRows(S.cut, geom, near, mod, p; side=:minus)
    vol(p, r) = F*(keep3*byField(p.A_unknown, Np, 4))[rows(4), :] + toSparse(r.A, Np, 4)[rows(4), :]
    mg(A) = (t = findnz(A); matchGradient(sparse(rows(4)[t[1]], t[2], t[3], 4Np, 4Np), n5)[rows(4), :])
    fx(p, mod) = br(S.flux[1], p, mod, 4, 2) + br(S.flux[3], p, mod, 4, 3); tg(mod) = br(S.testgrad[1], pS, mod, 1, 2) + br(S.testgrad[3], pS, mod, 1, 3)
    rK = cr(pK, [ν, z0]); rM = cr(pM, [z0, mm])
    (; K=vol(pK, rK), M=mg(vol(pM, rM)), R=F*byField(pK.R_force, Np, 4)[rows(4), :] + toSparse(rK.R, Np, 4)[rows(4), :], Kf=fx(pK, [ν, z0]),
       Mf=mg(fx(pM, [z0, mm])), V=br(S.value, pS, [ν, z0], 1), Vx=br(S.value, pS, [mm, z0], 1, 2), Vz=br(S.value, pS, [mm, z0], 1, 3), S1=tg([ν, z0]), Sm=tg([mm, z0]))
end
"""
Extension across the interface, (all nodes × owned) for the fields [A_x A_y A_z Ψ]: local quadratic fit on the `npts` nearest owned
nodes; for Ψ, (Ψ + ∫A·dl) is extended, the integral running on the ray from the foot of the ghost node (`follow`).
"""
function extensionTilted(n, φ0, below; npts=10, follow=true, reach=3)
    X = [(i-1.0, k-1.0) for i in 1:n[1], k in 1:n[2]][:]; φ(p) = φ0(p[1], p[2]); own = [below ? φ(p) <= 0 : φ(p) > 0 for p in X]
    idx = findall(own); no = length(idx); nh = length(X); I = Int[]; J = Int[]; V = Float64[]; add(i, j, v) = (push!(I, i); push!(J, j); push!(V, v))
    for (c, p) in enumerate(idx), f in 0:3; add(p + f*nh, c + f*no, 1.0); end
    ex = [(0,0), (1,0), (0,1), (2,0), (1,1), (0,2)]
    for p in 1:nh
        (own[p] || abs(φ(X[p])) > reach*sqrt(2)) && continue
        x0 = foot(φ0, X[p]); order = sortperm(eachindex(idx); by=c -> (round(sum(abs2, X[idx[c]] .- x0), digits=9), c))
        mono(q) = [q[1]^e[1]*q[2]^e[2] for e in ex]; k = npts; near = order[1:k]; fit(c) = reduce(vcat, [mono(X[idx[j]] .- x0)' for j in c])
        while k < 24 && svdvals(fit(near) ./ sqrt.(sum(abs2, fit(near); dims=1)))[end] < 0.1; k += 1; near = order[1:k]; end   # enough rows in depth
        G = pinv(fit(near))
        r = (mono(X[p] .- x0)'*G)[:]; for (c, v) in zip(near, r), f in 0:3; add(p + f*nh, c + f*no, v); end
        follow || continue
        line(q) = [1/(sum(e)+1) for e in ex] .* mono(q)                                    # ∫₀¹ monomial(t q) dt
        W = [(q = y .- x0; (line(q)'*G)[:]) for y in vcat([X[p]], [X[idx[c]] for c in near])]; Q = [y .- x0 for y in vcat([X[p]], [X[idx[c]] for c in near])]
        for (dir, f) in ((1, 0), (2, 2)); g = -Q[1][dir] .* W[1]; for l in eachindex(near); g .+= r[l]*Q[l+1][dir] .* W[l+1]; end
            for (c, v) in zip(near, g); add(p + 3nh, c + f*no, v); end; end
    end
    sparse(I, J, V, 4nh, 4no), idx
end
"""
    nitscheTilted(S, n, φ0, m1, m2; γ, npts, follow, ref, ny)

Assembly for the interface φ0(x, z) = 0 (rock where φ0 ≤ 0) on the grid n = (nx, nz). `ny` = 0: fields that do not vary along y, unknowns
(x, z) per field. `ny` > 0: 3-D fields on ny planes, unknowns (x, z, y) per field; rows of the two first and last planes are
incomplete (impose the values there). `ref`: the two conductivities that set the weights and the penalty; with `ref` fixed
the matrices are linear in m1 and m2.
"""
function nitscheTilted(S, n, φ0, m1, m2; γ=10.0, npts=10, follow=true, ref=(sum(m1)/length(m1), sum(m2)/length(m2)), ny=0)
    L = sideTilted(S, n, φ0, true, m1); U = sideTilted(S, n, φ0, false, m2); r1, r2 = ref; w1, w2, mb = r2/(r1+r2), r1/(r1+r2), 2r1*r2/(r1+r2)
    e(i, j) = sparse([i], [j], [1.0], 4, 4); IA = e(1,1)+e(2,2)+e(3,3); IΨ = e(4,4); PA = γ .* kron(IA, L.V); PΨ = γ*mb .* kron(IΨ, L.V)
    Ss(o, w, isK) = isK ? w .* kron(IA, o.S1) : w .* (kron(IΨ, o.Sm) + kron(e(1,4), o.Vx) + kron(e(3,4), o.Vz))
    full(isK) = (P = isK ? PA : PΨ; (wa, wb) = isK ? (0.5, 0.5) : (w1, w2); fl(o) = isK ? o.Kf : o.Mf; v(o) = isK ? o.K : o.M;
        ((v(L)-wa*fl(L)-Ss(L,wa,isK)+P,  -wb*fl(U)+Ss(L,wa,isK)-P), (wa*fl(L)-Ss(U,wb,isK)-P,  v(U)+wb*fl(U)+Ss(U,wb,isK)+P)))
    nh = prod(n); m = max(ny, 1)
    function planes(A)                                   # (4nh × 4·5nh) → unknowns summed over y, or repeated on ny planes
        I, J, V = findnz(A); I2 = Int[]; J2 = Int[]; V2 = Float64[]; C5 = CartesianIndices((n[1], 5, n[2])); lin = LinearIndices(n)
        for (i, j, v) in zip(I, J, V)
            fi, p = fldmod1(i, nh); fj, q = fldmod1(j, 5nh); c = C5[q]; h = lin[c[1], c[3]]; dy = c[2] - 3
            for y in 1:m
                yj = ny == 0 ? 1 : y + dy; 1 <= yj <= m || continue
                push!(I2, p + (y-1)*nh + (fi-1)*nh*m); push!(J2, h + (yj-1)*nh + (fj-1)*nh*m); push!(V2, v)
            end
        end
        sparse(I2, J2, V2, 4nh*m, 4nh*m)
    end
    overY(E, no) = begin                                 # extension of one plane → the same on every plane
        I, J, V = findnz(E); f(i, k) = fldmod1(i, k)
        reduce(+, [sparse([(a = f(i, nh); a[2] + (y-1)*nh + (a[1]-1)*nh*m) for i in I], [(a = f(j, no); a[2] + (y-1)*no + (a[1]-1)*no*m) for j in J], V, 4nh*m, 4no*m) for y in 1:m])
    end
    ext(below, fol) = (X = extensionTilted(n, φ0, below; npts, follow=fol); (overY(X[1], length(X[2])), X[2]))
    (E1, i1), (E2, i2) = ext(true, follow), ext(false, follow); E = blockdiag(E1, E2); T = blockdiag(ext(true, false)[1], ext(false, false)[1])
    B(isK) = (f = full(isK); [planes(f[1][1]) planes(f[1][2]); planes(f[2][1]) planes(f[2][2])])
    (; K=T'*B(true)*E, M=T'*B(false)*E, R=T'*blockdiag(planes(L.R), planes(U.R)), i1, i2)
end
