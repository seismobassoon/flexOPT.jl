# Tilted interface (plane through the grid, tilt θ in x-z, nothing varies along y): Nitsche-OPT against σ sampled at
# the nodes, for an exact 2-D solution of the A-Ψ system (A and Ψ of 3DinductionAPsiFreq, all four fields).
#   julia tilted.jl <θ in degrees> <"9 17"> <offset of the plane> <m_sea |A|> <σ ratio> <γ>
include("nitscheInduction.jl"); using ForwardDiff
const FD = ForwardDiff
arg(i, d) = length(ARGS) >= i ? ARGS[i] : d
θ = deg2rad(parse(Float64, arg(1, "15"))); Ns = parse.(Int, split(arg(2, "9 17"))); shift = parse(Float64, arg(3, "0.37"))
big = parse(Float64, arg(4, "64")); C = parse(Float64, arg(5, "320")); γ = parse(Float64, arg(6, "10")); PIN = 4

"Gauss-Legendre on [0, 1]; moments ∫ s₁^a s₂^b dΓ of the plane in one cell (from boundaryMoments.jl, N. Fuji Dec 2026)."
gl(n) = (E = eigen(SymTridiagonal(zeros(n), [k/sqrt(4k^2-1) for k in 1:n-1])); ((E.values .+ 1) ./ 2, E.vectors[1, :] .^ 2))
function planeMoments(φc, p)
    B = zeros(p+1, p+1); yq, wq = gl(p+2)
    for verts in flexOPT.kuhnSimplices(2)
        V = [SVector{2,Float64}(Float64.(v)) for v in verts]; f = [Float64(φc[CartesianIndex(v .+ 1)]) for v in verts]
        ins = [i for i in 1:3 if f[i] <= 0]; out = [i for i in 1:3 if f[i] > 0]; (isempty(ins) || isempty(out)) && continue
        cr(i, j) = V[i] + f[i]/(f[i]-f[j])*(V[j]-V[i])
        P, Q = length(ins) == 1 ? (cr(ins[1], out[1]), cr(ins[1], out[2])) : (cr(out[1], ins[1]), cr(out[1], ins[2]))
        L = norm(Q-P); L < 1e-15 && continue
        for (t, w) in zip(yq, wq); y = P + t*(Q-P); for a in 0:p, b in 0:p; B[a+1, b+1] += w*L*(2y[1]-1)^a*(2y[2]-1)^b; end; end
    end
    B
end
"Schemes of the interface terms along x and z."
function tiltedSchemes()
    eq = "3DinductionAPsiFreq"; sc = "3DnitscheScalarFreq"
    (rec=volumeRecipe(eq), scalar=volumeRecipe(sc), cut=flexOPT.CutCellScheme(optParameters(eq)), value=interfaceScheme(sc, :value),
     flux=Dict(d => interfaceScheme(eq, :flux; axis=d) for d in (1, 3)), testgrad=Dict(d => interfaceScheme(sc, :testgrad; axis=d) for d in (1, 3)))
end
"Operators of one side on the middle y plane, summed over y: rows and columns (x, z) blocked by field."
function sideTilted(S, n, nv, d0, below, m)
    Np = prod(n); LI = LinearIndices(n); φ0(x, z) = nv[1]*x + nv[3]*z - d0; φ = below ? (p -> φ0(p[1], p[3])) : (p -> -φ0(p[1], p[3]))
    axes3 = ntuple(d -> collect(0.0:n[d]-1), 3); ν = ones(n); z0 = zeros(n); mm = fill(m, n)
    pK = prepared(S.rec, [ν, z0]); pM = prepared(S.rec, [z0, mm]); pS = prepared(S.scalar, [ν, z0])
    geom = flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(φ, axes3); maxDegree=S.cut.maxDegree)
    corner(i, k) = [φ((i-1.0+a, 0.0, k-1.0+b)) for a in (-1, 1) for b in (-1, 1)]; inside(i, k) = 1 < i < n[1] && 1 < k < n[3]
    near = [CartesianIndex(i, 3, k) for i in 1:n[1], k in 1:n[3] if inside(i, k) && minimum(corner(i, k)) <= 0 < maximum(corner(i, k))]
    far = [inside(i, k) && maximum(corner(i, k)) <= 0 for i in 1:n[1], k in 1:n[3]][:]
    cell = Dict{Tuple{Int,Int},Any}(); lk = ReentrantLock(); mom1(k) = isodd(k) ? 0.0 : 1/(k+1)
    bm(p) = c -> lock(lk) do
        get!(cell, (c[1], c[3])) do
            φc = [φ0(c[1]-1.0+a, c[3]-1.0+b) for a in 0:1, b in 0:1]; B = planeMoments(φc, p)
            [B[i, k]*mom1(j) for i in 1:p+1, j in 0:p, k in 1:p+1]
        end
    end
    mid = [LI[i, 3, k] for i in 1:n[1], k in 1:n[3]][:]; nh = length(mid)                     # rows y = 3 ; columns summed over y
    lin = LinearIndices((n[1], n[3])); Y = sparse([lin[i, k] for i in 1:n[1], j in 1:n[2], k in 1:n[3]][:], 1:Np, 1.0, nh, Np)
    flat(A, NF) = A[vcat([mid .+ (f-1)*Np for f in 1:NF]...), :]*kron(sparse(1.0I, NF, NF), Y'); F(NF) = Diagonal(repeat(Float64.(far), NF))
    cr(p, mod) = flexOPT.cutCellRows(S.cut, geom, near, mod, p; side=:minus)
    br(s, p, mod, NF) = (empty!(cell); toSparse(flexOPT._cutCellRowsWithMoments(s, bm(s.maxDegree), near, mod, p).A, Np, NF))
    rK = cr(pK, [ν, z0]); rM = cr(pM, [z0, mm]); mg(A) = matchGradient(A, n)
    keep3 = Diagonal(repeat(Float64.([1 < q[1] < n[1] && 1 < q[3] < n[3] && q[2] == 3 for q in CartesianIndices(n)][:]), 4))
    vol(p, r, g) = F(4)*flat(g(keep3*byField(p.A_unknown, Np, 4)), 4) + flat(g(toSparse(r.A, Np, 4)), 4)
    fx(p, mod, g) = sum(nv[d] .* flat(g(br(S.flux[d], p, mod, 4)), 4) for d in (1, 3))
    tg(mod) = sum(nv[d] .* flat(br(S.testgrad[d], pS, mod, 1), 1) for d in (1, 3)); V = flat(br(S.value, pS, [ν, z0], 1), 1)
    (; K=vol(pK, rK, identity), M=vol(pM, rM, mg), R=F(4)*flat(byField(pK.R_force, Np, 4), 4) + flat(toSparse(rK.R, Np, 4), 4),
       Kf=fx(pK, [ν, z0], identity), Mf=fx(pM, [z0, mm], mg), V, S1=tg([ν, z0]))
end
"""
Extension across a plane, (all nodes × owned) for the fields [A_x A_y A_z Ψ]: local quadratic fit on the `npts` nearest owned
nodes; for Ψ, (Ψ + ∫A·dl) is extended, the integral running on the ray from the foot of the ghost node (`follow`).
"""
function extensionTilted(n, nv, d0, below; npts=10, follow=true, reach=3)
    X = [(i-1.0, k-1.0) for i in 1:n[1], k in 1:n[3]][:]; φ(p) = nv[1]*p[1] + nv[3]*p[2] - d0; own = [below ? φ(p) <= 0 : φ(p) > 0 for p in X]
    idx = findall(own); no = length(idx); nh = length(X); I = Int[]; J = Int[]; V = Float64[]; add(i, j, v) = (push!(I, i); push!(J, j); push!(V, v))
    for (c, p) in enumerate(idx), f in 0:3; add(p + f*nh, c + f*no, 1.0); end
    ex = [(0,0), (1,0), (0,1), (2,0), (1,1), (0,2)]
    for p in 1:nh
        (own[p] || abs(φ(X[p])) > reach*(abs(nv[1]) + abs(nv[3]))) && continue
        x0 = X[p] .- φ(X[p]) .* (nv[1], nv[3]); order = sortperm(eachindex(idx); by=c -> (round(sum(abs2, X[idx[c]] .- x0), digits=9), c))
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
function nitscheTilted(S, n, nv, d0, m1, m2; γ=10.0, npts=10, follow=true)
    L = sideTilted(S, n, nv, d0, true, m1); U = sideTilted(S, n, nv, d0, false, m2); w1, w2, mb = m2/(m1+m2), m1/(m1+m2), 2m1*m2/(m1+m2)
    e(i, j) = sparse([i], [j], [1.0], 4, 4); IA = e(1,1)+e(2,2)+e(3,3); IΨ = e(4,4); PA = γ .* kron(IA, L.V); PΨ = γ*mb .* kron(IΨ, L.V)
    Ss(o, m, w, isK) = isK ? w .* kron(IA, o.S1) : w*m .* (kron(IΨ, o.S1) + nv[1] .* kron(e(1,4), o.V) + nv[3] .* kron(e(3,4), o.V))
    full(isK) = (P = isK ? PA : PΨ; (wa, wb) = isK ? (0.5, 0.5) : (w1, w2); fl(o) = isK ? o.Kf : o.Mf; v(o) = isK ? o.K : o.M;
        [v(L)-wa*fl(L)-Ss(L,m1,wa,isK)+P   -wb*fl(U)+Ss(L,m1,wa,isK)-P;  wa*fl(L)-Ss(U,m2,wb,isK)-P   v(U)+wb*fl(U)+Ss(U,m2,wb,isK)+P])
    E1, i1 = extensionTilted(n, nv, d0, true; npts, follow); E2, i2 = extensionTilted(n, nv, d0, false; npts, follow); E = blockdiag(E1, E2)
    T = blockdiag(extensionTilted(n, nv, d0, true; npts, follow=false)[1], extensionTilted(n, nv, d0, false; npts, follow=false)[1])
    (; K=T'*full(true)*E, M=T'*full(false)*E, R=T'*blockdiag(L.R, U.R), i1, i2)
end

S = tiltedSchemes()
for N in Ns
    H = 8/(N-1); s0 = 0.004*H^2; ms = (s0, s0*C); κ = 0.6H; n = (N+2PIN, 5, N+2PIN); nv = (-sin(θ), 0.0, cos(θ)); mid = (n[1]-1)/2
    d0 = nv[1]*mid + nv[3]*(mid + shift); nh = n[1]*n[3]; X = [[i-1.0, k-1.0] for i in 1:n[1], k in 1:n[3]][:]; amp = big/ms[2]
    ζ(x) = nv[1]*x[1] + nv[3]*x[2] - d0; τ(x) = nv[3]*x[1] - nv[1]*x[2]
    χ(x) = amp/κ*sin(κ*0.8*x[1] + 0.3)*cos(κ*0.6*x[2] + 0.5)                                # large part of A, cancelled by ∇Ψ
    a1(x) = cos(κ*τ(x))*cos(κ*ζ(x))/ms[2]; a2(x) = sin(κ*τ(x) + 0.4)*cos(κ*ζ(x))/ms[2]       # along the interface, and along y
    gχ(x) = FD.gradient(χ, x); A(x) = (g = gχ(x); [-g[1] + nv[3]*a1(x), a2(x), -g[2] - nv[1]*a1(x)])
    Fr(x, m) = sin(κ*τ(x))/(κ*ms[2]); Fi(x, m) = -cos(κ*τ(x))*sin(κ*ζ(x))/(κ*m)               # E = A' + ∇F ; i m ∂_nF = cos κτ on the plane
    Er(x, m) = (g = FD.gradient(y -> Fr(y, m), x); [nv[3]*a1(x) + g[1], a2(x), -nv[1]*a1(x) + g[2]]); Ei(x, m) = (g = FD.gradient(y -> Fi(y, m), x); [g[1], 0.0, g[2]])
    lap(f, x) = tr(FD.hessian(f, x)); U(m) = vcat([[ComplexF64(A(x)[f]) for x in X] for f in 1:3]..., [χ(x) + Fr(x, m) + im*Fi(x, m) for x in X])
    function force(m); G = map(X) do x
            c = im*m .* (Er(x, m) .+ im .* Ei(x, m)); dv(f) = (D = FD.jacobian(f, x); D[1, 1] + D[3, 2])
            ComplexF64[-lap(y -> A(y)[1], x)+c[1], -lap(y -> A(y)[2], x)+c[2], -lap(y -> A(y)[3], x)+c[3], -im*m*(dv(y -> Er(y, m)) + im*dv(y -> Ei(y, m)))]; end
        vcat([[g[f] for g in G] for f in 1:4]...); end
    U1, U2, J1, J2 = U(ms[1]), U(ms[2]), force(ms[1]), force(ms[2]); low = [ζ(x) <= 0 for x in X]
    pinned = [min(x[1], n[1]-1-x[1], x[2], n[3]-1-x[2]) < PIN for x in X]; four(v) = vcat(v, v, v, v)
    solve(B, b, x, p) = (y = copy(x); f = .!p; y[f] = B[f, f] \ (b[f] - B[f, p]*x[p]); y)
    LI = LinearIndices((n[1], n[3])); Jref = 1.0
    "largest error of the current on the free edges x and z of one side"
    err(e, m, side) = maximum(CartesianIndices((n[1], n[3]))) do I
        r = 0.0; p = LI[I]; (side[p] && !pinned[p]) || return 0.0
        for (δ, f) in ((CartesianIndex(1, 0), 1), (CartesianIndex(0, 1), 3)); q = LI[I + δ]; (side[q] && !pinned[q]) || continue
            r = max(r, abs(m*(e[q + 3nh] - e[p + 3nh] + (e[p + (f-1)*nh] + e[q + (f-1)*nh])/2))); end
        max(r, abs(m*e[p + nh])); end
    show(nm, e1, e2) = (@printf("theta=%.0f N=%2d C=%g m|A|=%g %-28s: courant roche %.2f %%, mer %.2f %% ; A %.3f %%\n", rad2deg(θ), N, C, big, nm, 100err(e1, ms[1], low), 100err(e2, ms[2], .!low),
        100max(maximum(abs, e1[1:3nh][repeat(low, 3)]), maximum(abs, e2[1:3nh][repeat(.!low, 3)]))/max(amp, 1/ms[2])); flush(stdout))
    for (nm, kw) in (("Nitsche", (;)), ("Nitsche sans suivre A", (; follow=false)))
        Q = nitscheTilted(S, n, nv, d0, ms...; γ, kw...); pk(v, idx) = v[vcat([idx .+ f*nh for f in 0:3]...)]
        x0 = vcat(pk(U1, Q.i1), pk(U2, Q.i2)); y = solve(Q.K + im*Q.M, Q.R*vcat(J1, J2), x0, vcat(four(pinned[Q.i1]), four(pinned[Q.i2])))
        e1 = zeros(ComplexF64, 4nh); e2 = copy(e1); l1 = 4length(Q.i1); e1[vcat([Q.i1 .+ f*nh for f in 0:3]...)] = (y-x0)[1:l1]; e2[vcat([Q.i2 .+ f*nh for f in 0:3]...)] = (y-x0)[l1+1:end]
        show(nm, e1, e2)
    end
    mn = [low[(q[3]-1)*n[1] + q[1]] ? ms[1] : ms[2] for q in CartesianIndices(n)]; Np = prod(n); z0 = zeros(n); L3 = LinearIndices(n)          # σ at the nodes
    mr = [L3[i, 3, k] for i in 1:n[1], k in 1:n[3]][:]; Y = sparse([LI[q[1], q[3]] for q in CartesianIndices(n)][:], 1:Np, 1.0, nh, Np)
    fl(A) = A[vcat([mr .+ (f-1)*Np for f in 1:4]...), :]*kron(sparse(1.0I, 4, 4), Y'); pK = prepared(S.rec, [ones(n), z0]); pM = prepared(S.rec, [z0, mn])
    l4 = four(low); xe = ifelse.(l4, U1, U2); y = solve(fl(byField(pK.A_unknown, Np, 4)) + im*fl(byField(pM.A_unknown, Np, 4)), fl(byField(pK.R_force, Np, 4))*ifelse.(l4, J1, J2), xe, four(pinned))
    show("sigma aux noeuds", y-xe, y-xe)
end
