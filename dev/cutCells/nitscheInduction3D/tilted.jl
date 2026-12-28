# Tilted or curved interface (plane or circle through the grid, tilt θ in x-z, nothing varies along y): Nitsche-OPT against σ sampled at
# the nodes, for an exact 2-D solution of the A-Ψ system (A and Ψ of 3DinductionAPsiFreq, all four fields).
#   julia tilted.jl <θ in degrees> <"9 17"> <offset of the plane> <m_sea |A|> <σ ratio> <γ> <radius>
include("plane.jl"); using ForwardDiff
const FD = ForwardDiff
arg(i, d) = length(ARGS) >= i ? ARGS[i] : d
θ = deg2rad(parse(Float64, arg(1, "15"))); Ns = parse.(Int, split(arg(2, "9 17"))); shift = parse(Float64, arg(3, "0.37"))
big = parse(Float64, arg(4, "64")); C = parse(Float64, arg(5, "320")); γ = parse(Float64, arg(6, "10")); PIN = 4; RADIUS = parse(Float64, arg(7, "Inf"))        # curved floor: circle of this radius (box side = 8), rock inside

S = tiltedSchemes()
for N in Ns
    H = 8/(N-1); s0 = 0.004*H^2; ms = (s0, s0*C); κ = 0.6H; n = (N+2PIN, 5, N+2PIN); nv = (-sin(θ), 0.0, cos(θ)); mid = (n[1]-1)/2
    d0 = nv[1]*mid + nv[3]*(mid + shift); nh = n[1]*n[3]; X = [[i-1.0, k-1.0] for i in 1:n[1], k in 1:n[3]][:]; amp = big/ms[2]
    Rc = RADIUS/H; ctr = [mid, mid + shift] .- Rc .* [nv[1], nv[3]]; curved = isfinite(RADIUS)          # ζ: distance to the interface, τ: length along it
    ζ(x) = curved ? sqrt((x[1]-ctr[1])^2 + (x[2]-ctr[2])^2) - Rc : nv[1]*x[1] + nv[3]*x[2] - d0
    τ(x) = curved ? Rc*atan((nv[3]*(x[1]-ctr[1]) - nv[1]*(x[2]-ctr[2]))/(nv[1]*(x[1]-ctr[1]) + nv[3]*(x[2]-ctr[2]))) : nv[3]*x[1] - nv[1]*x[2]
    nrm(x) = curved ? (x .- ctr) ./ sqrt((x[1]-ctr[1])^2 + (x[2]-ctr[2])^2) : [nv[1], nv[3]]
    χ(x) = amp/κ*sin(κ*0.8*x[1] + 0.3)*cos(κ*0.6*x[2] + 0.5)                                # large part of A, cancelled by ∇Ψ
    a1(x) = cos(κ*τ(x))*cos(κ*ζ(x))/ms[2]; a2(x) = sin(κ*τ(x) + 0.4)*cos(κ*ζ(x))/ms[2]       # along the interface, and along y
    gχ(x) = FD.gradient(χ, x); A(x) = (g = gχ(x); (q = nrm(x); [-g[1] + q[2]*a1(x), a2(x), -g[2] - q[1]*a1(x)]))
    Fr(x, m) = sin(κ*τ(x))/(κ*ms[2]); Fi(x, m) = -cos(κ*τ(x))*sin(κ*ζ(x))/(κ*m)               # E = A' + ∇F ; i m ∂_nF = cos κτ on the plane
    Er(x, m) = (g = FD.gradient(y -> Fr(y, m), x); (q = nrm(x); [q[2]*a1(x) + g[1], a2(x), -q[1]*a1(x) + g[2]])); Ei(x, m) = (g = FD.gradient(y -> Fi(y, m), x); [g[1], 0.0, g[2]])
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
    show(nm, e1, e2) = (@printf("theta=%.0f R=%g N=%2d C=%g m|A|=%g %-28s: courant roche %.2f %%, mer %.2f %% ; A %.3f %%\n", rad2deg(θ), RADIUS, N, C, big, nm, 100err(e1, ms[1], low), 100err(e2, ms[2], .!low),
        100max(maximum(abs, e1[1:3nh][repeat(low, 3)]), maximum(abs, e2[1:3nh][repeat(.!low, 3)]))/max(amp, 1/ms[2])); flush(stdout))
    for (nm, kw) in (("Nitsche", (;)), ("Nitsche sans suivre A", (; follow=false)))
        Q = nitscheTilted(S, (n[1], n[3]), (x, z) -> ζ([x, z]), ms...; γ, kw...); pk(v, idx) = v[vcat([idx .+ f*nh for f in 0:3]...)]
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
