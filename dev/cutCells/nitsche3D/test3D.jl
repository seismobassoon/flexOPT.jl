# dev/cutCells/nitsche3D/test3D.jl -- tests of nitsche3D.jl in a small box without free surface (Claude, 21 Dec 2026)
#  (1) exactness: u_A = G_A x, u_B = G_B x, continuous with continuous traction across Γ (a plane): every row far from the box edges
#      must vanish; (2) long explicit-equivalent stability: spectral radius of the 3-level recursion by a long implicit march (LU).
#   ENV: NI_N (nodes per axis, 13), NI_NORMAL ("0,0,1"), NI_ETA (position of the plane in its cell, 0.37), NI_STEPS (0 = no march)
import Pkg; flexopt_root = abspath(joinpath(@__DIR__, "..", "..", "..")); Pkg.activate(flexopt_root; io=devnull)
include(joinpath(flexopt_root, "dev", "cutCells", "env.jl")); include(joinpath(@__DIR__, "nitsche3D.jl"))
using Random
BLAS.set_num_threads(1)          # the fits are threaded over the nodes
P3 = schemeParameters(Dict{String,Any}("famousEquationType" => "3DsismoTimeIsoHeteroForce", "Δ" => (1.0, 1.0, 1.0, 1.0),
    "orderBtime" => 1, "orderBspace" => 1, "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => 2,
    "variationalForm" => DEFAULT_FORM[], "taylor_inverse_mode" => :weak_operator_optimized,
    "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "recipe_backend" => backend), CUT_SCHEME)
scheme = flexOPT.CutCellScheme(P3)
schemes = boundarySchemes3D(P3, scheme)
n = parse(Int, get(ENV, "NI_N", "13")); steps = parse(Int, get(ENV, "NI_STEPS", "0"))
C(G, m) = m[2] * tr(G) * I(3) + m[3] * (G + G')
cfl = 0.3; mod3(vp, vs, ρ) = (ρ, ρ * (vp^2 - 2vs^2) * cfl^2, ρ * vs^2 * cfl^2)
matA = mod3(1.0, 3464 / 6000, 1.0); matB = get(ENV, "NI_HOMOG", "0") == "1" ? matA : mod3(0.8, 2771 / 6000, 2500 / 2700)
"A and L of an MFOperator without free surface (E = 1), assembled"
function assembleOp(op)
    NF, NP, T = 3, op.NP, op.T; sh = op.shape; CI = CartesianIndices(sh); irr = Dict(r => j for (j, r) in enumerate(op.irrRows))
    a = (Int[], Int[], Float64[]); l = (Int[], Int[], Float64[])
    put(t, r, c, v) = (push!(t[1], r); push!(t[2], c); push!(t[3], v))
    for k in 1:NP, e in 1:NF
        r = (k - 1) * NF + e
        if op.irregular[k]
            j = irr[r]
            for (t, M) in ((a, op.SA), (l, op.SL)), q in nzrange(M, j); put(t, r, rowvals(M)[q], nonzeros(M)[q]); end
        else
            A, L, _ = flexOPT.mfStencilRow(op.st, op.levelOf, CI[k], e, sh, NP, NF, 3, T)
            for (c, v) in A; put(a, r, c, v); end
            for (c, v) in L; put(l, r, c, v); end
        end
    end
    sparse(a..., 3NP, 3NP) + op.gT * transpose(op.gA), sparse(l..., 3NP, 6NP) + op.gT * transpose(op.gL)
end
function testCase(nn, η, opt, pre=nothing)
    ax = ntuple(_ -> collect(0.0:n-1), 3); x0 = fill(floor((n - 1) / 2) + η, 3)
# NI_RADIUS = R (cells): sphere of radius R tangent to the plane at x0 (curved interface: stability only, the linear field is not a solution)
    Rs = parse(Float64, get(ENV, "NI_RADIUS", "Inf")); cs = isfinite(Rs) ? x0 .- Rs .* nn : x0
    φI(x, y, z) = isfinite(Rs) ? norm([x, y, z] .- cs) - Rs : dot(nn, [x, y, z] .- x0)
    foot(p) = isfinite(Rs) ? Tuple(cs .+ Rs .* normalize(collect(p) .- cs)) : Tuple(collect(p) .- φI(p...) .* nn)
    sh = (n, n, n); stub = flexOPT.mfPreparedStub(sh); solid = trues(sh); NP = n^3
    t = @elapsed ni = nitscheInterface3D(P3, scheme, ax, φI, foot, solid, matA, matB, stub; opt, schemes, pre, planar=!haskey(ENV, "NI_RADIUS"))
    haskey(ENV, "NI_RADIUS") && println("sphere of radius $Rs cells")
    @printf("interface rows %.1f s\n", t)
    st, lev = twoSideStencils(scheme, matA, matB, ni.ownA, stub)
    rows = (A=Dict{Int,Vector{Tuple{Int,Float64}}}(), L=Dict{Int,Vector{Tuple{Int,Float64}}}(), R=Dict{Int,Vector{Tuple{Int,Float64}}}())
    nodes = nitscheMergeRows!(rows, ni)
    pts = collect(1:NP); E = sparse(1.0I, 3NP, 3NP)
    op, irrR = flexOPT.mfBuild(st, lev, rows, NamedTuple[], solid, nodes, E, pts, ones(NP), stub)
    op = nitscheAppendVoid(op, ni)
    # (1) exactness
    Random.seed!(3); GA = randn(3, 3)
    acoustic = m -> (m[2] + m[3]) * (nn * nn') + m[3] * I(3)
    a = acoustic(matB) \ ((C(GA, matA) - C(GA, matB)) * nn)           # G_B = G_A + a nᵀ, σ_B n = σ_A n
    GB = GA + a * nn'
    CIn = CartesianIndices(sh); u = zeros(3NP)
    for (k, I) in enumerate(CIn)
        x = collect(Tuple(I)) .- 1.0 .- x0; v = (ni.ownA[I] ? GA : GB) * x
        for f in 1:3; u[k + (f-1)NP] = v[f]; end
    end
    yA = zeros(3NP); yL = zeros(3NP); mul!(yA, flexOPT.MFAr(op), u); mul!(yL, flexOPT.MFLr(op), vcat(u, u)); y = yA .+ yL
    R = CUT_SCHEME == "OPT5" ? 2 : 1; edge = R + ceil(Int, ni.opt.radius) + 1
    inner(I) = all(1 + edge .<= Tuple(I) .<= n - edge)
    res = [maximum(abs, y[(k-1)*3 .+ (1:3)]) for k in 1:NP]; sc = maximum(abs, yA)
    near = [k for (k, I) in enumerate(CIn) if inner(I) && abs(φI((Tuple(I) .- 1.0)...)) < 3]
    @printf("%s, n = (%.2f, %.2f, %.2f), η = %.2f, γ = %.0f, θ = %.0f, q = %d: static piecewise-linear field, max |row| near Γ / max|A u| = %.1e (%d nodes)\n",
        CUT_SCHEME, nn..., η, ni.opt.γ, ni.opt.θ, ni.opt.q, maximum(res[near]; init=0.0) / sc, length(near))
    # (2) stability: homogeneous implicit march, u = 0 on the edge nodes
    if steps > 0
        A, L = assembleOp(op)
        free = [all(1 + R .<= Tuple(CIn[k]) .<= n - R) for k in 1:NP]
        fr = [(k-1)*3 + f for k in 1:NP if free[k] for f in 1:3]; fc = [k + (f-1)NP for k in 1:NP if free[k] for f in 1:3]
        Aff = A[fr, fc]; Fa = lu(Aff); L1 = L[fr, fc]; L2 = L[fr, 3NP .+ fc]
        # centre predictor: 3x3 blocks of row sums over the free unknowns
        nk = length(fr) ÷ 3; Bk = [zeros(3, 3) for _ in 1:nk]; rv = rowvals(Aff); nz = nonzeros(Aff)
        for c in 1:3nk, q in nzrange(Aff, c); r = rv[q]; Bk[(r-1)÷3+1][(r-1)%3+1, (c-1)%3+1] += nz[q]; end
        Q = blockdiag(sparse.(inv.(Bk))...)
        x = randn(3nk); ρ = 0.0; logs = Float64[]
        for it in 1:400; x = x .- Q * (Aff * x); ρ = norm(x); x ./= ρ; push!(logs, log(ρ)); end
        # stiffest eigenvalue of the time recursion: A = M + a K, L1 = M + a K, L2 = -2M + b K with b/a = 10 (OPT weights)
        @printf("   γ = %4.0f θ = %.0f q = %d %s terms %d: rho(I - QA) centre = %.3f;", opt.γ, opt.θ, opt.q, opt.cont, opt.terms, exp(sum(logs[301:400]) / 100))
        Random.seed!(1); w0 = randn(3nk)
        for (name, k) in (("implicit", 0), ("explicit k=2", 2), ("explicit k=4", 4))
            u0 = copy(w0); u1 = copy(w0); h100 = 0.0; g = 0.0; done = steps
            for it in 1:steps
                b = -(L1 * u0 .+ L2 * u1)
                if k == 0; u2 = Fa \ b
                else; u2 = 2 .* u1 .- u0; for _ in 1:k; u2 = u2 .+ Q * (b .- Aff * u2); end; end
                u0, u1 = u1, u2; g = norm(u1); it == 100 && (h100 = g)
                if g > 1e6 * norm(w0); done = it; break; end
            end
            done < steps ? @printf(" %s: DIVERGES at %d;", name, done) : @printf(" %s: |u_%d|/|u_100| = %.2f;", name, steps, g / h100)
        end
        println()
    end
    ni.pre
end
# NI_CASES: "normal;η" separated by "|"
# NI_OPTS: "γ,θ,q" separated by "|"
for c in split(get(ENV, "NI_CASES", "0,0,1;0.37|0,0,1;0|0.3,0.2,1;0.37"), "|")
    v, e = split(c, ";")
    fpre = datadir("dev/cutCells/nitsche3D", "testRows_$(get(ENV, "NI_HOMOG", "0"))$(get(ENV, "NI_RADIUS", ""))$(CUT_SCHEME)_$(n)_$(replace(c, r"[,;]" => "_")).jls")
    pre = isfile(fpre) ? deserialize(fpre) : nothing
    for o in split(get(ENV, "NI_OPTS", "10,1,2"), "|")
        f = split(o, ","); γ, θ, q = parse.(Float64, f[1:3]); cont = Symbol(get(f, 4, "joint")); terms = get(f, 5, "1") == "1"
        pre = testCase(normalize(parse.(Float64, split(v, ","))), parse(Float64, e), Nitsche3DOptions(; γ, θ, q=Int(q), radius=q + 1.5, cont, terms), pre); isfile(fpre) || serialize(fpre, pre); flush(stdout)
    end
end
