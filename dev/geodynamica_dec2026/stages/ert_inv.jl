# dev/geodynamica_dec2026/stages/ert_inv.jl -- 2.5-D ERT inversion (adjoint gradient, L-BFGS)
#
# Forward: exactly the ERT demo (stages/ert.jl): famousEquation "2p5DresistivityERT", OPT3, grid
# Δ = 1 m, images for the free surface, 30 wavenumbers, dipole–dipole a = 4 m, n = 1…6.
# Unknowns: m = ln σ on the ground nodes (z ≤ 0); the image half is its mirror.
# Data: d = ln ΔV (117 dipole–dipole voltages), synthetic from the two-block model + 1 % noise
# (same grid as the inversion: an "inverse crime", stated in the figure).
# Misfit: J(m) = ½ Σ ((d(m) − d_obs)/ε)² + (β/2) ‖∇m‖²  (first differences in x and z).
#
# Gradient by the adjoint: the operator is LINEAR in the material fields (σ, s = k̂²σ), so
#   A_k(σ) = Σ_c D_c(σ) (P_c + k̂² Q_c),
# where the "probe" matrices P_c = A(σ = 1 on colour c, s = 0), Q_c = A(σ = 0, s = 1 on c) are
# assembled ONCE by flexOPT for the P² colours of a lattice of period P = 2r + 1 (r = reach of one
# node's material in the stencil, measured), and D_c(σ) = diag(σ at the colour-c node that owns
# each row). The same identity gives ∂A_k/∂σ_m, hence
#   ∂J/∂σ_m = −Σ_k Σ_s λ_{k,s}ᵀ (∂A_k/∂σ_m) u_{k,s},   A_kᵀ λ_{k,s} = w_k ∂J/∂u_{k,s},
# with the LU of the forward reused for the adjoint (one transposed solve per wavenumber).
# Checks: reconstruction of A from the probes vs flexOPT assembly; dot-product test
# ⟨J δm, δd⟩ = ⟨δm, Jᵀ δd⟩; Taylor test of J. Then L-BFGS from a homogeneous 100 Ω m start.
# Cached: data/dev/geodynamica_dec2026/ertinv_<hash>.jld2
using Random

ERTI = (dx=1.0, xHalf=100.0, depth=80.0, ρ0=100.0,
    blocks=[(ρ=10.0, x=(-20.0, -8.0), z=(-9.0, -3.0)), (ρ=1000.0, x=(8.0, 20.0), z=(-9.0, -3.0))],
    a=4.0, xElec=(-48.0, 48.0), nmax=6, kmin=1e-3, kmax=10.0, nk=30, I=1.0,
    noise=0.01, β=parse(Float64, get(ENV, "GEO_ERTINV_BETA", "3.0")), maxIter=parse(Int, get(ENV, "GEO_ERTINV_ITER", "30")),
    mem=8, seed=7, method=get(ENV, "GEO_ERTINV_METHOD", "gn"))

ertinvParams = Dict{String,Any}("stage" => "ertinv", "codeVersion" => CODE_VERSION["ertinv"], "ertinv" => ERTI)
devRedo!("ertinv", ertinvParams, GEO_CACHE_DIR, "ertinv")
ertinvResult = myProduceOrLoad(ertinvParams, GEO_CACHE_DIR, "ertinv") do cfg
    E = ERTI
    xs = collect(-E.xHalf:E.dx:E.xHalf); zs = collect(-E.depth:E.dx:E.depth)
    Nx, Nz = length(xs), length(zs); Np = Nx * Nz
    LI = LinearIndices((Nx, Nz)); CI = CartesianIndices((Nx, Nz))
    kz0 = findfirst(==(0.0), zs)
    pinnedMask = falses(Np)
    for i in 1:Nx, j in 1:Nz
        (i == 1 || i == Nx || j == 1 || j == Nz) && (pinnedMask[LI[i, j]] = true)
    end
    pinned = findall(pinnedMask)
    recipe = geoRecipe("2p5DresistivityERT")
    elecX = collect(E.xElec[1]:E.a:E.xElec[2]); ne = length(elecX)
    elecNode = [LI[findfirst(≈(x), xs), kz0] for x in elecX]
    ks = exp.(range(log(E.kmin), log(E.kmax); length=E.nk))
    wts = zeros(E.nk)
    for q in 1:E.nk-1
        h = log(ks[q+1]) - log(ks[q]); wts[q] += h / 2 * ks[q]; wts[q+1] += h / 2 * ks[q+1]
    end
    wts[1] += ks[1]; wts .*= 2 / π
    quads = [(n=n, c2=e, c1=e + 1, p1=e + 1 + n, p2=e + 2 + n, x=(elecX[e+1] + elecX[e+1+n]) / 2,
              K=π * n * (n + 1) * (n + 2) * E.a) for n in 1:E.nmax for e in 1:ne-(n+2)]
    Nd = length(quads)

    # ---------------------------------------------------------------- probes
    asm(σ, s) = geoAssemble(recipe, [σ, s]; name="ertinv").A
    tProbe = @elapsed begin
        A0 = asm(zeros(Nx, Nz), zeros(Nx, Nz))
        @assert norm(A0, Inf) == 0 "operator not linear in the materials"
        ic, jc = cld(Nx, 2), cld(Nz, 2)
        reach = 0
        for slot in 1:2
            e = zeros(Nx, Nz); e[ic, jc] = 1.0
            B = slot == 1 ? asm(e, zeros(Nx, Nz)) : asm(zeros(Nx, Nz), e)
            rowsNZ = unique(findnz(B)[1])
            reach = max(reach, maximum(max(abs(CI[p][1] - ic), abs(CI[p][2] - jc)) for p in rowsNZ))
        end
        P = 2reach + 1
        colours = [(a, b) for a in 0:P-1 for b in 0:P-1]
        owner = Vector{Vector{Int}}(); PC = SparseMatrixCSC{Float64,Int}[]; QC = SparseMatrixCSC{Float64,Int}[]
        for (a, b) in colours
            e = zeros(Nx, Nz)
            for i in 1+a:P:Nx, j in 1+b:P:Nz
                e[i, j] = 1.0
            end
            o = zeros(Int, Np)
            for p in 1:Np
                i, j = Tuple(CI[p])
                i0 = 1 + a + P * round(Int, (i - 1 - a) / P); j0 = 1 + b + P * round(Int, (j - 1 - b) / P)
                (1 <= i0 <= Nx && 1 <= j0 <= Nz) && (o[p] = LI[i0, j0])
            end
            push!(owner, o); push!(PC, asm(e, zeros(Nx, Nz))); push!(QC, asm(zeros(Nx, Nz), e))
        end
        R = geoAssemble(recipe, [ones(Nx, Nz), ones(Nx, Nz)]).R
    end
    @printf("  probes: stencil reach %d node(s), %d colours × 2 material slots, %.1f s\n", reach, length(colours), tProbe); flush(stdout)
    sigmaAt(σ, o) = [p == 0 ? 0.0 : σ[p] for p in o]
    function assembleK(σfull, kh)
        A = spzeros(Np, Np)
        for c in eachindex(colours)
            A += Diagonal(sigmaAt(σfull, owner[c])) * (PC[c] + kh^2 * QC[c])
        end
        A
    end
    # reconstruction check against flexOPT on a random model
    σr = 0.01 .+ rand(MersenneTwister(1), Nx, Nz); khr = ks[10] * E.dx
    Aref = asm(σr, khr^2 .* σr)
    reconErr = norm(Aref - assembleK(vec(σr), khr)) / norm(Aref)
    @printf("  A(σ) from the probes vs flexOPT assembly: relative difference %.1e\n", reconErr); flush(stdout)
    F = zeros(Np, ne)
    for (s, p) in enumerate(elecNode)
        F[p, s] = -E.I
    end
    bRHS = R * F; bRHS[pinned, :] .= 0.0
    pinRows(A) = geoPin(A, pinned, 1, Np)[1]

    # ---------------------------------------------------------------- forward / adjoint
    mirrorJ(j) = j <= kz0 ? j : 2kz0 - j
    function fullSigma(m)                         # m: Nx × kz0 (ground half), ln σ
        σ = zeros(Nx, Nz)
        for j in 1:Nz, i in 1:Nx
            σ[i, j] = exp(m[i, mirrorJ(j)])
        end
        vec(σ)
    end
    function forward(m)
        σ = fullSigma(m)
        Φ = zeros(ne, ne); facs = Any[]; Us = Matrix{Float64}[]
        for (q, k) in enumerate(ks)
            fac = lu(pinRows(assembleK(σ, k * E.dx)))
            U = fac \ bRHS
            Φ .+= wts[q] .* U[elecNode, :]
            push!(facs, fac); push!(Us, U)
        end
        ΔV = [(Φ[d.p1, d.c1] - Φ[d.p1, d.c2]) - (Φ[d.p2, d.c1] - Φ[d.p2, d.c2]) for d in quads]
        (σ=σ, Φ=Φ, ΔV=ΔV, facs=facs, Us=Us)
    end
    "Jᵀ q: gradient w.r.t. m of Σ q_i d_i, d = ln ΔV (adjoint, LU reused)."
    function jtv(st, m, q)
        G = zeros(ne, ne)
        for (i, d) in enumerate(quads)
            g = q[i] / st.ΔV[i]
            G[d.p1, d.c1] += g; G[d.p1, d.c2] -= g; G[d.p2, d.c1] -= g; G[d.p2, d.c2] += g
        end
        gfull = zeros(Np)
        for (qk, k) in enumerate(ks)
            rhs = zeros(Np, ne)
            for p in 1:ne, s in 1:ne
                rhs[elecNode[p], s] = wts[qk] * G[p, s]
            end
            λ = st.facs[qk]' \ rhs
            kh = k * E.dx
            for c in eachindex(colours)
                Y = PC[c] * st.Us[qk] .+ kh^2 .* (QC[c] * st.Us[qk])
                o = owner[c]
                @inbounds for p in 1:Np
                    (o[p] == 0 || pinnedMask[p]) && continue
                    v = 0.0
                    for s in 1:ne
                        v += λ[p, s] * Y[p, s]
                    end
                    gfull[o[p]] -= v
                end
            end
        end
        gF = reshape(gfull .* st.σ, Nx, Nz)          # d/d ln σ_full
        gm = zeros(Nx, kz0)
        for j in 1:Nz, i in 1:Nx
            gm[i, mirrorJ(j)] += gF[i, j]
        end
        gm
    end
    "J δm: linearised data."
    function jv(st, δm)
        δσ = vec([st.σ[LI[i, j]] * δm[i, mirrorJ(j)] for i in 1:Nx, j in 1:Nz])
        δΦ = zeros(ne, ne)
        for (qk, k) in enumerate(ks)
            kh = k * E.dx
            Y = zeros(Np, ne)
            for c in eachindex(colours)
                Y .+= Diagonal(sigmaAt(δσ, owner[c])) * (PC[c] * st.Us[qk] .+ kh^2 .* (QC[c] * st.Us[qk]))
            end
            Y[pinned, :] .= 0.0
            δU = -(st.facs[qk] \ Y)
            δΦ .+= wts[qk] .* δU[elecNode, :]
        end
        [((δΦ[d.p1, d.c1] - δΦ[d.p1, d.c2]) - (δΦ[d.p2, d.c1] - δΦ[d.p2, d.c2])) / st.ΔV[i] for (i, d) in enumerate(quads)]
    end
    # regularisation ‖∇m‖² (first differences)
    regJ(m) = 0.5E.β * (sum(abs2, diff(m; dims=1)) + sum(abs2, diff(m; dims=2)))
    function regG(m)
        g = zeros(size(m)); dxm = diff(m; dims=1); dzm = diff(m; dims=2)
        g[1:end-1, :] .-= dxm; g[2:end, :] .+= dxm; g[:, 1:end-1] .-= dzm; g[:, 2:end] .+= dzm
        E.β .* g
    end

    # ---------------------------------------------------------------- true model, data
    mTrue = fill(log(1 / E.ρ0), Nx, kz0)
    for b in E.blocks, j in 1:kz0, i in 1:Nx
        (b.x[1] <= xs[i] <= b.x[2] && b.z[1] <= zs[j] <= b.z[2]) && (mTrue[i, j] = log(1 / b.ρ))
    end
    m0 = fill(log(1 / E.ρ0), Nx, kz0)
    tFwd = @elapsed stTrue = forward(mTrue)
    st0 = forward(m0)
    rng = MersenneTwister(E.seed)
    dObs = log.(stTrue.ΔV) .+ E.noise .* randn(rng, Nd)
    @printf("  forward: %d × %d nodes, %d wavenumbers, %d data, %.1f s\n", Nx, Nz, E.nk, Nd, tFwd); flush(stdout)

    # ---------------------------------------------------------------- gradient checks
    rng2 = MersenneTwister(3)
    δm = randn(rng2, Nx, kz0); δd = randn(rng2, Nd)
    lhs = dot(jv(st0, δm), δd); rhs = dot(δm, jtv(st0, m0, δd))
    dotErr = abs(lhs - rhs) / abs(lhs)
    @printf("  dot-product test: ⟨J δm, δd⟩ = %.6e, ⟨δm, Jᵀ δd⟩ = %.6e, relative difference %.1e\n", lhs, rhs, dotErr); flush(stdout)
    misfit(st, m) = 0.5 * sum(abs2, (log.(st.ΔV) .- dObs) ./ E.noise) + regJ(m)
    gradient(st, m) = jtv(st, m, (log.(st.ΔV) .- dObs) ./ E.noise^2) .+ regG(m)
    J0 = misfit(st0, m0); g0 = gradient(st0, m0)
    δt = zeros(Nx, kz0)                                     # smooth perturbation in the survey area
    for j in 1:kz0, i in 1:Nx
        δt[i, j] = exp(-((xs[i]) / 25)^2 - ((zs[j] + 8) / 8)^2)
    end
    hs = 10.0 .^ (-1:-0.5:-4.5)
    taylor1 = Float64[]; taylor2 = Float64[]
    for h in hs
        mh = m0 .+ h .* δt
        Jh = misfit(forward(mh), mh)
        push!(taylor1, abs(Jh - J0)); push!(taylor2, abs(Jh - J0 - h * dot(g0, δt)))
    end
    slopes = diff(log10.(taylor2)) ./ diff(log10.(hs))
    @printf("  Taylor test: |J(m+hδ) − J − h gᵀδ| slopes %s\n", join([@sprintf("%.2f", s) for s in slopes], " ")); flush(stdout)

    # ---------------------------------------------------------------- L-BFGS
    m = copy(m0); st = st0; Jc = J0; g = g0
    Sm = Matrix{Float64}[]; Yg = Matrix{Float64}[]
    hist = [(iter=0, J=Jc, χ2=sum(abs2, (log.(st.ΔV) .- dObs) ./ E.noise) / Nd, reg=regJ(m), evals=1)]
    nEval = 3 + length(hs)
    tInv = @elapsed for it in 1:(E.method == "lbfgs" ? E.maxIter : 0)
        # two-loop recursion
        qv = copy(g); αs = Float64[]
        for i in length(Sm):-1:1
            ρi = 1 / dot(Yg[i], Sm[i]); α = ρi * dot(Sm[i], qv); push!(αs, α); qv .-= α .* Yg[i]
        end
        if isempty(Sm)
            qv .*= 0.5 / maximum(abs, qv)                     # first step: at most 0.5 in ln σ
        else
            qv .*= dot(Sm[end], Yg[end]) / dot(Yg[end], Yg[end])
        end
        for i in eachindex(Sm)
            ρi = 1 / dot(Yg[i], Sm[i]); β_ = ρi * dot(Yg[i], qv); qv .+= Sm[i] .* (reverse(αs)[i] - β_)
        end
        d = -qv
        slope = dot(g, d)
        slope >= 0 && (d = -g .* (0.5 / maximum(abs, g)); slope = dot(g, d))
        t = 1.0; accepted = false; mNew = m; stNew = st; Jnew = Jc
        for _ in 1:8
            mNew = m .+ t .* d; stNew = forward(mNew); nEval += 1
            Jnew = misfit(stNew, mNew)
            Jnew <= Jc + 1e-4 * t * slope && (accepted = true; break)
            t *= 0.5
        end
        accepted || (println("  L-BFGS: line search failed at iteration $it"); break)
        gNew = gradient(stNew, mNew)
        s_ = mNew .- m; y_ = gNew .- g
        if dot(s_, y_) > 1e-12
            push!(Sm, s_); push!(Yg, y_)
            length(Sm) > E.mem && (popfirst!(Sm); popfirst!(Yg))
        end
        m, st, Jc, g = mNew, stNew, Jnew, gNew
        χ2 = sum(abs2, (log.(st.ΔV) .- dObs) ./ E.noise) / Nd
        push!(hist, (iter=it, J=Jc, χ2=χ2, reg=regJ(m), evals=nEval))
        @printf("  iter %2d: J = %.4e, χ²/N = %.2f, step %.3g\n", it, Jc, χ2, t); flush(stdout)
        χ2 < 1.0 && break
    end
    # ---------------------------------------------------------------- Gauss-Newton
    # Full Jacobian of d = ln ΔV w.r.t. m by the adjoint: one transposed solve per wavenumber with the
    # 25 electrodes as right-hand sides (Λ), then ∂ΔV_i/∂σ_m = −Σ_k w_k (Λ_p1 − Λ_p2)ᵀ ∂A_k/∂σ_m (u_c1 − u_c2).
    function jacobian(st)
        Jf = zeros(Nd, Np)
        Eb = zeros(Np, ne)
        for p in 1:ne
            Eb[elecNode[p], p] = 1.0
        end
        P1 = [d.p1 for d in quads]; P2 = [d.p2 for d in quads]; C1 = [d.c1 for d in quads]; C2 = [d.c2 for d in quads]
        for (qk, k) in enumerate(ks)
            Λ = st.facs[qk]' \ Eb
            Λd = Λ[:, P1] .- Λ[:, P2]
            kh = k * E.dx
            for c in eachindex(colours)
                Y = PC[c] * st.Us[qk] .+ kh^2 .* (QC[c] * st.Us[qk])
                Yd = Y[:, C1] .- Y[:, C2]
                o = owner[c]
                @inbounds for r in 1:Np
                    (o[r] == 0 || pinnedMask[r]) && continue
                    col = o[r]
                    for i in 1:Nd
                        Jf[i, col] -= wts[qk] * Λd[r, i] * Yd[r, i]
                    end
                end
            end
        end
        Jf ./= st.ΔV
        Jf .*= st.σ'
        Jm = zeros(Nd, Nx * kz0)
        LIh = LinearIndices((Nx, kz0))
        for j in 1:Nz, i in 1:Nx
            Jm[:, LIh[i, mirrorJ(j)]] .+= @view Jf[:, LI[i, j]]
        end
        Jm
    end
    function cgSolve(H, b; maxit=500, tol=1e-6)
        x = zeros(length(b)); r = copy(b); p = copy(r); rr = dot(r, r); nb = sqrt(rr)
        for _ in 1:maxit
            Hp = H(p); α = rr / dot(p, Hp); x .+= α .* p; r .-= α .* Hp
            rrNew = dot(r, r); sqrt(rrNew) < tol * nb && break
            p .= r .+ (rrNew / rr) .* p; rr = rrNew
        end
        x
    end
    jacErr = NaN
    if E.method == "gn"
        tInv += @elapsed begin
            Jm0 = jacobian(st0)
            jacErr = norm(Jm0 * vec(δm) .- jv(st0, δm)) / norm(jv(st0, δm))
            @printf("  Jacobian rows vs linearised forward: relative difference %.1e\n", jacErr); flush(stdout)
            Jm = Jm0
            for it in 1:E.maxIter
                it > 1 && (Jm = jacobian(st))
                rv = (log.(st.ΔV) .- dObs) ./ E.noise
                gv = Jm' * rv ./ E.noise .+ vec(regG(m))
                Hop(v) = Jm' * (Jm * v) ./ E.noise^2 .+ vec(regG(reshape(v, Nx, kz0))) .+ 1e-8 .* v
                δv = cgSolve(Hop, -gv)
                mx = maximum(abs, δv); mx > 2.0 && (δv .*= 2.0 / mx)       # at most a factor e² per step
                t = 1.0; accepted = false; mNew = m; stNew = st; Jnew = Jc
                for _ in 1:6
                    mNew = m .+ t .* reshape(δv, Nx, kz0); stNew = forward(mNew); nEval += 1
                    Jnew = misfit(stNew, mNew)
                    Jnew < Jc && (accepted = true; break)
                    t *= 0.5
                end
                accepted || (println("  Gauss-Newton: no decrease at iteration $it"); break)
                m, st, Jc = mNew, stNew, Jnew
                χ2 = sum(abs2, (log.(st.ΔV) .- dObs) ./ E.noise) / Nd
                push!(hist, (iter=it, J=Jc, χ2=χ2, reg=regJ(m), evals=nEval))
                @printf("  GN iter %2d: J = %.4e, χ²/N = %.2f, step %.3g\n", it, Jc, χ2, t); flush(stdout)
                (χ2 < 1.0 || (length(hist) > 2 && hist[end-1].J - Jc < 1e-3 * Jc)) && break
            end
        end
    end
    @printf("  %s: %d iterations, %d forward runs, %.0f s\n", E.method, hist[end].iter, nEval, tInv); flush(stdout)
    ρaOf(ΔV) = [d.K * v / E.I for (d, v) in zip(quads, ΔV)]
    Dict{String,Any}("xs" => xs, "zs" => zs[1:kz0], "elecX" => elecX,
        "mTrue" => mTrue, "m0" => m0, "mInv" => m, "qx" => [d.x for d in quads], "qn" => [d.n for d in quads],
        "rhoaObs" => ρaOf(exp.(dObs)), "rhoaInv" => ρaOf(st.ΔV), "rhoaHom" => ρaOf(st0.ΔV),
        "hist" => hist, "dotErr" => dotErr, "dotLhs" => lhs, "dotRhs" => rhs, "hs" => hs, "taylor1" => taylor1, "taylor2" => taylor2,
        "slopes" => slopes, "reach" => reach, "reconErr" => reconErr, "jacErr" => jacErr, "method" => E.method,
        "seconds" => (probes=tProbe, forward=tFwd, inversion=tInv), "Nd" => Nd)
end

# ---------------------------------------------------------------- figure
let r = ertinvResult, E = ERTI
    fig = Figure(size=(1250, 900), fontsize=13)
    lims = (-60, 60, -25, 1)
    ρn(q) = q ./ r["rhoaHom"] .* E.ρ0                   # apparent resistivity normalised by the homogeneous run
    for (k, (key, ttl)) in enumerate((("mTrue", "(a) true model"), ("mInv", "(b) recovered (homogeneous 100 Ω m start)")))
        ax = Axis(fig[1, k], title=ttl, xlabel="x (m)", ylabel=(k == 1 ? "z (m)" : ""), limits=lims, aspect=DataAspect())
        hm = heatmap!(ax, r["xs"], r["zs"], -r[key] ./ log(10), colormap=Reverse(:Spectral), colorrange=(1, 3))
        for b in E.blocks
            lines!(ax, [b.x[1], b.x[2], b.x[2], b.x[1], b.x[1]], [b.z[1], b.z[1], b.z[2], b.z[2], b.z[1]], color=:black, linewidth=1)
        end
        scatter!(ax, r["elecX"], zeros(length(r["elecX"])), marker=:dtriangle, color=:black, markersize=7)
        k == 2 && Colorbar(fig[1, 3], hm, label="log₁₀ ρ (Ω m)")
    end
    for (k, (key, ttl)) in enumerate((("rhoaObs", "(c) observed ρₐ (1 % noise)"), ("rhoaInv", "(d) predicted by (b)")))
        ax = Axis(fig[2, k], title=ttl, xlabel="x (m)", ylabel=(k == 1 ? "n" : ""), yreversed=true, limits=(-60, 60, 0.4, E.nmax + 0.6))
        sc = scatter!(ax, r["qx"], r["qn"], color=log10.(ρn(r[key])), colormap=Reverse(:Spectral), colorrange=(1, 3), markersize=22, marker=:rect)
        k == 2 && Colorbar(fig[2, 3], sc, label="log₁₀ ρₐ (Ω m)")
    end
    h = r["hist"]
    ax = Axis(fig[3, 1], title="(e) misfit", xlabel=(r["method"] == "gn" ? "Gauss–Newton iteration" : "L-BFGS iteration"), ylabel="χ²/N", yscale=log10)
    scatterlines!(ax, [q.iter for q in h], [q.χ2 for q in h], color=:black)
    hlines!(ax, [1.0], color=:gray, linestyle=:dash)
    ax2 = Axis(fig[3, 2], title=@sprintf("(f) gradient checks: dot-product test %.0e", r["dotErr"]),
        xlabel="h", ylabel="|J(m+hδ) − J(m) − …|", xscale=log10, yscale=log10)
    scatterlines!(ax2, r["hs"], r["taylor1"], label="… (zeroth order): slope 1")
    scatterlines!(ax2, r["hs"], r["taylor2"], label="… − h gᵀδ (adjoint): slope 2")
    axislegend(ax2, position=:rb, labelsize=10)
    Label(fig[0, 1:3], @sprintf("2.5-D ERT inversion with the adjoint of the OPT3 operator (%d data, %d unknowns, β = %.1f); same grid for data and inversion (inverse crime)",
        r["Nd"], length(r["mInv"]), E.β), fontsize=13)
    rowsize!(fig.layout, 1, Relative(0.22))
    geoSave(fig, "ert_inversion")
end
