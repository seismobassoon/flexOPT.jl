# dev/geodynamica_dec2026/stages/radar_img.jl -- GPR imaging: reverse-time migration and frequency-domain FWI
#
# Equation: famousEquation "2DradarTMFreq" (as stages/radar.jl), e^{iωt}, grid Δ = 1:
#     A(ω) E = −ω² Me(εr) E + iω Ms(σ, sponge) E + K E = b,   Me(εr) = (dx²/c0²) M(εr)
# Multi-offset survey: 18 sources (every 0.2 m) and 86 receivers (every 0.04 m), 4 cm above the
# ground; source = Gaussian of width 3 cm (same physical source on every grid) × Ricker spectrum.
# Observed data: computed on a grid TWICE AS FINE (dx = 1 cm) with the true model (pipe, void,
# layer), + 1 % complex noise per frequency -> no inverse crime (different discretisation of
# the source, the receivers, the material jumps and the sponge).
# Inversion grid: dx = 2 cm. Unknowns p = ln εr in the ground (0 ≤ x ≤ 4 m, −2 ≤ z ≤ 0 m).
# σ is NOT inverted: fixed to the layered background (1 / 10 mS/m, no pipe) -- stated in the figure.
#
# Gradient by the adjoint, as stages/ert_inv.jl: the operator is linear in the material slot m,
# so Me(εr) = Σ_c diag(εr at the colour-c owner)·P_c with P_c assembled once by flexOPT for the
# colours of a lattice of period 2r+1 (r = stencil reach). One LU per frequency serves the
# forward (18 sources), the adjoint (A' \ residuals at the receivers) and the Gauss–Newton
# products J v and Jᵀ w.
# (1) RTM image = −∇J at the background model (layered, no pipe / void), 25 frequencies.
# (2) FWI: 4 frequency groups 0.1 → 0.7 GHz, truncated Gauss–Newton (CG on JᵀWJ + β∇ᵀ∇),
#     from a homogeneous εr = 6 ground (the layer is unknown too).
# Checks: probes vs assembly, dot-product test, Taylor test.
# Cached: data/dev/geodynamica_dec2026/radarimg_<hash>.jld2
using Random

RIMG = (dxInv=0.02, dxData=0.01, xLen=4.0, depth=2.0, air=0.4, spongeL=0.8, spongeR=1e-3,
    soil=(εr=6.0, σ=1e-3), layer=(z=-1.4, εr=15.0, σ=1e-2),
    pipe=(x=1.3, z=-0.5, r=0.06, σ=100.0), void=(x=2.7, z=-0.8, r=0.15),
    f0=0.4e9, t0=4e-9, srcX=(0.3, 3.7), dSrc=0.2, recX=(0.1, 3.9), dRec=0.04, zAnt=0.04, srcW=0.03,
    fMig=collect(0.1e9:0.025e9:0.7e9),
    fGroups=[[0.1e9, 0.15e9, 0.2e9], [0.25e9, 0.3e9, 0.35e9], [0.4e9, 0.45e9, 0.5e9], [0.55e9, 0.625e9, 0.7e9]],
    noise=0.01, β=parse(Float64, get(ENV, "GEO_RIMG_BETA", "20.0")),
    gnIter=parse(Int, get(ENV, "GEO_RIMG_GN", "5")), cgIter=15, seed=11)
# Variant "joint" (GEO_RIMG_VARIANT=joint): ln εr AND ln σ, groups that keep low anchors and start
# at 50 MHz, σ smoothing βσ; σ starts from the layered background (no pipe).
RIMG_VARIANT = get(ENV, "GEO_RIMG_VARIANT", "eps")
if RIMG_VARIANT == "joint"
    RIMG = merge(RIMG, (joint=true, βσ=20.0,
        fMig=collect(0.05e9:0.025e9:0.7e9),
        fGroups=[[0.05e9, 0.075e9, 0.1e9, 0.15e9], [0.1e9, 0.2e9, 0.25e9, 0.3e9],
                 [0.15e9, 0.3e9, 0.4e9, 0.5e9], [0.2e9, 0.4e9, 0.55e9, 0.7e9]]))
end
RIMG_FIG = RIMG_VARIANT == "joint" ? "radar_imaging_joint" : "radar_imaging"

radarimgParams = Dict{String,Any}("stage" => "radarimg", "codeVersion" => CODE_VERSION["radarimg"], "radarimg" => RIMG)
devRedo!("radarimg", radarimgParams, GEO_CACHE_DIR, "radarimg")
radarimgResult = myProduceOrLoad(radarimgParams, GEO_CACHE_DIR, "radarimg") do cfg
    R = RIMG
    joint = hasproperty(R, :joint) && R.joint
    c0 = 299_792_458.0; μ0 = 4π * 1e-7
    recipe = geoRecipe("2DradarTMFreq")
    srcX = collect(R.srcX[1]:R.dSrc:R.srcX[2]); recX = collect(R.recX[1]:R.dRec:R.recX[2])
    nS, nR = length(srcX), length(recX)
    ricker(f) = (2 / sqrt(π)) * f^2 / R.f0^3 * exp(-(f / R.f0)^2) * exp(-im * 2π * f * R.t0)
    fkey(f) = round(Int, f / 1e6)

    "Grid, true / background materials, sponge, operators that do not depend on εr."
    function makeGrid(dx)
        local Nx, Nz, LI
        spg = round(Int, R.spongeL / dx)
        xs = collect(range(-spg * dx, step=dx, length=round(Int, R.xLen / dx) + 1 + 2spg))
        zs = collect(range(-R.depth - spg * dx, step=dx, length=round(Int, (R.depth + R.air) / dx) + 1 + 2spg))
        Nx, Nz = length(xs), length(zs)
        LI = LinearIndices((Nx, Nz))
        function material(; scatterers=true, layer=true)
            εr = fill(1.0, Nx, Nz); σ = zeros(Nx, Nz)
            for j in 1:Nz, i in 1:Nx
                x, z = xs[i], zs[j]
                z > 1e-9 && continue
                εr[i, j], σ[i, j] = (layer && z < R.layer.z) ? (R.layer.εr, R.layer.σ) : (R.soil.εr, R.soil.σ)
                if scatterers
                    hypot(x - R.pipe.x, z - R.pipe.z) <= R.pipe.r && (σ[i, j] = R.pipe.σ)
                    hypot(x - R.void.x, z - R.void.z) <= R.void.r && (εr[i, j] = 1.0; σ[i, j] = 0.0)
                end
            end
            εr, σ
        end
        L = spg * dx
        into(i, n) = max(spg + 1 - i, i - (n - spg), 0)
        γof(εr) = [3 * (c0 / sqrt(εr[i, j])) * log(1 / R.spongeR) / (2L) * (max(into(i, Nx), into(j, Nz)) * dx / L)^2
                   for i in 1:Nx, j in 1:Nz]
        edge = [LI[i, j] for i in 1:Nx, j in 1:Nz if i == 1 || i == Nx || j == 1 || j == Nz]
        kA = findfirst(z -> abs(z - R.zAnt) < dx / 4, zs)
        recNode = [LI[argmin(abs.(xs .- x)), kA] for x in recX]
        # Gaussian source of physical width srcW, ∫ = 1, scaled by dx² (equation × dx²)
        G = zeros(Nx * Nz, nS)
        for (s, x0) in enumerate(srcX), j in 1:Nz, i in 1:Nx
            r2 = (xs[i] - x0)^2 + (zs[j] - R.zAnt)^2
            r2 < (4R.srcW)^2 && (G[LI[i, j], s] = dx^2 * exp(-r2 / (2R.srcW^2)) / (2π * R.srcW^2))
        end
        (dx=dx, xs=xs, zs=zs, Nx=Nx, Nz=Nz, Np=Nx * Nz, LI=LI, material=material, γof=γof, edge=edge,
         recNode=recNode, G=G)
    end
    zero2(g) = zeros(g.Nx, g.Nz)
    MsOf(g, εr, σ) = geoAssemble(recipe, [g.dx^2 * μ0 .* (σ .+ εr .* g.γof(εr) ./ (c0^2 * μ0)), zero2(g)]; name="rimg_Ms").A
    opK(g) = geoAssemble(recipe, [zero2(g), ones(g.Nx, g.Nz)]; name="rimg_K")
    rhsOf(g, Rf, f) = (B = Rf * (ComplexF64(ricker(f)) .* g.G); B[g.edge, :] .= 0; B)

    # ---------------------------------------------------------------- observed data (fine grid)
    fAll = sort(unique(vcat(R.fMig, reduce(vcat, R.fGroups))))
    gF = makeGrid(R.dxData)
    tObs = @elapsed begin
        εT, σT = gF.material()
        Me = geoAssemble(recipe, [gF.dx^2 .* εT ./ c0^2, zero2(gF)]; name="rimg_MeF").A
        Ms = MsOf(gF, εT, σT); kk = opK(gF); K, Rf = kk.A, kk.R
        dObs = Dict{Int,Matrix{ComplexF64}}()
        for f in fAll
            ω = 2π * f
            A, _ = geoPin(-(ω^2) .* Me .+ (im * ω) .* Ms .+ K, gF.edge, 1, gF.Np)
            U = lu(A) \ rhsOf(gF, Rf, f)
            dObs[fkey(f)] = U[gF.recNode, :]
        end
    end
    @printf("  observed data: fine grid %d × %d nodes, %d frequencies, %d sources × %d receivers, %.0f s\n",
        gF.Nx, gF.Nz, length(fAll), nS, nR, tObs); flush(stdout)
    rng = MersenneTwister(R.seed)
    rmsF = Dict(k => sqrt(mean(abs2, d)) for (k, d) in dObs)
    for (k, d) in dObs
        d .+= R.noise * rmsF[k] / sqrt(2) .* (randn(rng, size(d)) .+ im .* randn(rng, size(d)))
    end
    gF = nothing; Me = nothing; Ms = nothing; K = nothing; GC.gc()

    # ---------------------------------------------------------------- inversion grid, probes
    g = makeGrid(R.dxInv)
    Nx, Nz, Np, LI = g.Nx, g.Nz, g.Np, g.LI
    CI = CartesianIndices((Nx, Nz))
    scale = g.dx^2 / c0^2
    εBg, σBg = g.material(scatterers=false)                 # layered background
    εT, σTc = g.material()                                  # true εr, σ on the inversion grid (for plots)
    kk = opK(g); K, Rf = kk.A, kk.R
    asm(e) = geoAssemble(recipe, [e, zero2(g)]; name="rimg_probe").A
    tProbe = @elapsed begin
        ic, jc = cld(Nx, 2), cld(Nz, 2)
        e = zero2(g); e[ic, jc] = 1.0
        reach = maximum(max(abs(CI[p][1] - ic), abs(CI[p][2] - jc)) for p in unique(findnz(asm(e))[1]))
        P = 2reach + 1
        colours = [(a, b) for a in 0:P-1 for b in 0:P-1]
        owner = Vector{Vector{Int}}(); PC = SparseMatrixCSC{Float64,Int}[]
        for (a, b) in colours
            e = zero2(g)
            for i in 1+a:P:Nx, j in 1+b:P:Nz
                e[i, j] = 1.0
            end
            o = zeros(Int, Np)
            for p in 1:Np
                i, j = Tuple(CI[p])
                i0 = 1 + a + P * round(Int, (i - 1 - a) / P); j0 = 1 + b + P * round(Int, (j - 1 - b) / P)
                (1 <= i0 <= Nx && 1 <= j0 <= Nz) && (o[p] = LI[i0, j0])
            end
            push!(owner, o); push!(PC, asm(e))
        end
    end
    at(v, o) = [p == 0 ? 0.0 : v[p] for p in o]
    MeOf(εv) = sum(Diagonal(scale .* at(εv, owner[c])) * PC[c] for c in eachindex(PC))
    reconErr = let εr = 1 .+ 10 .* rand(MersenneTwister(2), Nx, Nz)
        Aref = asm(scale .* εr)
        norm(Aref - MeOf(vec(εr))) / norm(Aref)
    end
    @printf("  probes: reach %d, %d colours, %.0f s; Me(εr) from probes vs flexOPT: %.1e\n", reach, length(PC), tProbe, reconErr); flush(stdout)
    pinnedMask = falses(Np); pinnedMask[g.edge] .= true
    region = [LI[i, j] for i in 1:Nx, j in 1:Nz if -1e-9 <= g.xs[i] <= R.xLen + 1e-9 && -R.depth - 1e-9 <= g.zs[j] <= 1e-9]
    nxR = count(x -> -1e-9 <= x <= R.xLen + 1e-9, g.xs); nzR = length(region) ÷ nxR
    # fixed parts: σ background, sponge with the starting εr (homogeneous ground 6) -- does not change
    εStart = copy(εBg)
    for j in 1:Nz, i in 1:Nx
        g.zs[j] <= 1e-9 && (εStart[i, j] = R.soil.εr)
    end
    Ms = MsOf(g, εStart, σBg)
    MsSp = MsOf(g, εStart, zero2(g))                        # sponge part only (joint variant)
    sigC = g.dx^2 * μ0
    MsigOf(σv) = sum(Diagonal(sigC .* at(σv, owner[c])) * PC[c] for c in eachindex(PC))
    εfull(base, p) = (v = vec(copy(base)); v[region] .= exp.(p); v)
    nReg = length(region)
    εOf(p) = εfull(εStart, p[1:nReg])
    σOf(p) = joint ? εfull(σBg, p[nReg+1:end]) : vec(σBg)
    wF = Dict(k => 1 / (R.noise * r)^2 for (k, r) in rmsF)

    # ---------------------------------------------------------------- forward / adjoint
    function forward(εv, σv, freqs)
        Mev = MeOf(εv)
        MsV = joint ? MsigOf(σv) + MsSp : Ms
        facs = Any[]; Us = Matrix{ComplexF64}[]; ds = Matrix{ComplexF64}[]
        for f in freqs
            ω = 2π * f
            A, _ = geoPin(-(ω^2) .* Mev .+ (im * ω) .* MsV .+ K, g.edge, 1, Np)
            fac = lu(A); U = fac \ rhsOf(g, Rf, f)
            push!(facs, fac); push!(Us, U); push!(ds, U[g.recNode, :])
        end
        (εv=εv, σv=σv, freqs=freqs, facs=facs, Us=Us, ds=ds)
    end
    "Jᵀ w (w: one nR × nS complex matrix per frequency) w.r.t. p = ln εr on the region."
    function jtw(st, ws)
        gfull = zeros(Np); gsig = zeros(Np)
        for (q, f) in enumerate(st.freqs)
            ω = 2π * f
            rhsA = zeros(ComplexF64, Np, nS); rhsA[g.recNode, :] .= ws[q]
            λ = st.facs[q]' \ rhsA
            for c in eachindex(PC)
                Y = PC[c] * st.Us[q]; o = owner[c]
                @inbounds for p in 1:Np
                    (o[p] == 0 || pinnedMask[p]) && continue
                    v = 0.0im
                    for s in 1:nS
                        v += conj(λ[p, s]) * Y[p, s]
                    end
                    gfull[o[p]] += ω^2 * scale * real(v)
                    gsig[o[p]] += ω * sigC * imag(v)
                end
            end
        end
        joint ? vcat((gfull .* st.εv)[region], (gsig .* st.σv)[region]) : (gfull .* st.εv)[region]
    end
    "J v: linearised receiver data, one nR × nS matrix per frequency."
    function jv(st, v)
        δε = zeros(Np); δε[region] .= v[1:nReg] .* st.εv[region]
        δσ = zeros(Np); joint && (δσ[region] .= v[nReg+1:end] .* st.σv[region])
        out = Matrix{ComplexF64}[]
        for (q, f) in enumerate(st.freqs)
            ω = 2π * f
            δB = zeros(ComplexF64, Np, nS)
            for c in eachindex(PC)
                δB .+= Diagonal(-(ω^2) * scale .* at(δε, owner[c]) .+ (im * ω * sigC) .* at(δσ, owner[c])) * (PC[c] * st.Us[q])
            end
            δB[g.edge, :] .= 0
            push!(out, -(st.facs[q] \ δB)[g.recNode, :])
        end
        out
    end
    resid(st) = [st.ds[q] .- dObs[fkey(f)] for (q, f) in enumerate(st.freqs)]
    dataJ(st) = 0.5 * sum(wF[fkey(f)] * sum(abs2, r) for (f, r) in zip(st.freqs, resid(st)))
    lap1(p) = (m = reshape(p, nxR, nzR); gx = zeros(size(m));
        dxm = diff(m; dims=1); dzm = diff(m; dims=2);
        gx[1:end-1, :] .-= dxm; gx[2:end, :] .+= dxm; gx[:, 1:end-1] .-= dzm; gx[:, 2:end] .+= dzm; vec(gx))
    reg1(p) = (m = reshape(p, nxR, nzR); 0.5 * (sum(abs2, diff(m; dims=1)) + sum(abs2, diff(m; dims=2))))
    regJ(p) = R.β * reg1(p[1:nReg]) + (joint ? R.βσ * reg1(p[nReg+1:end]) : 0.0)
    lap(p) = joint ? vcat(R.β .* lap1(p[1:nReg]), R.βσ .* lap1(p[nReg+1:end])) : R.β .* lap1(p)
    misfit(st, p) = dataJ(st) + regJ(p)
    gradient(st, p) = jtw(st, [wF[fkey(f)] .* r for (f, r) in zip(st.freqs, resid(st))]) .+ lap(p)

    # ---------------------------------------------------------------- (1) migration
    tMig = @elapsed begin
        stBg = forward(vec(εBg), vec(σBg), R.fMig)
        image = -jtw(stBg, [wF[fkey(f)] .* r for (f, r) in zip(stBg.freqs, resid(stBg))])[1:nReg]
        stBg = nothing; GC.gc()
    end
    @printf("  RTM image: %d frequencies, %.0f s\n", length(R.fMig), tMig); flush(stdout)

    # ---------------------------------------------------------------- gradient checks (start model, group 1)
    p0 = joint ? vcat(log.(εStart[region]), log.(σBg[region])) : log.(εStart[region])
    st0 = forward(εOf(p0), σOf(p0), R.fGroups[1])
    rng2 = MersenneTwister(3)
    δp = randn(rng2, length(p0)); ws = [randn(rng2, ComplexF64, nR, nS) for _ in R.fGroups[1]]
    lhs = sum(real(dot(w, j)) for (w, j) in zip(ws, jv(st0, δp))); rhs = dot(δp, jtw(st0, ws))
    dotErr = abs(lhs - rhs) / abs(lhs)
    @printf("  dot-product test: %.6e vs %.6e, relative difference %.1e\n", lhs, rhs, dotErr); flush(stdout)
    J0 = misfit(st0, p0); g0 = gradient(st0, p0)
    xr = g.xs[[CI[p][1] for p in region]]; zr = g.zs[[CI[p][2] for p in region]]
    δt = exp.(-((xr .- 2.0) ./ 0.8) .^ 2 .- ((zr .+ 0.7) ./ 0.4) .^ 2)
    joint && (δt = vcat(δt, 0.5 .* δt))
    hs = 10.0 .^ (-1:-0.5:-4); taylor1 = Float64[]; taylor2 = Float64[]
    for h in hs
        ph = p0 .+ h .* δt
        Jh = misfit(forward(εOf(ph), σOf(ph), R.fGroups[1]), ph)
        push!(taylor1, abs(Jh - J0)); push!(taylor2, abs(Jh - J0 - h * dot(g0, δt)))
    end
    slopes = diff(log10.(taylor2)) ./ diff(log10.(hs))
    @printf("  Taylor test slopes: %s\n", join([@sprintf("%.2f", s) for s in slopes], " ")); flush(stdout)

    # ---------------------------------------------------------------- (2) FWI, truncated Gauss-Newton
    function cg(H, b, maxit)
        x = zeros(length(b)); r = copy(b); pp = copy(r); rr = dot(r, r); nb = sqrt(rr)
        for _ in 1:maxit
            Hp = H(pp); α = rr / dot(pp, Hp); x .+= α .* pp; r .-= α .* Hp
            rrN = dot(r, r); sqrt(rrN) < 1e-3 * nb && break
            pp .= r .+ (rrN / rr) .* pp; rr = rrN
        end
        x
    end
    p = copy(p0); hist = NamedTuple[]; nFwd = 0
    tFWI = @elapsed for (gi, fr) in enumerate(R.fGroups)
        st = forward(εOf(p), σOf(p), fr); nFwd += 1
        Jc = misfit(st, p)
        Nd = 2 * nR * nS * length(fr)
        push!(hist, (group=gi, iter=0, χ2=2dataJ(st) / Nd, fmax=maximum(fr)))
        for it in 1:R.gnIter
            gr = gradient(st, p)
            H(v) = jtw(st, [wF[fkey(f)] .* d for (f, d) in zip(fr, jv(st, v))]) .+ lap(v)
            δ = cg(H, -gr, R.cgIter)
            mx = maximum(abs, δ[1:nReg]); mx > 0.5 && (δ[1:nReg] .*= 0.5 / mx)
            if joint
                mxs = maximum(abs, δ[nReg+1:end]); mxs > 1.5 && (δ[nReg+1:end] .*= 1.5 / mxs)
            end
            lo = joint ? vcat(zeros(nReg), fill(log(1e-5), nReg)) : zeros(nReg)
            hi = joint ? vcat(fill(log(81.0), nReg), fill(log(1e3), nReg)) : fill(log(81.0), nReg)
            t = 1.0; ok = false; pN = p; stN = st; JN = Jc
            for _ in 1:5
                pN = clamp.(p .+ t .* δ, lo, hi); stN = forward(εOf(pN), σOf(pN), fr); nFwd += 1
                JN = misfit(stN, pN); JN < Jc && (ok = true; break); t /= 2
            end
            ok || (println("  group $gi: no decrease at iteration $it"); break)
            dec = (Jc - JN) / Jc
            p, st, Jc = pN, stN, JN
            push!(hist, (group=gi, iter=it, χ2=2dataJ(st) / Nd, fmax=maximum(fr)))
            @printf("  FWI group %d (%.0f–%.0f MHz) iter %d: χ²/N = %.2f, step %.3g\n", gi, fr[1] / 1e6, fr[end] / 1e6, it, hist[end].χ2, t); flush(stdout)
            (hist[end].χ2 < 1.0 || dec < 0.01) && break
        end
    end
    @printf("  FWI: %d groups, %d forward runs, %.0f s\n", length(R.fGroups), nFwd, tFWI); flush(stdout)

    # ---------------------------------------------------------------- time traces of the middle shot (raw)
    sMid = cld(nS, 2)
    df = R.fMig[2] - R.fMig[1]
    ts = collect(0:0.1e-9:35e-9)
    trace(D) = [2 * real(sum(D[q][r, sMid] * exp(im * 2π * R.fMig[q] * t) for q in eachindex(R.fMig))) * df for t in ts, r in 1:nR]
    stFin = forward(εOf(p), σOf(p), R.fMig)
    stIni = forward(εOf(p0), σOf(p0), R.fMig)
    trObs = trace([dObs[fkey(f)] for f in R.fMig]); trFin = trace(stFin.ds); trIni = trace(stIni.ds)
    χ2all(st) = sum(wF[fkey(f)] * sum(abs2, r) for (f, r) in zip(st.freqs, resid(st))) / (2nR * nS * length(R.fMig))
    χFin, χIni = χ2all(stFin), χ2all(stIni)
    χPerF = [wF[fkey(f)] * sum(abs2, r) / (2nR * nS) for (f, r) in zip(stFin.freqs, resid(stFin))]
    @printf("  χ²/N per frequency (final): %s\n", join([@sprintf("%.0f:%.1f", f / 1e6, c) for (f, c) in zip(R.fMig, χPerF)], " ")); flush(stdout)
    @printf("  all 25 frequencies: χ²/N start %.1f, final %.2f\n", χIni, χFin); flush(stdout)
    toGrid(v) = reshape(v, nxR, nzR)
    Dict{String,Any}("xr" => g.xs[[CI[region[i]][1] for i in 1:nxR]], "zr" => g.zs[[CI[region[(j-1)*nxR+1]][2] for j in 1:nzR]],
        "εTrue" => toGrid(εT[region]), "εStart" => toGrid(εStart[region]), "εFWI" => toGrid(exp.(p[1:nReg])), "image" => toGrid(image),
        "σTrue" => toGrid(σTc[region]), "σFWI" => (joint ? toGrid(exp.(p[nReg+1:end])) : nothing), "χPerF" => χPerF, "fMig" => R.fMig,
        "hist" => hist, "dotErr" => dotErr, "hs" => hs, "taylor1" => taylor1, "taylor2" => taylor2, "slopes" => slopes,
        "reconErr" => reconErr, "reach" => reach, "srcX" => srcX, "recX" => recX, "sMid" => sMid, "ts" => ts,
        "trObs" => trObs, "trFin" => trFin, "trIni" => trIni, "χFin" => χFin, "χIni" => χIni,
        "seconds" => (obs=tObs, probes=tProbe, mig=tMig, fwi=tFWI), "nodes" => (Nx, Nz))
end

# ---------------------------------------------------------------- figure
let r = radarimgResult, R = RIMG
    fig = Figure(size=(1300, 1250), fontsize=13)
    xr, zr = r["xr"], r["zr"]
    θ = range(0, 2π, 100)
    function outline!(ax)
        lines!(ax, R.pipe.x .+ R.pipe.r .* cos.(θ), R.pipe.z .+ R.pipe.r .* sin.(θ), color=:red, linewidth=1.5)
        lines!(ax, R.void.x .+ R.void.r .* cos.(θ), R.void.z .+ R.void.r .* sin.(θ), color=:white, linewidth=1.5)
        hlines!(ax, [R.layer.z], color=(:white, 0.7), linestyle=:dash, linewidth=1)
    end
    jointFig = get(r, "σFWI", nothing) !== nothing
    panels = (("εTrue", jointFig ? "(a) true εr (pipe: σ = 100 S/m, red)" : "(a) true εr (pipe: σ = 100 S/m, red; not inverted)"),
              ("image", "(b) RTM image: −∇J at the layered background, 0.1–0.7 GHz"),
              (jointFig ? ("σFWI", "(c) FWI log₁₀ σ (S/m), start: layered background 1 / 10 mS/m") :
                          ("εStart", "(c) FWI start: homogeneous ground εr = 6")),
              ("εFWI", jointFig ? "(d) FWI εr (joint εr + σ, start εr = 6), 0.05 → 0.7 GHz" :
                                  "(d) FWI, 4 frequency groups 0.1 → 0.7 GHz (truncated Gauss–Newton)"))
    for (k, (key, ttl)) in enumerate(panels)
        row, col = fldmod1(k, 2)
        ax = Axis(fig[row, 2col-1], title=ttl, xlabel="x (m)", ylabel="z (m)", aspect=DataAspect())
        if key == "σFWI"
            hm = heatmap!(ax, xr, zr, log10.(r[key]), colormap=:inferno, colorrange=(-3.5, 2))
            Colorbar(fig[row, 2col], hm, label="log₁₀ σ (S/m)")
        elseif key == "image"
            v = r[key]; c = quantile(abs.(vec(v)), 0.99)
            hm = heatmap!(ax, xr, zr, v, colormap=:RdBu, colorrange=(-c, c))
            Colorbar(fig[row, 2col], hm, label="image (a.u.)", ticksvisible=false, ticklabelsvisible=false)
        else
            hm = heatmap!(ax, xr, zr, r[key], colormap=:viridis, colorrange=(1, 16))
            Colorbar(fig[row, 2col], hm, label="εr")
        end
        outline!(ax)
        k == 1 && scatter!(ax, r["srcX"], fill(0.04, length(r["srcX"])), marker=:dtriangle, color=:orange, markersize=7)
    end
    # raw wiggles of the scattered field: middle shot, (observed − start) vs (FWI − start), no gain
    ax = Axis(fig[3, 1], title=@sprintf("(e) shot x = %.1f m, data minus start-model data: observed (black), FWI (red)",
        r["srcX"][r["sMid"]]), xlabel="receiver x (m)", ylabel="time (ns)", yreversed=true)
    ts = r["ts"] .* 1e9
    dO = r["trObs"] .- r["trIni"]; dF = r["trFin"] .- r["trIni"]
    sc = 0.04 * 2.5 / maximum(abs, dO)
    for q in 1:2:length(r["recX"])
        lines!(ax, r["recX"][q] .+ sc .* dO[:, q], ts, color=:black, linewidth=0.6)
        lines!(ax, r["recX"][q] .+ sc .* dF[:, q], ts, color=(:red, 0.8), linewidth=0.6)
    end
    xlims!(ax, -0.05, 4.05)
    h = r["hist"]
    ax2 = Axis(fig[3, 3], title=@sprintf("(f) gradient: dot-product test %.0e; Taylor slope 2", r["dotErr"]),
        xlabel="h", ylabel="|J(p+hδ) − J − …|", xscale=log10, yscale=log10)
    scatterlines!(ax2, r["hs"], r["taylor1"], label="… : slope 1")
    scatterlines!(ax2, r["hs"], r["taylor2"], label="… − h gᵀδ : slope 2")
    axislegend(ax2, position=:rb, labelsize=10)
    ax3 = Axis(fig[4, 1:3], title="(g) FWI misfit per frequency group (χ²/N of that group; 1 = noise level)",
        xlabel="Gauss–Newton iteration (cumulative)", ylabel="χ²/N", yscale=log10)
    for gi in unique(q.group for q in h)
        sel = [k for (k, q) in enumerate(h) if q.group == gi]
        scatterlines!(ax3, sel .- 1, [h[k].χ2 for k in sel], label=@sprintf("≤ %.0f MHz", h[sel[1]].fmax / 1e6))
    end
    hlines!(ax3, [1.0], color=:gray, linestyle=:dash)
    axislegend(ax3, position=:rt, nbanks=4, labelsize=10)
    rowsize!(fig.layout, 4, Relative(0.14))
    geoSave(fig, RIMG_FIG)
end
