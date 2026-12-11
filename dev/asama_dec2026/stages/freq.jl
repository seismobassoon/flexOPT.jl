# dev/asama_dec2026/stages/freq.jl -- STEP 7: frequency domain, visco-elastic, toward FWI
#
# Visco-elastic time marching is still in progress in flexOPT. For a SMALL box the frequency
# domain gives it directly: one sparse LU per frequency, then every source and the adjoint
# cost one forward/backward substitution each. The LU (UMFPACK, generic ordering) is the
# bottleneck: memory and time grow fast with the box (to be improved: nested dissection /
# block low-rank / iterative + preconditioner).
#
#   cube      ±FREQ.half around FREQ.centreDepth below sea level (buried: no free surface),
#             dx = FREQ.dx, model C (vpW, vsW, rhoW of model.jl) trilinearly resampled,
#             FREQ.sponge cells of mass damping on all six faces (as dev/japanTrench f_grid.jl)
#   operator  OPT3 of famousEquation "3DsismoFreqIsoHetero" (the recipe of dev/japanTrench):
#             A(ω) = K0 + c(ω) K1 − ω² M + iω Mg,   c(ω) = (2/π) ln(ω/ω_ref) + i  (here: nearly
#             constant Q, Kjartansson-like to first order; any other c(ω) / law is possible); K0, K1 linear in (λ, μ), so a model
#             change is another assembly, never a new recipe
#   "true"    background + FREQ.anomalies (dlnVs, Vp and ρ kept), data d = P u_true
#   FWI       χ = ½ Σ_ω Σ_s |P u − d|²;  adjoint A^H λ = P^T (P u − d) with the SAME LU;
#             gradient for ln Vs (Vp, ρ fixed): g = −Re[λ̄ ·(∂A/∂lnVs) u], evaluated with
#             finite-difference strains (2 ε(λ̄):ε(u) for μ, (∇·λ̄)(∇·u) for λ);
#             then a line search along −g (exact misfits from new LUs): misfit drops → FWI works.
# Cached: data/dev/asama_dec2026/freq_<hash>.jld2

FC = FREQ
nc = round(Int, 2FC.half / FC.dx) + 1
spgF = FC.sponge
NF = nc + 2spgF
xF = collect(range(-FC.half - spgF * FC.dx, step=FC.dx, length=NF))
yF = copy(xF)
zF = collect(range(-FC.centreDepth - FC.half - spgF * FC.dx, step=FC.dx, length=NF))
NpF = NF^3
LIF = LinearIndices((NF, NF, NF))
physical(i) = spgF < i <= spgF + nc
@printf("frequency cube: %d³ nodes (%d physical + %d sponge per side), dx %.0f m, %.2f M complex unknowns\n",
    NF, nc, spgF, FC.dx, 3NpF / 1e6)

freqParams = Dict{String,Any}("stage" => "freq", "codeVersion" => CODE_VERSION["freq"], "model" => waveModelHash,
    "freq" => merge(FC, (anomalies=[merge(a, (name=String(a.name),)) for a in FC.anomalies],)))
devRedo!("freq", freqParams, ASAMA_CACHE_DIR, "freq")
println("freq cache: ", devCacheFile(freqParams, ASAMA_CACHE_DIR, "freq"))

"centred difference along axis d (in cells), zero on the two end planes"
function centralDiff(f, d)
    g = zeros(eltype(f), size(f))
    e = CartesianIndex(ntuple(q -> Int(q == d), 3))
    n = size(f, d)
    for I in CartesianIndices(f)
        (2 <= I[d] <= n - 1) && (g[I] = (f[I+e] - f[I-e]) / 2)
    end
    g
end
"3×3×3 Gaussian smoothing (σ = 1 cell)"
function smooth3(A)
    B = similar(A)
    for I in CartesianIndices(A)
        acc = 0.0; w = 0.0
        for J in CartesianIndices((-1:1, -1:1, -1:1))
            K = I + J
            checkbounds(Bool, A, K) || continue
            ww = exp(-sum(abs2, Tuple(J)) / 2)
            acc += ww * A[K]; w += ww
        end
        B[I] = acc / w
    end
    B
end

freqResult = myProduceOrLoad(freqParams, ASAMA_CACHE_DIR, "freq") do c
    # ---------------------------------------------------------------- model on the cube
    itpM(A) = extrapolate(interpolate((xBox, yBox, zBox), A, Gridded(Linear())), Flat())
    clampF(i) = clamp(i, spgF + 1, spgF + nc)                    # sponge = edge values of the cube
    sample(A) = (f = itpM(A); [f(xF[clampF(i)], yF[clampF(j)], zF[clampF(k)]) for i in 1:NF, j in 1:NF, k in 1:NF])
    vp = sample(vpW) .* 1e3; vs = sample(vsW) .* 1e3; rho = sample(rhoW) .* 1e3
    anomaly = zeros(NF, NF, NF)
    for a in FC.anomalies, k in 1:NF, j in 1:NF, i in 1:NF
        r = sqrt((xF[i] - a.x)^2 + (yF[j] - a.y)^2 + (zF[k] - a.z)^2)
        anomaly[i, j, k] += a.dlnVs * exp(-log(2) * (r / a.r)^2)      # Gaussian, half maximum at r = a.r
    end
    vsTrue = vs .* (1 .+ anomaly)
    rho0 = median(rho)
    scaleK = 1 / (rho0 * FC.dx^2)
    zeroF = zeros(NF, NF, NF)
    lamMu(vsX) = (μ = rho .* vsX .^ 2; (rho .* vp .^ 2 .- 2 .* μ, μ))
    qParts(λ, μ) = (μQ = μ ./ FC.Q.μ; κ = λ .+ (2 / 3) .* μ; (κ ./ FC.Q.κ .- (2 / 3) .* μQ, μQ))
    # sponge (mass damping), as japanTrench f_grid.jl
    L = spgF * FC.dx
    γ0 = 3 * maximum(vp) * log(1 / FC.spongeR) / (2L)
    into(i) = max(spgF + 1 - i, i - (spgF + nc), 0)
    γ = [γ0 * (max(into(i), into(j), into(k)) * FC.dx / L)^2 for i in 1:NF, j in 1:NF, k in 1:NF]
    # ---------------------------------------------------------------- recipe + assemblies
    recipeParameters = Dict{String,Any}("famousEquationType" => "3DsismoFreqIsoHetero", "Δ" => (1.0, 1.0, 1.0),
        "orderBtime" => 1, "orderBspace" => 1, "pointsInSpace" => 3, "pointsInTime" => 1, "supplementaryOrder" => 2,
        "taylorInverseMode" => :hierarchical_constrained,
        "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=1),
        "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=1))
    recipeCache = copy(recipeParameters)
    recipeCache["recipe_cache_version"] = 3
    recipeCache["recipe_backend_name"] = "CPU"
    println("  frequency recipe: ", devCacheFile(recipeCache, "semiSymbolic", "elastic3DFreq_OPT3"))
    recipe = myProduceOrLoad(recipeCache, "semiSymbolic", "elastic3DFreq_OPT3") do rc
        runtime = Dict{String,Any}(rc)
        foreach(k -> pop!(runtime, k, nothing), ("hash_id", "recipe_cache_version", "recipe_backend_name"))
        runtime["recipe_backend"] = KernelAbstractions.CPU()
        makeOPTsemiSymbolic(runtime)
    end
    Rf = Ref{Any}(nothing)
    function assemble(models, label)
        key = volumeOperatorKey(recipeParameters, models; shape=size(models[1]), Δ=(1.0, 1.0, 1.0), domain="frequency")
        vol, info = cachedVolumeOperator(key; label="asamaFreq_$(label)") do
            fam = (models=models, modelPoints=size(models[1]), Δ=(1.0, 1.0, 1.0), modelName="asamaFreq_$(label)")
            prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe, "modelFam" => fam,
                "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing, "representation" => "matrixfree"))["numOperators"])
        end
        @printf("  operator %-6s %s in %.0f s (nnz %.1f M)\n", label, info.loaded ? "loaded" : "built", info.seconds, nnz(vol.A_unknown) / 1e6)
        isnothing(Rf[]) && (Rf[] = vol.R_force)
        vol.A_unknown
    end
    tOps = @elapsed begin
        M = assemble([rho ./ rho0, zeroF, zeroF], "M")
        Mg = assemble([rho ./ rho0 .* γ, zeroF, zeroF], "Mg")
        λb, μb = lamMu(vs); λbQ, μbQ = qParts(λb, μb)
        λt, μt = lamMu(vsTrue); λtQ, μtQ = qParts(λt, μt)
        K0b = assemble([zeroF, λb .* scaleK, μb .* scaleK], "K0bg")
        K1b = assemble([zeroF, λbQ .* scaleK, μbQ .* scaleK], "K1bg")
        K0t = assemble([zeroF, λt .* scaleK, μt .* scaleK], "K0true")
        K1t = assemble([zeroF, λtQ .* scaleK, μtQ .* scaleK], "K1true")
    end
    R = Rf[]
    Aof(K0, K1, ω) = K0 + ((2 / π) * log(ω / (2π * FC.fRef)) + im) * K1 + (-ω^2) * M + (im * ω) * Mg
    # ---------------------------------------------------------------- sources (vertical point forces on the top face) and receivers
    zTop, zBot = spgF + nc, spgF + 1
    srcIJ = [(spgF + 1 + round(Int, (nc - 1) * a), spgF + 1 + round(Int, (nc - 1) * b))
             for a in range(0.2, 0.8; length=FC.nSourcesSide), b in range(0.2, 0.8; length=FC.nSourcesSide)] |> vec
    recStride = round(Int, FC.receiverStep / FC.dx)
    recIJ = [(spgF + 1 + i, spgF + 1 + j) for i in 0:recStride:nc-1, j in 0:recStride:nc-1] |> vec
    recLin = vcat([LIF[i, j, zTop] for (i, j) in recIJ], [LIF[i, j, zBot] for (i, j) in recIJ])
    recCols = vcat([recLin .+ (cc - 1) * NpF for cc in 1:3]...)           # unknown index p + Np (c-1)
    nRec = length(recLin)
    forceDensity = 1e12 / FC.dx^3 / rho0                                     # 10^12 N point force, f' = f/ρ0
    function rhs(s)
        F = zeros(ComplexF64, 3NpF)
        i, j = srcIJ[s]
        F[LIF[i, j, zTop]+2NpF] = forceDensity
        R * F
    end
    B = hcat([rhs(s) for s in eachindex(srcIJ)]...)
    @printf("  %d sources (z force on the top face), %d receivers (top + bottom faces, 3 components)\n", length(srcIJ), nRec)
    # ---------------------------------------------------------------- data, background, adjoint, gradient
    nω = length(FC.freqs)
    data = zeros(ComplexF64, length(recCols), length(srcIJ), nω)
    synth = similar(data)
    gμ = zeros(NF, NF, NF); gλ = zeros(NF, NF, NF)
    luSeconds = Float64[]; luFill = 0
    uField(u, cc) = reshape(@view(u[(cc-1)*NpF+1:cc*NpF]), NF, NF, NF)              # unknowns: blocked
    λField(l, cc) = reshape(@view(l[cc:3:end]), NF, NF, NF)                          # adjoint: row space, interleaved
    strains(fx, fy, fz) = [centralDiff(f, d) for f in (fx, fy, fz), d in 1:3]   # G[c, d] = ∂_d u_c (per cell)
    for (kω, f) in enumerate(FC.freqs)
        ω = 2π * f
        t = @elapsed Ft = lu(Aof(K0t, K1t, ω)); push!(luSeconds, t)
        data[:, :, kω] .= (Ft \ B)[recCols, :]
        Ft = nothing; GC.gc()
        t = @elapsed Fb = lu(Aof(K0b, K1b, ω)); push!(luSeconds, t)
        kω == 1 && (luFill = nnz(Fb.L) + nnz(Fb.U))
        U = Fb \ B
        synth[:, :, kω] .= U[recCols, :]
        resid = synth[:, :, kω] .- data[:, :, kω]
        rAdj = zeros(ComplexF64, 3NpF, length(srcIJ))
        rAdj[recCols, :] .= resid
        Λ = Fb' \ rAdj
        for s in eachindex(srcIJ)
            Gu = strains((uField(U[:, s], cc) for cc in 1:3)...)
            Gl = strains((conj.(λField(Λ[:, s], cc)) for cc in 1:3)...)
            for I in CartesianIndices(gμ)
                ee = 0.0im
                for a in 1:3, b in 1:3
                    ee += (Gl[a, b][I] + Gl[b, a][I]) * (Gu[a, b][I] + Gu[b, a][I]) / 4
                end
                gμ[I] -= real(2ee)
                gλ[I] -= real((Gl[1, 1][I] + Gl[2, 2][I] + Gl[3, 3][I]) * (Gu[1, 1][I] + Gu[2, 2][I] + Gu[3, 3][I]))
            end
        end
        Fb = nothing; GC.gc()
        @printf("  f = %.2f Hz: LU %.0f s + %.0f s, misfit %.3e\n", f, luSeconds[end-1], luSeconds[end], 0.5sum(abs2, resid))
    end
    χ0 = 0.5sum(abs2, synth .- data)
    # ln Vs at fixed Vp, ρ: δμ = 2μ δlnVs, δλ = −2δμ
    gVs = 2 .* μb .* (gμ .- 2 .* gλ)
    # precondition: physical cube only, mute 1 km next to the source / receiver faces, light smoothing
    mute = [physical(i) && physical(j) && physical(k) && FC.dx * min(k - zBot, zTop - k) >= 1e3 ? 1.0 : 0.0
            for i in 1:NF, j in 1:NF, k in 1:NF]
    gP = smooth3(gVs .* mute) .* mute
    direction = -gP ./ maximum(abs, gP)                   # δlnVs, max |.| = 1
    # line search: exact misfits with A(α) = background + α (∂A/∂lnVs) δ, linear in (λ, μ)
    δμ = 2 .* μb .* direction; δλ = -2 .* δμ
    δλQ, δμQ = qParts(δλ, δμ)
    K0d = assemble([zeroF, δλ .* scaleK, δμ .* scaleK], "K0dir")
    K1d = assemble([zeroF, δλQ .* scaleK, δμQ .* scaleK], "K1dir")
    alphas = [0.0, 0.05, 0.10, 0.15]
    χα = zeros(length(alphas)); χα[1] = χ0
    for (ka, α) in enumerate(alphas)
        ka == 1 && continue
        for (kω, f) in enumerate(FC.freqs)
            ω = 2π * f
            Fa = lu(Aof(K0b + α * K0d, K1b + α * K1d, ω))
            χα[ka] += 0.5sum(abs2, (Fa \ B)[recCols, :] .- data[:, :, kω])
            Fa = nothing; GC.gc()
        end
        @printf("  line search α = %.2f (max |δlnVs| = %.0f %%): misfit %.3e = %.1f %% of the initial\n", α, 100α, χα[ka], 100χα[ka] / χ0)
    end
    Dict{String,Any}("x" => xF, "y" => yF, "z" => zF, "nc" => nc, "sponge" => spgF, "anomaly" => anomaly,
        "gradient" => gP, "gradientRaw" => gVs, "direction" => direction, "alphas" => alphas, "misfits" => χα,
        "data" => data, "synth" => synth, "receivers" => recIJ, "sources" => srcIJ, "vs" => vs,
        "luSeconds" => luSeconds, "luFill" => luFill, "unknowns" => 3NpF, "nnzA" => nnz(K0b),
        "operatorSeconds" => tOps, "peakRSS_GB" => Sys.maxrss() / 2^30)
end
@printf("freq: %d unknowns, LU fill %.0f M entries (%.1f × nnz(A)), LU %.0f s on average, peak memory %.1f GB\n",
    freqResult["unknowns"], freqResult["luFill"] / 1e6, freqResult["luFill"] / freqResult["nnzA"],
    mean(freqResult["luSeconds"]), freqResult["peakRSS_GB"])
@printf("line search: misfit %s of the initial\n", join([@sprintf("%.0f%%", 100m / freqResult["misfits"][1]) for m in freqResult["misfits"]], " → "))

# ---------------------------------------------------------------- figures
let
r = freqResult
x, z = r["x"] ./ 1e3, r["z"] ./ 1e3
s, n = r["sponge"], r["nc"]
P = s+1:s+n
jMid = s + 1 + round(Int, (n - 1) * (0 - (-FC.half)) / (2FC.half))
kSlice = argmin(abs.(r["z"] .+ 8e3))
fig = Figure(size=(1500, 900))
Label(fig[0, 1:4], "Frequency domain ($(join(FC.freqs, ", ")) Hz), visco-elastic (Qμ = $(FC.Q.μ)), $(length(r["sources"])) sources: first FWI gradient for ln Vs"; fontsize=16)
for (col, (A, ttl, cm)) in enumerate(((r["anomaly"], "true δlnVs", :RdBu), (r["direction"], "−gradient (normalised)", :RdBu)))
    lim = maximum(abs, A[P, P, P]) + eps()
    ax = Axis(fig[1, col]; title="$ttl, E-W section y = 0", xlabel="x (km)", ylabel="z (km)", aspect=DataAspect())
    hm = heatmap!(ax, x[P], z[P], A[P, jMid, P]; colormap=cm, colorrange=(-lim, lim))
    Colorbar(fig[1, col][1, 2], hm)
    ax = Axis(fig[2, col]; title="$ttl, z = $(round(z[kSlice]; digits=1)) km", xlabel="x (km)", ylabel="y (km)", aspect=DataAspect())
    hm = heatmap!(ax, x[P], x[P], A[P, P, kSlice]; colormap=cm, colorrange=(-lim, lim))
    scatter!(ax, [x[i] for (i, j) in r["sources"]], [x[j] for (i, j) in r["sources"]]; marker=:star5, color=:black)
    Colorbar(fig[2, col][1, 2], hm)
end
ax = Axis(fig[1, 3]; title="line search along −g", xlabel="max |δlnVs| (%)", ylabel="misfit / initial")
scatterlines!(ax, 100 .* r["alphas"], r["misfits"] ./ r["misfits"][1])
ax = Axis(fig[2, 3]; title="bottom face (transmitted), $(FC.freqs[1]) Hz, centre source, u_z", xlabel="receiver (bottom face)", ylabel="Re u_z (m)")
nTop = length(r["receivers"])
kz = 2 * 2nTop                                  # offset of the z component in recCols
kb = kz + nTop                                  # bottom-face receivers
lines!(ax, 1:nTop, real.(r["data"][kb+1:kb+nTop, 5, 1]); label="data (with anomalies)")
lines!(ax, 1:nTop, real.(r["synth"][kb+1:kb+nTop, 5, 1]); label="initial model", linestyle=:dash)
lines!(ax, 1:nTop, real.(r["data"][kb+1:kb+nTop, 5, 1] .- r["synth"][kb+1:kb+nTop, 5, 1]); label="residual", color=:red)
axislegend(ax; position=:rb)
devSave(fig, "freq_fwi")
end
