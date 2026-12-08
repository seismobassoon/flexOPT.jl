# dev/rawil_dec2026/stages/freq.jl -- Rawil in the FREQUENCY domain with the cut-cell / zigzag free surface
#
#   A(ω̃) u = R F(ω̃),  A = K - ω̃² M + i ω̃ Mg,  ω̃ = 2π f_k - i ω_I,  f_k = k / window, k = 0..fmax·window
# helpers/cutCellElasticFreq3D.jl (equation with a dummy time coordinate, cut / zigzag rows of
# dev/cutCells, condensation). Absorbing: a sponge (mass damping γ(d) = γ0 (d/L)², as
# dev/japanTrench_nov2026 f_solve) in SPONGE cells outside the box on the four sides and below,
# the model extended by its edge values. Source: the same point moment tensor as step2 (Gaussian on
# the nodes, exact discrete moments, no net force), spectrum of Mt(t) = ∫ stf at complex ω̃.
# One sparse LU (UMFPACK) per frequency; spectra at the stations only, then
#   v(t) = e^{ω_I t} Δf Re[ V_0 + 2 Σ_{k≥1} V_k e^{i ω_k t} ],  V = i ω̃ U,  cosine taper fTaper..fmax.
# Elastic (no Q), as the time-domain runs and SPECFEM3D. ENV RAWIL_FREQ_CHECK=1: recipe, operators
# and the cut-cell self-checks only (minutes), to see first that the frequency rows are consistent.

FQ = FREQ_RAWIL
P = FQ.spongeCells
Nwhole = (Nx + 2P, Ny + 2P, Nz + P)
xw = [xBox[1] + (i - 1 - P) * dx for i in 1:Nwhole[1]]
yw = [yBox[1] + (j - 1 - P) * dx for j in 1:Nwhole[2]]
zw = [zBox[1] + (k - 1 - P) * dx for k in 1:Nwhole[3]]
clampModel(I) = CartesianIndex(clamp(I[1] - P, 1, Nx), clamp(I[2] - P, 1, Ny), clamp(I[3] - P, 1, Nz))
LIw = LinearIndices(Nwhole)
nFreq = floor(Int, FQ.fmax * FQ.window)
ωI = log(FQ.dampingFactor) / FQ.window
freqCheck = get(ENV, "RAWIL_FREQ_CHECK", "0") == "1"
@printf("frequency domain %s: whole grid %s (%.2f M points, sponge %d cells = %.0f km), %d + 1 frequencies to %.3f Hz, window %.0f s, ω_I = %.4f 1/s\n",
    rawilLabel, string(Nwhole), prod(Nwhole) / 1e6, P, P * dx / 1e3, nFreq, FQ.fmax, FQ.window, ωI)

# ---------------------------------------------------------------- moment-tensor source (as step2, exact moments)
σs = SOURCE_SIGMA_CELLS * dx
srcRadius = max(SOURCE_RADIUS_SIGMAS * σs, 1.5dx)
srcIdx = [I for I in CartesianIndices(Nwhole) if (xw[I[1]] - xs)^2 + (yw[I[2]] - ys)^2 + (zw[I[3]] - zs)^2 <= srcRadius^2]
nSrc = length(srcIdx)
ΔV = dx^3
offsets = [(xw[I[1]] - xs, yw[I[2]] - ys, zw[I[3]] - zs) for I in srcIdx]
gauss = [exp(-(o[1]^2 + o[2]^2 + o[3]^2) / (2σs^2)) / ((2π)^1.5 * σs^3) for o in offsets]
Dg = [-offsets[q][j] / σs^2 * gauss[q] for q in 1:nSrc, j in 1:3]
momentConstraints = vcat(ones(1, nSrc), [offsets[q][k] for k in 1:3, q in 1:nSrc]) .* ΔV
for j in 1:3
    target = [0.0, (k == j ? -1.0 : 0.0 for k in 1:3)...]
    Dg[:, j] .+= momentConstraints' * ((momentConstraints * momentConstraints') \ (target .- momentConstraints * Dg[:, j]))
end
rho0 = median(rhoSI[materialFS])
srcForce = [-M0 * sum(Mten[c, j] * Dg[q, j] for j in 1:3) / rho0 for q in 1:nSrc, c in 1:3]   # f/ρ0 per unit Mt
@printf("source: %d nodes, net force %.1e M0/m, moment error %.1e\n", nSrc,
    maximum(abs, [sum(srcForce[:, c]) * ΔV * rho0 / M0 for c in 1:3]),
    maximum(abs, -Mten * [sum(offsets[q][k] * Dg[q, j] for q in 1:nSrc) * ΔV for j in 1:3, k in 1:3] .- Mten))
srcCols = [LIw[srcIdx[q]] + (c - 1) * prod(Nwhole) for q in 1:nSrc for c in 1:3]   # one time level: s = 1
srcVal = [srcForce[q, c] for q in 1:nSrc for c in 1:3]
selfCheckNode = srcIdx[argmin([sum(abs2, o) for o in offsets])]

freqParams = Dict{String,Any}(
    "stage" => "freq", "codeVersion" => CODE_VERSION["freq"], "modelHash" => modelHash,
    "topographyHash" => string(hash(topoKm); base=16), "case" => rawilTag, "geometry" => string(GEOMETRY),
    "scheme" => OPT_SCHEME, "freq" => FQ, "source" => (sigmaCells=SOURCE_SIGMA_CELLS, M=Tuple(mt), M0=M0,
        stfHash=string(hash(stfV); base=16)), "stations" => string(hash((stationNames, stationE, stationN)); base=16),
    "cpuRecipe" => get(ENV, "FLEXOPT_CPU_RECIPE", "0"))
freqPrefix = "freq_$(rawilLabel)"
devRedo!("freq", freqParams, RAWIL_CACHE_DIR, freqPrefix)
freqFile = devCacheFile(freqParams, RAWIL_CACHE_DIR, freqPrefix)
println("frequency cache: ", freqFile, isfile(freqFile) ? "  (hit)" : "  (miss -> computing)")

function rawilFreqBuild(checkOnly)
    setup = cutCellFreq3DSetup(; scheme=OPT_SCHEME)
    vpSI, vsSI = vpOp .* 1e3, vsOp .* 1e3
    modulus = 1 / (rho0 * dx^2)
    rhoW = [rhoOp[clampModel(I)] / rho0 for I in CartesianIndices(Nwhole)]
    lamW = [(rhoOp[clampModel(I)] * (vpSI[clampModel(I)]^2 - 2vsSI[clampModel(I)]^2)) * modulus for I in CartesianIndices(Nwhole)]
    muW = [(rhoOp[clampModel(I)] * vsSI[clampModel(I)]^2) * modulus for I in CartesianIndices(Nwhole)]
    L = P * dx
    γ0 = 3 * vpMaximum * 1e3 * log(1 / FQ.spongeR) / (2L)
    γW = [begin
        e = (max(0, 1 + P - I[1], I[1] - P - Nx), max(0, 1 + P - I[2], I[2] - P - Ny), max(0, 1 + P - I[3]))
        d = dx * sqrt(sum(abs2, e))
        γ0 * min(d / L, 1.0)^2
    end for I in CartesianIndices(Nwhole)]
    zeroW = zeros(Nwhole)
    models = Dict("K" => [zeroW, lamW, muW], "M" => [rhoW, zeroW, zeroW], "Mg" => [rhoW .* γW, zeroW, zeroW])
    surfaceWhole = [surfaceAt(xKm[1] + xw[i] / 1e3, yKm[1] + yw[j] / 1e3) * 1e3 for i in 1:Nwhole[1], j in 1:Nwhole[2]]
    φWhole = [zw[k] - surfaceWhole[i, j] for i in 1:Nwhole[1], j in 1:Nwhole[2], k in 1:Nwhole[3]]
    ls = flexOPT.CutLevelSet(φWhole, (xw, yw, zw))
    all(φWhole[I] < 0 for I in srcIdx) || error("the source touches the void")
    cutCellFreq3DSystem(setup, models, ls; geometry=GEOMETRY, selfCheckNode=selfCheckNode,
        sourceColumns=srcCols, labelPrefix="rawilFreq_$(rawilTag)_$(OPT_SCHEME)", checkOnly=checkOnly)
end

if freqCheck
    chk = rawilFreqBuild(true)
    println("RAWIL_FREQ_CHECK: frequency recipe and cut-cell self-checks passed: ", chk.checks)
else
    freqResult = myProduceOrLoad(freqParams, RAWIL_CACHE_DIR, freqPrefix) do cfg
        sys = rawilFreqBuild(false)
        # stations on the true surface (as step2_march.jl)
        usable(I) = checkbounds(Bool, sys.solid, I) && (sys.solid[I] || I in sys.extended)
        nodesW = Vector{Tuple{Vector{Int},Vector{Float64}}}(undef, nStations)
        for s in 1:nStations
            p = ((stationE[s] - xKm[1]) * 1e3, (stationN[s] - yKm[1]) * 1e3, stationElevationKm[s] * 1e3)
            for shift in 0:16
                nodes, w = cutCell3DTrilinear(xw, yw, zw, (p[1], p[2], p[3] - shift * dx / 8))
                if all(usable, nodes)
                    nodesW[s] = ([LIw[I] for I in nodes], w); break
                end
                shift == 16 && error("station $(stationNames[s]): no usable nodes")
            end
        end
        # spectrum of Mt(t) at complex ω̃: ∫0^T Mt e^{-iω̃t} dt + Mt(T) e^{-iω̃T} / (iω̃)
        function momentSpectrum(ω̃)
            acc = zero(ComplexF64)
            for k in 2:length(stfT)
                a = momentFraction[k-1] * exp(-im * ω̃ * stfT[k-1]); b = momentFraction[k] * exp(-im * ω̃ * stfT[k])
                acc += 0.5 * (a + b) * (stfT[k] - stfT[k-1])
            end
            acc + momentFraction[end] * exp(-im * ω̃ * stfT[end]) / (im * ω̃)
        end
        NP = sys.NP
        Ust = zeros(ComplexF64, nFreq + 1, 3, nStations)
        ωs = [2π * k / FQ.window - im * ωI for k in 0:nFreq]
        tLU = 0.0
        for (k, ω̃) in enumerate(ωs)
            A = sys.K .- ω̃^2 .* sys.M .+ (im * ω̃) .* sys.Mg
            b = sys.Rsrc * (srcVal .* momentSpectrum(ω̃))
            t1 = @elapsed ur = lu(A) \ b
            tLU += t1
            u = sys.E * ur
            for s in 1:nStations, c in 1:3
                lps, w = nodesW[s]
                Ust[k, c, s] = sum(w[q] * u[lps[q] + (c - 1) * NP] for q in eachindex(lps))
            end
            @printf("  f = %.4f Hz: LU + solve %.0f s, max RSS %.1f GB\n", real(ω̃) / 2π, t1, Sys.maxrss() / 2^30)
        end
        Dict{String,Any}("omega" => ωs, "Ustation" => Ust, "stationNames" => stationNames,
            "freeSurface" => sys.stats, "selfChecks" => sys.checks, "luTime" => tLU, "peakRSS_GB" => Sys.maxrss() / 2^30)
    end
    # ---- back to time: velocity at the stations every OUTPUT_DT
    ωs, Ust = freqResult["omega"], freqResult["Ustation"]
    fk = real.(ωs) ./ 2π
    taper = [f <= FQ.fTaper ? 1.0 : f >= FQ.fmax ? 0.0 : cos(π / 2 * (f - FQ.fTaper) / (FQ.fmax - FQ.fTaper))^2 for f in fk]
    tOut = collect(0:OUTPUT_DT:duration + 1e-9)
    vOut = zeros(length(tOut), 3, nStations)
    Δf = 1 / FQ.window
    for s in 1:nStations, c in 1:3
        V = (im .* ωs) .* Ust[:, c, s] .* taper
        for (it, τ) in enumerate(tOut)
            acc = V[1]
            for k in 2:length(ωs)
                acc += 2V[k] * exp(im * real(ωs[k]) * τ)
            end
            vOut[it, c, s] = exp(ωI * τ) * Δf * real(acc)
        end
    end
    trDir = joinpath(DEV_OUTPUT_DIR[], DEV_STEP[], "traces")
    mkpath(trDir)
    write(joinpath(trDir, "time.f64"), tOut); write(joinpath(trDir, "velocity.f64"), vOut)
    open(io -> foreach(n -> println(io, n), stationNames), joinpath(trDir, "names.txt"), "w")
    open(io -> println(io, join(size(vOut), " ")), joinpath(trDir, "shape.txt"), "w")
    open(joinpath(trDir, "run_info.txt"), "w") do io
        println(io, "frequency domain, $(OPT_SCHEME) $(GEOMETRY), $(rawilTag), dx = $dxKm km, $(length(ωs)) frequencies to $(FQ.fmax) Hz, window $(FQ.window) s, sponge $(P) cells")
        println(io, "self-checks: ", freqResult["selfChecks"], "; LU time ", round(freqResult["luTime"]), " s; peak memory ", round(freqResult["peakRSS_GB"]; digits=1), " GB")
    end
    println("frequency-domain traces -> ", trDir, @sprintf("  (peak |v| = %.3e m/s)", maximum(abs, vOut)))
end
