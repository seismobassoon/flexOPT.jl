# dev/japanTrench_nov2026/stages/f_solve.jl
# Frequency-domain plane wave, cached with myProduceOrLoad (spectra at the rock
# top and on the E-W / N-S sections). On a miss: f_ops.jl (operators), then for
# every f_k = k/window, k = 1..fmax·window:
#   ω̃ = 2π f_k - iω_I,  A = K0 + c(ω) K1 - ω̃² M + iω̃ Mg  (air rows: identity)
#   F = sheet force of planewave_sheet.jl with r(t - t0 - τ) -> R(ω̃) e^{-iω̃(t0+τ)}
#   u = A \ (R F)   (sparse LU, UMFPACK)
# Fourier convention e^{iωt}: u(t) = e^{ω_I t} 2Δf Re Σ_k U(ω̃_k) e^{iω_k t} (f_series.jl).

freqUseQ = @isdefined(freqUseQOverride) ? freqUseQOverride : FREQ.useQ
nFreq = floor(Int, FREQ.fmax * FREQ.window)
freqList = collect(1:nFreq) ./ FREQ.window
ωI = log(FREQ.dampingFactor) / FREQ.window
include(joinpath(JAPANTRENCH_STAGES, "planewave_sheet.jl"))

freqCacheParams = Dict{String,Any}(
    "stage" => "fsol",
    "codeVersion" => CODE_VERSION["fsol"],
    "modelHash" => modelHash,
    "case" => japanTrenchCase,
    "vsMinSolid" => VS_MIN_SOLID,
    "oceanLoad" => string(OCEAN_LOAD),
    "planeWave" => merge(PLANE_WAVE, (type=string(PLANE_WAVE.type),)),
    "freq" => merge(FREQ, (useQ=freqUseQ,)),
    "sponge" => spongeCells,
    "outputs" => (ic=ic, jc=jc),
)
freqPrefix = "fsol_$(japanTrenchCase)"
FREQ.window < duration + 2PLANE_WAVE.period &&
    @warn "frequency window $(FREQ.window) s is barely longer than the wanted traces ($(duration) s): expect wrap-around"
devRedo!("fsol", freqCacheParams, JAPANTRENCH_CACHE_DIR, freqPrefix)
freqCacheFile = devCacheFile(freqCacheParams, JAPANTRENCH_CACHE_DIR, freqPrefix)
println("frequency cache: ", freqCacheFile, isfile(freqCacheFile) ? "  (hit)" : "  (miss -> computing)")
@printf("%d frequencies %.4f-%.4f Hz (Δf = 1/%.0f s), ω_I = %.4f 1/s, Q %s\n",
    nFreq, first(freqList), last(freqList), FREQ.window, ωI, freqUseQ ? "on" : "off")

"Fourier transform ∫ r(t) e^{-iωt} dt of the Ricker r(t) = (1 - 2π²fp²t²) e^{-π²fp²t²}, at complex ω."
rickerSpectrum(ω, fp) = (f = ω / 2π; 2 / sqrt(π) * f^2 / fp^3 * exp(-(f / fp)^2))

freqResult = myProduceOrLoad(freqCacheParams, JAPANTRENCH_CACHE_DIR, freqPrefix) do cfg
    include(joinpath(JAPANTRENCH_STAGES, "f_ops.jl"))
    # globals created by that include are newer than this closure (Julia ≥ 1.12 world age):
    # read them in the latest world
    freqOps, rho0F, timedFreqOps = Base.invokelatest(() -> (Main.freqOps, Main.rho0F, Main.timedFreqOps))
    K0, M, Mg, Rf = freqOps["K0"], freqOps["M"], freqOps["Mg"], freqOps["R"]
    K1 = freqUseQ ? freqOps["K1"] : nothing
    Np = NxE * NyE * NzE

    # air rows -> identity after summing the operators
    airPoints = findall(vec(.!solidE))
    airRows = [c + 3(p - 1) for p in airPoints for c in 1:3]
    airCols = [p + Np * (c - 1) for p in airPoints for c in 1:3]
    keepRows = ones(3Np); keepRows[airRows] .= 0.0
    Dkeep = Diagonal(keepRows)
    Pin = sparse(airRows, airCols, ones(ComplexF64, length(airRows)), 3Np, 3Np)

    # sheet on the frequency grid (same taper as the time-domain run unless sheetInSponge)
    sheetInner, sheetOuter = FREQ.sheetInSponge ?
        (BOX_HALF_WIDTH, BOX_HALF_WIDTH + spg * dx) : (BOX_HALF_WIDTH - PLANE_WAVE.taper, BOX_HALF_WIDTH)
    sg = planeWaveSheet(xE, yE, zE, solidE,
        padToFreqGrid(PLANE_WAVE.type === :P ? VpModel : VsModel), PLANE_WAVE;
        inner=sheetInner, outer=sheetOuter, dx=dx, halfWidth=BOX_HALF_WIDTH)
    sheetLinE = [LIE[I] for I in sg.idx]
    @printf("sheet: %d nodes at z = %.1f km, p = %.4f s/km (%.0f°), delays %.1f-%.1f s\n",
        length(sheetLinE), sg.z0 / 1e3, sg.p * 1e3, sg.incidence, extrema(sg.Tau)...)
    forceScale = PLANE_WAVE.amplitude / rho0F            # f' = f / ρ0
    ax, ay, az = sg.polar

    surfLinE = [freqLinear(i, j, topRock[i, j]) for i in 1:Nx, j in 1:Ny]
    ewLinE = [freqLinear(i, jc, k) for i in 1:Nx, k in 1:Nz]
    nsLinE = [freqLinear(ic, j, k) for j in 1:Ny, k in 1:Nz]
    specSurface = zeros(ComplexF32, 3, Nx, Ny, nFreq)
    specEW = zeros(ComplexF32, 3, Nx, Nz, nFreq)
    specNS = zeros(ComplexF32, 3, Ny, Nz, nFreq)
    Fvec = zeros(ComplexF64, 3Np)
    residuals = zeros(nFreq)
    secondsPerFreq = zeros(nFreq)
    solveStart = time()
    for (kf, f) in enumerate(freqList)
        tf = time()
        ω = 2π * f
        ω̃ = ω - im * ωI
        A = K0 + (-ω̃^2) * M + (im * ω̃) * Mg
        freqUseQ && (A = A + ((2 / π) * log(ω / (2π * FREQ.fRef)) + im) * K1)
        A = Dkeep * A + Pin
        spec = forceScale * rickerSpectrum(ω̃, sg.fPeak)
        fill!(Fvec, 0)
        for (q, lin) in enumerate(sheetLinE)
            phase = spec * exp(-im * ω̃ * (sg.t0 + sg.Tau[q]))
            gx = (sg.Wx[q] - im * ω̃ * sg.px * sg.W[q]) * phase      # ∇m / M
            gy = (sg.Wy[q] - im * ω̃ * sg.py * sg.W[q]) * phase
            gz = sg.Wz[q] * phase
            fx, fy, fz = sg.isP ? (-gx, -gy, -gz) :
                (gy * az - gz * ay, gz * ax - gx * az, gx * ay - gy * ax)
            Fvec[lin] = fx
            Fvec[lin+Np] = fy
            Fvec[lin+2Np] = fz
        end
        b = Rf * Fvec
        factor = lu(A)
        u = factor \ b
        residuals[kf] = norm(A * u - b) / max(norm(b), eps())
        for j in 1:Ny, i in 1:Nx, c in 1:3
            specSurface[c, i, j, kf] = u[surfLinE[i, j]+Np*(c-1)]
        end
        for k in 1:Nz, c in 1:3
            for i in 1:Nx
                specEW[c, i, k, kf] = u[ewLinE[i, k]+Np*(c-1)]
            end
            for j in 1:Ny
                specNS[c, j, k, kf] = u[nsLinE[j, k]+Np*(c-1)]
            end
        end
        factor = nothing; A = nothing
        GC.gc()
        secondsPerFreq[kf] = time() - tf
        elapsed = time() - solveStart
        @printf("  f %3d / %d  %.4f Hz (%5.1f s)  max|u_top| = %.2e  residual %.1e  (%.0f s, ETA %.0f s)\n",
            kf, nFreq, f, 1 / f, maximum(abs, @view specSurface[:, :, :, kf]), residuals[kf],
            secondsPerFreq[kf], elapsed / kf * (nFreq - kf))
    end
    Dict{String,Any}(
        "freqs" => freqList, "omegaI" => ωI, "window" => FREQ.window, "useQ" => freqUseQ,
        "specSurface" => specSurface, "specEW" => specEW, "specNS" => specNS,
        "sheet" => (z0=sg.z0, sigma=sg.sigma, vRef=sg.vRef, p=sg.p, t0=sg.t0, eh=sg.eh,
                    incidence=sg.incidence, sRef=sg.sRef, nodes=length(sheetLinE)),
        "rho0" => rho0F, "unknowns" => 3Np, "residuals" => residuals,
        "timings" => (operators=timedFreqOps.time, perFrequency=secondsPerFreq),
    )
end
@printf("frequency run: %d unknowns, LU residuals ≤ %.1e, %.0f s per frequency on average\n",
    freqResult["unknowns"], maximum(freqResult["residuals"]), sum(freqResult["timings"].perFrequency) / nFreq)
