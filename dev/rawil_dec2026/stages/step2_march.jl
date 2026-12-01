# dev/rawil_dec2026/stages/step2_march.jl
# Runs ONLY on a cache miss of step2_opt.jl; its last expression is the Dict saved.
#
# Predictor-corrector of src propagateLinearSystem(...; scheme=:predictor_corrector,
# predictor_mode=:lumped_future), written out as in Greenland / Japan Trench so
# that only the station columns (every step) and the rock top (every
# surfaceSampling) are stored and the source enters through its force columns only:
#   b = -L u_known + R_src f_src ;  u ← P⁻¹ b ;  repeat: u ← u + ω P⁻¹ (b - A u)

Np = preparedOPT.NpointsSpace
NF = preparedOPT.NField
Afuture = preparedOPT.A_unknown
Lknown = preparedOPT.L_known
timedPredictor = @timed prepareLumpedFuturePredictor(Afuture, preparedOPT)
lumpedPredictor = timedPredictor.value
@show extrema(lumpedPredictor.condition_estimates)

wholeLI = LinearIndices(preparedOPT.spaceShape)
padLower = CartesianIndex(Tuple(optPadding[1, :]))
toWhole(I::CartesianIndex{3}) = wholeLI[I + padLower]

# ---------------------------------------------------------------- moment-tensor source
# f_i(x, t) = -M0 Σ_j M_ij ∂_j g(x - x_s) Mt(t)  [N/m³], g Gaussian (σ = SOURCE_SIGMA_CELLS dx),
# each ∂_j g rescaled so that Σ_q (x_j - x_sj) ∂_j g ΔV = -1 exactly on the nodes.
σs = SOURCE_SIGMA_CELLS * dx
srcRadius = max(SOURCE_RADIUS_SIGMAS * σs, 1.5dx)
ΔV = dx^3
srcIdx = CartesianIndex{3}[]
for k in 1:Nz, j in 1:Ny, i in 1:Nx
    (xBox[i] - xs)^2 + (yBox[j] - ys)^2 + (zBox[k] - zs)^2 <= srcRadius^2 && push!(srcIdx, CartesianIndex(i, j, k))
end
nSrc = length(srcIdx)
all(materialFS[I] for I in srcIdx) || @warn "some source nodes are in the air"
offsets = [(xBox[I[1]] - xs, yBox[I[2]] - ys, zBox[I[3]] - zs) for I in srcIdx]
gauss = [exp(-(o[1]^2 + o[2]^2 + o[3]^2) / (2σs^2)) / ((2π)^1.5 * σs^3) for o in offsets]
Dg = [-offsets[q][j] / σs^2 * gauss[q] for q in 1:nSrc, j in 1:3]          # ∂_j g, 1/m⁴
for j in 1:3
    firstMoment = sum(offsets[q][j] * Dg[q, j] for q in 1:nSrc) * ΔV
    Dg[:, j] .*= -1 / firstMoment
end
# discrete moment of the force system: Σ_q (x_k - x_sk) f_i ΔV should be M0 M_ik
firstMoments = [sum(offsets[q][k] * Dg[q, j] for q in 1:nSrc) * ΔV for j in 1:3, k in 1:3]   # ≈ -I
momentDiscrete = -Mten * firstMoments
momentError = maximum(abs, momentDiscrete .- Mten)
@printf("source: %d nodes within %.2f km (σ = %.2f km), discrete moment error %.1e (relative to M0)\n",
    nSrc, srcRadius / 1e3, σs / 1e3, momentError)
srcLin = [toWhole(I) for I in srcIdx]
NFP, NFF = preparedOPT.NforcePoints, preparedOPT.NForceField
srcColumns = [srcLin[q] + (c - 1) * NFP + (s - 1) * NFP * NFF for q in 1:nSrc, c in 1:3, s in 1:3]
Rsrc = preparedOPT.R_force[:, vec(srcColumns)]                    # node fastest, then c, then s
# force density f [N/m³] in the scaled PDE: f' = f Δt² / ρ0  [m]
srcPattern = [-M0 * sum(Mten[c, j] * Dg[q, j] for j in 1:3) * dtOPT^2 / rho0 for q in 1:nSrc, c in 1:3]
forceValues = zeros(nSrc, 3, 3)

# ---------------------------------------------------------------- outputs
stationLinear = [[(toWhole(CartesianIndex(i, j, topRock[i, j])), w) for (i, j, w) in stationColumns[s]] for s in 1:nStations]
surfaceLinear = [toWhole(CartesianIndex(i, j, topRock[i, j])) for i in 1:Nx, j in 1:Ny]
stationOut = zeros(optSteps + 1, 3, nStations)         # row 1 = t = 0
nSurf = optSteps ÷ surfaceStride + 1
surfaceOut = zeros(Float32, 3, Nx, Ny, nSurf)
surfTimesOut = zeros(nSurf)
iSurf = 1

knownField = zeros(Np, NF, 2)            # (point, field, slot): slot 2 = newest
u = zeros(Np * NF)                       # column = point + Np (field-1)
rhs = zeros(size(Afuture, 1))
residual = similar(rhs)
correction = similar(u)
iterationsPerStep = zeros(Int, optSteps)
residualPerStep = zeros(optSteps)
stoppedEarly = false
lastStep = optSteps
progressStride = max(1, optSteps ÷ 25)
marchStart = time()

for n in 1:optSteps
    # f at t = (n-2)Δt, (n-1)Δt, nΔt for the solve of u(nΔt) (Kirishima convention)
    for s in 1:3
        forceValues[:, :, s] .= srcPattern .* momentAt((n - 3 + s) * dtOPT)
    end
    mul!(rhs, Lknown, vec(knownField), -1.0, 0.0)
    mul!(rhs, Rsrc, vec(forceValues), 1.0, 1.0)
    applyLumpedFuturePredictor!(u, lumpedPredictor, rhs)
    rhsNorm = max(norm(rhs), eps())
    used = 0
    for it in 1:optCorrectorIterations
        mul!(residual, Afuture, u)
        residual .= rhs .- residual
        norm(residual) / rhsNorm <= optCorrectorTolerance && break
        applyLumpedFuturePredictor!(correction, lumpedPredictor, residual)
        u .+= optCorrectorRelaxation .* correction
        used = it
    end
    mul!(residual, Afuture, u)
    residual .= rhs .- residual
    iterationsPerStep[n] = used
    residualPerStep[n] = norm(residual) / rhsNorm

    amplitude = maximum(abs, u)
    if !isfinite(amplitude) || amplitude > blowupLimit
        @warn "stopping: displacement blew up" n amplitude
        global stoppedEarly = true
        global lastStep = n - 1
        break
    end
    knownField[:, :, 1] .= @view knownField[:, :, 2]
    knownField[:, :, 2] .= reshape(u, Np, NF)
    for s in 1:nStations, c in 1:3
        stationOut[n+1, c, s] = sum(w * u[p + (c - 1) * Np] for (p, w) in stationLinear[s])
    end
    if n % surfaceStride == 0
        global iSurf += 1
        surfTimesOut[iSurf] = n * dtOPT
        for j in 1:Ny, i in 1:Nx, c in 1:3
            surfaceOut[c, i, j, iSurf] = u[surfaceLinear[i, j] + (c - 1) * Np]
        end
    end
    if n % progressStride == 0 || n == optSteps
        elapsed = time() - marchStart
        @printf("  step %6d / %d  t = %5.1f s  max|u| = %.2e m  P-C it %d res %.1e  (%.0f s, ETA %.0f s)\n",
            n, optSteps, n * dtOPT, amplitude, used, residualPerStep[n], elapsed,
            elapsed / n * (optSteps - n))
    end
end
marchTime = time() - marchStart

Dict{String,Any}(
    "stationTimes" => collect(0:lastStep) .* dtOPT,
    "stationU" => stationOut[1:lastStep+1, :, :],
    "stationNames" => stationNames,
    "surfaceTimes" => surfTimesOut[1:iSurf], "surfaceU" => surfaceOut[:, :, :, 1:iSurf],
    "rawDt" => dtOPT, "rho0" => rho0,
    "sourceNodes" => nSrc, "momentError" => momentError,
    "pcDiagnostics" => (iterations=iterationsPerStep[1:max(lastStep, 1)],
                        residuals=residualPerStep[1:max(lastStep, 1)]),
    "stoppedEarly" => stoppedEarly,
    "timings" => merge(operatorTimings, (predictor=timedPredictor.time, march=marchTime)),
    "wholeShape" => preparedOPT.spaceShape,
    "peakRSS_GB" => Sys.maxrss() / 2^30,
)
