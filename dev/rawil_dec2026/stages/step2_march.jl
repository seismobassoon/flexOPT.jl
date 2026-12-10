# dev/rawil_dec2026/stages/step2_march.jl
# Runs ONLY on a cache miss of step2_opt.jl; its last expression is the Dict saved.
# March of dev/cutCells/run3D.jl (helpers/cutCell3DMarch): BiCGStab 1e-10 per step.

# ---------------------------------------------------------------- moment-tensor source
# f_i(x, t) = -M0 Σ_j M_ij ∂_j g(x - x_s) Mt(t)  [N/m³], g Gaussian (σ = SOURCE_SIGMA_CELLS dx),
# each ∂_j g rescaled so that Σ_q (x_j - x_sj) ∂_j g ΔV = -1 exactly on the nodes.
ΔV = dx^3
nSrc = length(srcIdx)
offsets = [(xw[I[1]] - xs, yw[I[2]] - ys, zw[I[3]] - zs) for I in srcIdx]
gauss = [exp(-(o[1]^2 + o[2]^2 + o[3]^2) / (2σs^2)) / ((2π)^1.5 * σs^3) for o in offsets]
Dg = [-offsets[q][j] / σs^2 * gauss[q] for q in 1:nSrc, j in 1:3]          # ∂_j g, 1/m⁴
for j in 1:3
    firstMoment = sum(offsets[q][j] * Dg[q, j] for q in 1:nSrc) * ΔV
    Dg[:, j] .*= -1 / firstMoment
end
# Exact discrete moments (8 Dec 2026): project each ∂_j g onto Σ_q D ΔV = 0 (no net force) and
# Σ_q (x_k - x_sk) D ΔV = -δ_jk (exact moment, no cross terms). On the 2 km grid the 15-node
# Gaussian (σ = 1 km, source off the nodes) left a net force of 4e-5 M0/m along x: at 15-20 km
# its near field is ~0.7× the moment's (wrong v_x), and with Mt(t) → 1 it stays on as a constant
# load (long-period drift and ringing at 20-40 s). Found against SPECFEM3D on the same medium.
momentConstraints = vcat(ones(1, nSrc), [offsets[q][k] for k in 1:3, q in 1:nSrc]) .* ΔV   # 4 × nSrc
for j in 1:3
    target = [0.0, (k == j ? -1.0 : 0.0 for k in 1:3)...]
    Dg[:, j] .+= momentConstraints' * ((momentConstraints * momentConstraints') \ (target .- momentConstraints * Dg[:, j]))
end
firstMoments = [sum(offsets[q][k] * Dg[q, j] for q in 1:nSrc) * ΔV for j in 1:3, k in 1:3]   # ≈ -I
momentError = maximum(abs, -Mten * firstMoments .- Mten)
netForce = maximum(abs, [sum(-sum(Mten[c, j] * Dg[q, j] for j in 1:3) for q in 1:nSrc) * ΔV for c in 1:3])
@printf("source: %d nodes within %.2f km (σ = %.2f km), discrete moment error %.1e, net force %.1e M0/m\n",
    nSrc, srcRadius / 1e3, σs / 1e3, momentError, netForce)
# force density f [N/m³] in the scaled PDE: f' = f Δt² / ρ0  [m]
srcPattern = [-M0 * sum(Mten[c, j] * Dg[q, j] for j in 1:3) * dtOPT^2 / rho0 for q in 1:nSrc, c in 1:3]
srcVal = [srcPattern[srcNode[m], srcComp[m]] for m in eachindex(srcCols)]
function rawilForce!(fvals, n)
    @inbounds for m in eachindex(fvals)       # f at t = (n-2)Δt, (n-1)Δt, nΔt for the solve of u(nΔt)
        fvals[m] = srcVal[m] * sourceTimeAt((n - 3 + srcSlot[m]) * dtOPT)
    end
    fvals
end

# ---------------------------------------------------------------- stations: on the true surface
# trilinear on the 8 surrounding nodes of the full field (material or extended void nodes,
# whose values are the extension of the material ones); moved down by dx/8 steps until no
# pinned void node is used.
NP = sys.NP
usable(I) = checkbounds(Bool, sys.solid, I) && (sys.solid[I] || I in sys.extended)
stationNodes = Vector{Tuple{Vector{Int},Vector{Float64}}}(undef, nStations)
stationDepthShift = zeros(nStations)
for s in 1:nStations
    xS = (stationE[s] - xKm[1]) * 1e3; yS = (stationN[s] - yKm[1]) * 1e3
    zS = stationElevationKm[s] * 1e3
    for shift in 0:16
        nodes, w = cutCell3DTrilinear(xw, yw, zw, (xS, yS, zS - shift * dx / 8))
        if all(usable, nodes)
            stationNodes[s] = ([LIw[I] for I in nodes], w)
            stationDepthShift[s] = shift * dx / 8
            break
        end
        shift == 16 && error("station $(stationNames[s]): no usable nodes within 2 dx below the surface")
    end
end
@printf("stations: %d on the surface; %d moved down (max %.0f m) to avoid pinned void nodes\n",
    nStations, count(>(0), stationDepthShift), maximum(stationDepthShift))

# ---------------------------------------------------------------- outputs and march
optSteps_ = optSteps
stationOut = zeros(optSteps_ + 1, 3, nStations)         # row 1 = t = 0
surfStride = max(1, round(Int, surfaceSampling / dtOPT))
topWhole = [findlast(k -> sys.solid[i+P, j+P, k], 1:Nwhole[3]) for i in 1:Nx, j in 1:Ny]
surfaceLinear = [LIw[i+P, j+P, topWhole[i, j]] for i in 1:Nx, j in 1:Ny]
nSurf = optSteps_ ÷ surfStride + 1
surfaceOut = zeros(Float32, 3, Nx, Ny, nSurf)
surfTimesOut = zeros(nSurf)
surfCounter = Ref(1)
function rawilRecord!(u, n)
    @inbounds for s in 1:nStations, c in 1:3
        lps, w = stationNodes[s]
        acc = 0.0
        for q in eachindex(lps)
            acc += w[q] * u[lps[q] + (c - 1) * NP]
        end
        stationOut[n+1, c, s] = acc
    end
    if n % surfStride == 0
        surfCounter[] += 1
        k = surfCounter[]
        surfTimesOut[k] = n * dtOPT
        @inbounds for j in 1:Ny, i in 1:Nx, c in 1:3
            surfaceOut[c, i, j, k] = u[surfaceLinear[i, j] + (c - 1) * NP]
        end
    end
    nothing
end
# velocity sponge (RAWIL_SPONGE = velocity): padding nodes and their per-step factor G = exp(-d·dist²)
sponge = nothing
if SPONGE_KIND == "velocity"
    spIdx = Int[]; spG = Float64[]
    for I in CartesianIndices(Nwhole)
        Im = I - padLower
        d2 = sum(max(0, 1 - Im[d], Im[d] - (Nx, Ny, Nz)[d])^2 for d in 1:3)
        d2 > 0 && (push!(spIdx, LIw[I]); push!(spG, exp(-cerjanDamping * d2)))
    end
    sponge = (idx=spIdx, G=spG)
    @printf("velocity sponge: %d padding nodes, G from %.4f to %.4f per step\n", length(spIdx), maximum(spG), minimum(spG))
end
march = cutCell3DMarch(sys, optSteps_, dtOPT; forceValues! = rawilForce!, onStep! = rawilRecord!,
    tol=solverTolerance, maxit=solverMaxIterations, sponge=sponge)
lastStep = march.lastStep

Dict{String,Any}(
    "stationTimes" => collect(0:lastStep) .* dtOPT,
    "stationU" => stationOut[1:lastStep+1, :, :],
    "stationNames" => stationNames, "stationDepthShift" => stationDepthShift,
    "surfaceTimes" => surfTimesOut[1:surfCounter[]], "surfaceU" => surfaceOut[:, :, :, 1:surfCounter[]],
    "rawDt" => dtOPT, "rho0" => rho0, "geometry" => string(GEOMETRY), "scheme" => OPT_SCHEME,
    "sourceNodes" => nSrc, "momentError" => momentError, "netForce" => netForce,
    "freeSurface" => sys.stats,
    "solver" => (iterations=march.iterations, residuals=march.residuals),
    "stoppedEarly" => march.stopped,
    "timings" => merge(operatorTimings, (march=march.marchTime,)),
    "wholeShape" => Nwhole,
    "peakRSS_GB" => Sys.maxrss() / 2^30,
)
