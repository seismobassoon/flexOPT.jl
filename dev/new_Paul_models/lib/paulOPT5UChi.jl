# dev/new_Paul_models/lib/paulOPT5UChi.jl
#
# Whole-Earth 2-D P-SV OPT5 synthetics with the free surface, the CMB and the ICB CUT on their exact circles and
# the outer core in u–χ (surface = :ghost), with src/cutCells/ghostBoundaries.jl (Dec 2026):
#   * solid (mantle + inner core): famousEquations "2DsismoTimeIsoHeteroSingleForce", unknown u on solid nodes;
#     cut-cell rows on the solid part of every cut cell; every non-solid node within 3 cells of the surface, the
#     CMB or the ICB gets a ghost value (degree-2 LS polynomial on solid nodes constrained by σ·n = 0 at the foot
#     point with the exact radial normal); rows reduced with the same map (transposed test side).
#   * outer core: "2DacousticTime" for the displacement potential χ (u_f = ∇χ, p = −ρ_f χ̈), ghosts ∂χ/∂n = 0;
#   * coupling CMB + ICB: weak-form line integrals −ρ_f ∮ w χ̈ n_s (solid rows) and −c_f² ∮ q u·n_f (fluid rows),
#     one hat matrix Hn for both (exact transposes);
#   * materials are never interpolated across Γ: on non-solid nodes the solid materials are the values of the
#     nearest solid node, on non-fluid nodes the core velocity is that of the nearest fluid node; StagYY anomalies
#     are mantle-only (never cut);
#   * march: x = 2xⁿ − xⁿ⁻¹ then k Jacobi corrections x += D⁻¹(b − A x) (explicit; 4 corrections bounded over
#     1500 Δx/vs on a small Earth, 2 grow: dev/cutCells/ghostSrcCheck.jl), mean of χ removed every step.
# Same receivers / sources / output Dict keys as runSeismoOPT5, so lib/paulSeismoFigures.jl works unchanged.

"OPT5 acoustic recipe (\"2DacousticTime\"), cached in data/semiSymbolic like opt5Recipe."
function opt5AcousticRecipe()
    cacheParameters = opt5RecipeParameters()
    cacheParameters["famousEquationType"] = "2DacousticTime"
    cacheParameters["recipe_cache_version"] = 9
    cacheParameters["recipe_backend_resolved"] = "cpu"
    myProduceOrLoad(cacheParameters, "semiSymbolic", "acoustic2D_OPT5") do config
        runtime = Dict{String,Any}(config)
        for key in ("hash_id", "recipe_cache_version", "recipe_backend_resolved")
            pop!(runtime, key, nothing)
        end
        runtime["recipe_backend"] = :cpu
        makeOPTsemiSymbolic(runtime)
    end
end

function _volumeOperator(recipe, models, label)
    tm = recipe["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
    family = (models = models, modelPoints = getModelPoints(models[1], 5, tm), Δ = (1.0, 1.0, 1.0), modelName = label)
    numerical = numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe, "modelFam" => family,
        "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing, "boundaryConditions" => nothing,
        "representation" => "matrixfree"))["numOperators"]
    return prepareLinearSystem(numerical; free_surface_spacing = (1.0, 1.0))
end

"(c, a, b) row weights of a recipe measured on a small uniform grid (rowWeights of src/cutCells)."
function _measuredRowWeights(recipe, nModels, NF)
    n = 21; shape = (n, n)
    ones_ = [fill(1.0, shape) for _ in 1:nModels]
    full = _volumeOperator(recipe, NF == 2 ? [ones_[1], fill(1.0, shape), fill(0.5, shape)] : [fill(0.5, shape)], "rw")
    mass = _volumeOperator(recipe, NF == 2 ? [ones_[1], zeros(shape), zeros(shape)] : [zeros(shape)], "rw0")
    node = LinearIndices(shape)[11, 11]
    return flexOPT.rowWeights(full, mass, NF, node; axes = (collect(1.0:n), collect(1.0:n)))
end

"values on `target` nodes copied from the nearest `source` node (search window ±w cells); others unchanged"
function _nearestExtend!(A::AbstractMatrix, source::AbstractMatrix{Bool}, target::AbstractMatrix{Bool}; w = 7)
    n1, n2 = size(A); B = copy(A)
    for I in CartesianIndices(A)
        (target[I] && !source[I]) || continue
        i, k = Tuple(I); best = Inf; bv = A[I]
        for a in max(1, i - w):min(n1, i + w), b in max(1, k - w):min(n2, k + w)
            source[a, b] || continue
            d = (a - i)^2 + (b - k)^2
            d < best && (best = d; bv = A[a, b])
        end
        B[I] = bv
    end
    A .= B
    return A
end

"""
    buildUChiSystem(model, disk, dt, dx; planetRadius, cmbRadius, icbRadius, corrections) -> NamedTuple

`model` = (ρ, vp, vs) on the disk (g cm⁻³, km s⁻¹; outer core vs = 0). Scaled units as opt5Models:
ρ' = ρ/ρ0 (ρ0 = mean mantle ρ), λ', μ' × (dt/dx)²/ρ0, x in cells, χ' = χ/dx (u_f = ∇'χ').
"""
function buildUChiSystem(model, disk, dt, dx; planetRadius, cmbRadius, icbRadius, label = "disk",
                         surfaceCurve = nothing, cmbCurve = nothing)
    # surfaceCurve / cmbCurve (lib/paulInterfaces.jl, metres): cut the surface / CMB on the StagYY topography
    # r = R + h(φ) with its true normals instead of the circles (Nobu, 19 Dec 2026). nothing = circles.
    recE = opt5Recipe(); recP = opt5AcousticRecipe()
    schE = flexOPT.CutCellScheme(opt5RecipeParameters())
    pP = opt5RecipeParameters(); pP["famousEquationType"] = "2DacousticTime"
    schP = flexOPT.CutCellScheme(pP)
    shape = size(disk.radius); Np = prod(shape); LI = LinearIndices(shape); CI = CartesianIndices(shape)
    axesC = (disk.xs ./ dx, disk.zs ./ dx)                 # cell units
    Rc, Rcmb, Ricb = planetRadius / dx, cmbRadius / dx, icbRadius / dx
    rad(p) = hypot(p[1], p[2])
    cellCurve(c) = c === nothing ? nothing : RadialInterface(c.R / dx, c.φ0, c.dφ, c.h ./ dx, c.dh ./ dx)
    cS, cC = cellCurve(surfaceCurve), cellCurve(cmbCurve)
    Rsurf(p) = cS === nothing ? Rc : radiusAt(cS, atan(p[2], p[1]))[1]
    Rcmbp(p) = cC === nothing ? Rcmb : radiusAt(cC, atan(p[2], p[1]))[1]
    φs(p) = max(rad(p) - Rsurf(p), min(Rcmbp(p) - rad(p), rad(p) - Ricb))      # solid ≤ 0
    φf(p) = max(Ricb - rad(p), rad(p) - Rcmbp(p))                              # fluid ≤ 0
    xyC(I) = (axesC[1][I[1]], axesC[2][I[2]])
    solid = BitArray([φs(xyC(I)) <= 0 for I in CI]); fluid = BitArray([φf(xyC(I)) <= 0 for I in CI])
    # ---- scaled materials, extended across Γ by the nearest same-side node
    ρ = 1e3 .* model.ρ; vp = 1e3 .* model.vp; vs = 1e3 .* model.vs
    mantle = solid .& (disk.radius .>= cmbRadius)
    rho0 = sum(ρ[mantle]) / count(mantle)
    s2 = (dt / dx)^2
    rhoS = ρ ./ rho0; lamS = ρ .* (vp .^ 2 .- 2 .* vs .^ 2) ./ rho0 .* s2; muS = ρ .* vs .^ 2 ./ rho0 .* s2
    cF = vp .* (dt / dx); rhoF = ρ ./ rho0
    everywhere = trues(shape)
    # sources of the extension: nodes that are solid (fluid) BOTH in the cut geometry and in the model (the model
    # lives on the PREM circles; with topography a node can be solid here and air/core in the model)
    srcS = solid .& (((disk.radius .>= cmbRadius) .& (disk.radius .<= planetRadius)) .| (disk.radius .<= icbRadius))
    srcF = fluid .& (disk.radius .> icbRadius) .& (disk.radius .< cmbRadius)
    for A in (rhoS, lamS, muS); _nearestExtend!(A, srcS, everywhere); end
    for A in (cF, rhoF); _nearestExtend!(A, srcF, everywhere); end
    # far nodes (beyond the window): plain positive values so the volume operator stays finite
    med(v) = sort(vec(v))[cld(length(v), 2)]
    for (A, v) in ((rhoS, 1.0), (lamS, med(lamS[solid])), (muS, med(muS[solid])), (cF, med(cF[fluid])), (rhoF, med(rhoF[fluid])))
        A[.!isfinite.(A) .| (A .<= 0)] .= v
    end
    modelsE = [rhoS, lamS, muS]; modelsP = [cF]
    # ---- elastic: volume operator, cut rows on the solid part, ghosts σ·n = 0, reduction
    t0 = time()
    volE = _volumeOperator(recE, modelsE, "uchiE_$label")
    geomS = flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(φs, axesC); maxDegree = schE.maxDegree)
    nearS = [I for I in CI if abs(φs(xyC(I))) < 2.5]
    sysE = flexOPT.installRows(volE, flexOPT.cutCellRows(schE, geomS, nearS, modelsE, volE; side = :minus))
    volE = nothing
    circleFoot(p, R) = (r = rad(p); nn = (p[1] / r, p[2] / r); ((R * nn[1], R * nn[2]), nn, r - R))
    surfFoot(p) = cS === nothing ? circleFoot(p, Rc) : interfaceFoot(cS, p)
    cmbFoot(p) = cC === nothing ? circleFoot(p, Rcmb) : interfaceFoot(cC, p)    # normal out of the core
    # (homogeneous ghost constraints σ·n = 0, ∂χ/∂n = 0: the sign of n and of d does not matter, as before)
    nearestSurface(p) = (r = rad(p); r > (Rcmb + Rc) / 2 ? surfFoot(p) : (abs(r - Ricb) < abs(r - Rcmb) ? circleFoot(p, Ricb) : cmbFoot(p)))
    coreFoot(p) = (r = rad(p); abs(r - Ricb) < abs(r - Rcmb) ? circleFoot(p, Ricb) : cmbFoot(p))
    nodeAt(p) = CartesianIndex(clamp(round(Int, (p[1] - axesC[1][1])) + 1, 1, shape[1]), clamp(round(Int, (p[2] - axesC[2][1])) + 1, 1, shape[2]))
    lame(xb) = (I = nodeAt(xb); (lamS[I], muS[I]))
    EE, solidIndex = flexOPT.ghostMapElastic(axesC, solid, nearestSurface, lame)
    Ns = length(solidIndex)
    maskE = flexOPT.supportRowMask(geomS; side = :minus)
    AE, LE1, LE2 = flexOPT.ghostReducedSystem(sysE, EE, maskE, 2)
    Rforce = sysE.R_force
    sysE = nothing; GC.gc()
    tE = time() - t0
    # ---- fluid: χ
    t0 = time()
    volP = _volumeOperator(recP, modelsP, "uchiP_$label")
    geomF = flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(φf, axesC); maxDegree = schP.maxDegree)
    nearF = [I for I in CI if abs(φf(xyC(I))) < 2.5]
    sysP = flexOPT.installRows(volP, flexOPT.cutCellRows(schP, geomF, nearF, modelsP, volP; side = :minus))
    volP = nothing
    EP, fluidIndex = flexOPT.ghostMapScalar(axesC, fluid, coreFoot)
    Nf = length(fluidIndex)
    AP, LP1, LP2 = flexOPT.ghostReducedSystem(sysP, EP, flexOPT.supportRowMask(geomF; side = :minus), 1)
    sysP = nothing; GC.gc()
    tP = time() - t0
    # ---- weights, coupling, total system
    cE, aE, bE = _measuredRowWeights(recE, 3, 2); cP, aP, bP = _measuredRowWeights(recP, 1, 1)
    nθ(R) = max(720, ceil(Int, 16 * 2π * R))
    q2, n2, d2 = if cC === nothing
        flexOPT.circleQuadrature((0.0, 0.0), Rcmb, nθ(Rcmb); outward = false)              # out of the mantle
    else
        nq = nθ(Rcmb); φq = (0:nq-1) .* (2π / nq) .+ π / nq
        cp = [curvePoint(cC, φ) for φ in φq]
        ([c[1] for c in cp], [(-c[3][1], -c[3][2]) for c in cp], [hypot(c[2]...) * 2π / nq for c in cp])
    end
    q1, n1, d1 = flexOPT.circleQuadrature((0.0, 0.0), Ricb, nθ(Ricb); outward = true)    # out of the inner core
    Hn = flexOPT.interfaceHatMatrix(axesC, vcat(q2, q1), vcat(n2, n1), vcat(d2, d1))
    A, L1, L2 = flexOPT.uChiSystem((AE, LE1, LE2), (AP, LP1, LP2, aP, bP),
        [(Hn, EE, EP, cE, cP, rhoF[fluidIndex], cF[fluidIndex] .^ 2)]; dt = 1.0)
    N = size(A, 1)
    # corrector preconditioner. Plain Jacobi (1/diag) converges slowest on the smooth (long-wavelength) part of the
    # error, exactly where the seismic signal is: with k = 4 the acceleration keeps ~10 % of its error and the
    # waves travel ~4 % slow (PREM, dx 20 km, Dec 2026). Lumped (row sum over the columns of the same field, as the
    # lumped-future predictor of the :air runs) is exact on constant modes. PAUL_OPT5_PRECOND = jacobi for the old one.
    blk(i) = i <= Ns ? 1 : (i <= 2Ns ? 2 : 3)
    dgA = Vector(diag(A))
    if get(ENV, "PAUL_OPT5_PRECOND", "lumped") == "jacobi"
        dinv = 1 ./ dgA
    else
        rs = zeros(N); Asp = sparse(A); rv = rowvals(Asp); nzv = nonzeros(Asp)
        for j in 1:N, q in nzrange(Asp, j)
            i = rv[q]; blk(i) == blk(j) && (rs[i] += nzv[q])
        end
        bad = .!(rs .> 0.3 .* abs.(dgA)) .| (sign.(rs) .!= sign.(dgA))
        rs[bad] .= dgA[bad]
        @printf("  lumped corrector: %d of %d rows fall back to the diagonal\n", count(bad), N)
        dinv = 1 ./ rs
    end
    any(!isfinite, dinv) && error("zero diagonal in the u–χ system")
    # source rows: reduced like the elastic rows (residual → column ordering, masked, Eᵀ)
    P = sparse([lp + (f - 1) * Np for lp in 1:Np for f in 1:2], [(lp - 1) * 2 + f for lp in 1:Np for f in 1:2], ones(2Np), 2Np, 2Np)
    RE = EE' * (Diagonal(repeat(maskE, 2)) * (P * Rforce))
    Rforce = nothing
    @printf("  u–χ system %s: grid %s, %d solid + %d fluid nodes, %d unknowns, nnz A %.1f M, L %.1f M + %.1f M; elastic %.0f s, fluid %.0f s; weights E (%.3f; %.4f, %.4f) P (%.3f; %.4f, %.4f)\n",
        label, string(shape), Ns, Nf, N, nnz(A) / 1e6, nnz(L1) / 1e6, nnz(L2) / 1e6, tE, tP, cE, aE, bE, cP, aP, bP)
    flush(stdout)
    return (; A = sparse(A), Afast = fastSpMV(sparse(A)), L1fast = fastSpMV(sparse(L1)), L2fast = fastSpMV(sparse(L2)),
        dinv, RE, EE, EEfast = fastSpMV(EE), EP, Ns, Nf, N, Np, shape, solid, fluid, solidIndex, fluidIndex,
        rho0, groups = [2Ns .+ (1:Nf)], surface = :ghost)
end

"""
    runSeismoUChi(sys, disk, srcPosition, srcM, rec, cfg; label) -> Dict  (keys of runSeismoOPT5)
"""
function runSeismoUChi(sys, disk, srcPosition, srcM, rec, cfg; label = "", progressEvery = 0)
    Np, Ns, Nf, N = sys.Np, sys.Ns, sys.Nf, sys.N
    dt, dx = cfg.dt, cfg.dx
    steps = ceil(Int, cfg.duration / dt)
    LI = LinearIndices(sys.shape)
    mdisk = merge(disk, (material = sys.solid .& disk.material,))
    srcNodes = opt5MomentSource(mdisk, srcPosition, srcM, dx)
    cols = Int[]; dens = Float64[]
    for s in 1:3, c in 1:2, o in srcNodes
        push!(cols, LI[o.index] + (c - 1) * Np + (s - 1) * Np * 2)
        push!(dens, c == 1 ? o.fx : o.fz)
    end
    Rsrc = sys.RE[:, cols]; nSrc = length(srcNodes)
    scale = dt^2 / sys.rho0
    fvals = zeros(length(cols))
    nrec = length(rec.φ)
    rw = [opt5ReceiverWeights(disk, rec.position[j], dx) for j in 1:nrec]       # full-grid nodes, ghost-extended field
    rawX = zeros(Float32, steps + 1, nrec); rawZ = zeros(Float32, steps + 1, nrec)
    x = zeros(N); xPrev = zeros(N); xNext = zeros(N); rhs = zeros(N); res = zeros(N); tmp = zeros(N)
    uFull = zeros(2Np)
    k = cfg.corrections
    snapSteps = Dict(round(Int, ts / dt) => Float64(ts) for ts in cfg.snapshotTimes)
    snapshots = Dict{Float64,Matrix{Float32}}()
    progress = progressEvery > 0 ? progressEvery : max(1, steps ÷ 20)
    resLog = Tuple{Int,Float64,Float64}[]
    stopped = false; lastStep = steps
    rhsS = zeros(2Ns)
    tStart = time()
    for n in 1:steps
        for s in 1:3
            mt = momentFunction((n - 3 + s) * dt, cfg.period)
            for c in 1:2, q in 1:nSrc
                j = q + (c - 1) * nSrc + (s - 1) * 2nSrc
                fvals[j] = scale * dens[j] * mt
            end
        end
        mul!(rhs, sys.L1fast, xPrev); mul!(tmp, sys.L2fast, x); rhs .= .-rhs .- tmp
        mul!(rhsS, Rsrc, fvals); @views rhs[1:2Ns] .+= rhsS
        xNext .= 2 .* x .- xPrev
        for _ in 1:k
            mul!(res, sys.Afast, xNext)
            @. xNext += sys.dinv * (rhs - res)
        end
        flexOPT.projectRegionMeans!(x, xNext, sys.groups)
        xPrev, x, xNext = x, xNext, xPrev
        if n % progress == 0 || n == steps
            mul!(res, sys.Afast, x); res .= rhs .- res
            amp, iamp = findmax(abs, @view x[1:2Ns])
            rr = norm(res) / max(norm(rhs), eps())
            push!(resLog, (n, rr, amp))
            el = time() - tStart
            rAt = disk.radius[sys.solidIndex[mod1(iamp, Ns)]] / 1e3
            @printf("  %s step %6d/%d t = %7.1f s  max|u| = %.3e m at r = %.0f km  residual %.1e  (%.0f s, ETA %.0f s)\n",
                label, n, steps, n * dt, amp, rAt, rr, el, el / n * (steps - n))
            flush(stdout)
            if !isfinite(amp) || amp > 1e3
                @warn "u–χ march blew up" label n amp
                stopped = true; lastStep = n; break
            end
        end
        mul!(uFull, sys.EEfast, @view x[1:2Ns])
        for j in 1:nrec
            idx, w = rw[j]
            ax = 0.0; az = 0.0
            for q in eachindex(idx)
                ax += w[q] * uFull[idx[q]]; az += w[q] * uFull[idx[q] + Np]
            end
            rawX[n + 1, j] = ax; rawZ[n + 1, j] = az
        end
        if haskey(snapSteps, n)
            snap = reshape(hypot.(view(uFull, 1:Np), view(uFull, Np+1:2Np)), sys.shape)
            χ = reshape(sys.EP * x[2Ns+1:end], sys.shape)               # u_f = ∇'χ' (central differences)
            for I in CartesianIndices(sys.shape)
                sys.fluid[I] || continue
                i, kk = Tuple(I)
                gx = (χ[i+1, kk] - χ[i-1, kk]) / 2; gz = (χ[i, kk+1] - χ[i, kk-1]) / 2
                snap[I] = hypot(gx, gz)
            end
            snapshots[snapSteps[n]] = Float32.(ifelse.(disk.material, snap, 0.0))
        end
    end
    elapsed = time() - tStart
    rawT = (0:lastStep) .* dt
    times = collect(0.0:cfg.outputSampling:rawT[end])
    function resample(v)
        out = zeros(Float32, length(times))
        for (q, t) in enumerate(times)
            i = clamp(floor(Int, t / dt) + 1, 1, lastStep)
            w = (t - rawT[i]) / dt
            out[q] = (1 - w) * v[i] + w * v[i+1]
        end
        out
    end
    uVert = zeros(Float32, length(times), nrec); uHoriz = similar(uVert)
    for j in 1:nrec
        xx = resample(view(rawX, 1:lastStep+1, j)); zz = resample(view(rawZ, 1:lastStep+1, j))
        (ex, ez), (fx, fz) = rec.er[j], rec.eφ[j]
        uVert[:, j] .= xx .* ex .+ zz .* ez
        uHoriz[:, j] .= xx .* fx .+ zz .* fz
    end
    @info "$label u–χ OPT5 done" dt steps elapsed stopped
    return Dict{String,Any}("time" => times, "uVert" => uVert, "uHoriz" => uHoriz, "snapshots" => snapshots,
        "dt" => dt, "steps" => steps, "elapsed" => elapsed, "stoppedEarly" => stopped, "lastStep" => lastStep,
        "residualLog" => resLog, "corrections" => k, "dx" => dx, "nSourceNodes" => nSrc, "surface" => "ghost",
        "secondsPerStep" => elapsed / max(lastStep, 1))
end
