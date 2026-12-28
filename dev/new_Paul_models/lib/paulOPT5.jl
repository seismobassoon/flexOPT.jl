# dev/new_Paul_models/lib/paulOPT5.jl
#
# Whole-Earth 2-D P-SV synthetics with flexOPT's OPT5 time-domain scheme, built
# from famousEquations "2DsismoTimeIsoHeteroSingleForce" (ρ ü − ∇·(C:∇u) = f,
# isotropic λ, μ), so that the stand-alone FD3 engine of lib/paulSeismo.jl can
# be retired. Same disk, PREM / StagYY models, sources, receivers and output
# Dict keys as runSeismoFD3, so lib/paulSeismoFigures.jl works unchanged.
#
#   * recipe: OPT5 exactly as dev/freeSurfacePointSource/run.jl and dev/cutCells
#     (pointsInSpace 5, orderBspace 1, offsetSpace 2.0, 3 time points, weak form,
#     supplementaryOrder 2), :scaled_coordinates (Δ = 1 in x, z, t: one recipe for
#     every dx, dt), built on the CPU in Float64, cached in data/semiSymbolic;
#   * models: ρ' = ρ/ρ0, λ' = λ/ρ0 (Δt/Δx)², μ' = μ/ρ0 (Δt/Δx)², u in metres;
#     the fluid outer core is μ = 0 as in FD3, but the μ steps at the CMB and ICB are
#     smoothed (Gaussian, σ = cmbTaper·dx, vp kept): sharp, they carry a growing
#     operator mode (see README);
#   * free surface (`surface`): :air (default) = the LID continued outside r = R with
#     ρ, λ, μ × ε^clamp((r−R)/L, 0, 1) and a velocity damping of the air nodes;
#     :cut / :zigzag = src/cutCells rows on the exact circle (unstable after
#     600–900 s here); :pinned = pinned void nodes (template free_surface_mode
#     :pinned_void; stable but no proper free surface). src's boundary_geometry
#     assumes one surface height per column, so masks are assembled here;
#   * source: point moment tensor M (N m per m) as nodal body-force density
#     f_i(x_n) = M_ij ∂_j ℓ_n(x_s) / Δx², ℓ_n = 5 × 5 tensor Lagrange basis around
#     the exact source point x_s (any position, not only nodes). The discrete
#     force system has zero net force, first moment exactly M, and vanishing
#     moments of degree 2–4 (the 5-point analogue of the FD3 force couples, which
#     are the 3-point one); f' = f Δt²/ρ0;
#   * time march: lumped-future predictor–corrector (src prepareLumpedFuturePredictor,
#     applyLumpedFuturePredictor!), start u = 2uⁿ − uⁿ⁻¹ and k defect corrections
#     u += P⁻¹ (b − A u): explicit, no factorisation. Written out here (as
#     dev/greenland_nov2026/stages/step2_march.jl) because propagateLinearSystem
#     keeps every output snapshot of the whole grid (2400 × 2 × 10⁶ values);
#     only receivers (every step), |u| snapshots and diagnostics are kept.
#     Sparse products: src fastSpMV (threaded CSR).
#   * receivers: cubic (4 × 4) Lagrange interpolation at the FD3 station points,
#     on a 4 × 4 block of material nodes containing the point.

using SparseArrays, LinearAlgebra, Printf, StaticArrays
using .flexOPT: makeOPTsemiSymbolic, getModelPoints, numericalOperatorConstruction, prepareLinearSystem,
    BoundaryConditionSet, prepareLumpedFuturePredictor, applyLumpedFuturePredictor!, fastSpMV
flexOPT.set_default_form!(:weak)

"OPT5 recipe parameters (dev/cutCells/env.jl schemeParameters of the dev/freeSurfacePointSource OPT3 set)."
function opt5RecipeParameters()
    p = Dict{String,Any}(
        "famousEquationType" => "2DsismoTimeIsoHeteroSingleForce",
        "Δ" => (1.0, 1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1,
        "pointsInSpace" => 5, "pointsInTime" => 3, "supplementaryOrder" => 2,
        "variationalForm" => :weak,
        "taylor_inverse_mode" => :weak_operator_optimized,
        "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=2.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
        "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=2.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    )
    return p
end

"OPT5 recipe, cached in data/semiSymbolic (same keys as dev/cutCells cachedRecipe with FLEXOPT_CPU_RECIPE=1)."
function opt5Recipe()
    cacheParameters = opt5RecipeParameters()
    cacheParameters["recipe_cache_version"] = 9
    cacheParameters["recipe_backend_resolved"] = "cpu"
    myProduceOrLoad(cacheParameters, "semiSymbolic", "elastic2D_OPT5") do config
        runtime = Dict{String,Any}(config)
        for key in ("hash_id", "recipe_cache_version", "recipe_backend_resolved")
            pop!(runtime, key, nothing)
        end
        runtime["recipe_backend"] = :cpu
        makeOPTsemiSymbolic(runtime)
    end
end

"seismoDisk with `pad` cells of void around the planet (lib/paulSeismo.jl uses 3)."
function opt5Disk(dx, planetRadius, cmbRadius; pad = 3)
    halfCells = ceil(Int, planetRadius / dx) + pad
    xs = collect((-halfCells:halfCells) .* dx)
    X = [x for x in xs, z in xs]
    Z = [z for x in xs, z in xs]
    radius = hypot.(X, Z)
    material = radius .<= planetRadius
    mantle = material .& (radius .>= cmbRadius)
    return (; xs, zs = xs, X, Z, radius, material, mantle)
end

"Material nodes with at least one void 4-neighbour (staircase surface) and their radial normals."
function diskSurfaceNodes(disk)
    m = disk.material
    pts = CartesianIndex{2}[]
    nrm = SVector{2,Float64}[]
    for I in CartesianIndices(m)
        m[I] || continue
        i, k = Tuple(I)
        if !(m[i+1, k] && m[i-1, k] && m[i, k+1] && m[i, k-1])
            push!(pts, I)
            r = hypot(disk.X[I], disk.Z[I])
            push!(nrm, SVector(disk.X[I] / r, disk.Z[I] / r))
        end
    end
    return pts, nrm
end

"""
    opt5Models(model, disk, dt, dx) -> (models, rho0)

Scaled models [ρ', λ', μ'] (g cm⁻³, km s⁻¹ in `model`). ρ is extended into the
void with the nearest surface value (void rows are pinned anyway), λ = μ = 0 there.
"""
function opt5Models(model, disk, dt, dx; coreVs = 0.0, cmbTaper = 0.0, cmbRadius = 3480e3, surface = :cut,
        airTaper = 0.5, airFactor = 1e-3, planetRadius = 6371e3)
    m = disk.material
    ρ = 1e3 .* model.ρ; vp = 1e3 .* model.vp; vs = 1e3 .* model.vs
    coreVs > 0 && (vs = ifelse.(m .& (vs .< 1e3coreVs), 1e3coreVs, vs))    # fluid outer core: vs floor (km/s)
    if cmbTaper > 0
        # rigidity steps at the CMB and the ICB smoothed by a Gaussian of σ = cmbTaper·dx: μ → μ_ext normalCDF((r − r_cmb)/σ),
        # μ_ext = μ in the mantle and the mean μ of the mantle nodes within 1.5 dx above the CMB in the core
        σ = cmbTaper * dx
        μ = ρ .* vs .^ 2
        band = m .& (disk.radius .>= cmbRadius) .& (disk.radius .< cmbRadius + 1.5dx)
        μcmb = sum(μ[band]) / count(band)
        near = m .& (abs.(disk.radius .- cmbRadius) .< 4σ)
        μnew = copy(μ)
        for I in findall(near)
            r = disk.radius[I]
            μe = r >= cmbRadius ? μ[I] : μcmb
            μnew[I] = μe * normalCDF((r - cmbRadius) / σ)
        end
        # the same at the ICB (solid inner core below, fluid above)
        icbRadius = maximum(disk.radius[m .& (disk.radius .< cmbRadius - 2dx) .& (vs .> 100.0)])
        bandI = m .& (disk.radius .<= icbRadius) .& (disk.radius .> icbRadius - 1.5dx)
        μicb = sum(μ[bandI]) / count(bandI)
        for I in findall(m .& (abs.(disk.radius .- icbRadius) .< 4σ))
            r = disk.radius[I]
            μe = r <= icbRadius ? μ[I] : μicb
            μnew[I] = μe * normalCDF((icbRadius - r) / σ)
        end
        # keep vp (λ + 2μ fixed): λ = ρ vp² − 2 μ
        vs = sqrt.(max.(μnew, 0.0) ./ ρ)
    end
    rho0 = sum(ρ[disk.mantle]) / count(disk.mantle)
    ρsurf = maximum(ρ[m .& (disk.radius .> maximum(disk.radius[m]) - 3dx)])
    s2 = (dt / dx)^2
    shell = m .& (disk.radius .> maximum(disk.radius[m]) - 3dx)
    mean(v) = sum(v[shell]) / count(shell)
    # void: pinned surface -> λ = μ = 0; cut cells -> material extended with the mean LID values
    voidMu = surface === :pinned ? 0.0 : mean(ρ .* vs .^ 2) / rho0 * s2
    voidLambda = surface === :pinned ? 0.0 : mean(ρ .* (vp .^ 2 .- 2 .* vs .^ 2)) / rho0 * s2
    rhoS = ifelse.(m, ρ ./ rho0, surface === :pinned ? ρsurf / rho0 : mean(ρ) / rho0)
    muS = ifelse.(m, ρ .* vs .^ 2 ./ rho0 .* s2, voidMu)
    lambdaS = ifelse.(m, ρ .* (vp .^ 2 .- 2 .* vs .^ 2) ./ rho0 .* s2, voidLambda)
    if surface === :air
        # "air" above r = R: the LID extended outward with ρ, λ, μ all multiplied by
        # w(r) = ε^clamp((r − R)/L, 0, 1), L = airTaper·dx (log-linear ramp, entirely above R:
        # the planet itself is untouched). Same velocities (no CFL change, no zero-stiffness
        # nodes), impedance → ε Z_LID, reflection coefficient −(1 − ε)/(1 + ε) ≈ −1. The ramp
        # is needed: a sharp OPT5 step to (near) vacuum is unstable, as at the CMB.
        L = airTaper * dx
        w = @. airFactor^clamp((disk.radius - planetRadius) / L, 0.0, 1.0)
        rhoS .*= w; muS .*= w; lambdaS .*= w
    end
    all(isfinite, lambdaS) && all(>(0), rhoS) || error("non-finite or non-positive scaled model")
    minimum(lambdaS[m] .+ muS[m]) > 0 || error("non-positive λ + μ")
    all(isfinite, muS) || error("non-finite μ")
    return [rhoS, lambdaS, muS], rho0
end

"""
    buildOPT5System(recipe, models, disk; surface = :cut) -> NamedTuple

Volume operator (numericalOperatorConstruction + prepareLinearSystem) on the whole square
grid, then the free surface r = R:
  * `:cut` (default): src/cutCells rows on the exact circle φ = r − R (weak form integrated
    over the material part of every cut cell, traction-free by the natural BC), void nodes
    near the surface extended (cubic, reach 2) / merged, far void pinned — the validated
    2-D OPT5 cut-cell surface of dev/cutCells (tilted planes vs SPECFEM2D);
  * `:zigzag`: the same rows on the staircase (every cell all material or all void);
  * `:pinned`: no surface rows, void pinned and λ = μ = 0 there (free_surface_mode = :pinned_void).
Then the condensed explicit-march pieces (as dev/stencilKernel/lumpedMarch.jl): u = E u_r
(u_r = material nodes), A_r = A[rows_r, :] E, L_r, R_r, lumped-future blocks of A_r,
threaded CSR products. `models` must be extended over the void for :cut / :zigzag.
"""
function buildOPT5System(recipe, models, disk; label = "disk", surface = :cut, probe = nothing)
    tm = recipe["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
    family = (models = models, modelPoints = getModelPoints(models[1], 5, tm), Δ = (1.0, 1.0, 1.0),
        modelName = "paulOPT5_$(label)")
    shape = size(disk.material)
    if surface === :pinned
        pts, nrm = diskSurfaceNodes(disk)
        bc = BoundaryConditionSet(free_surface = flexOPT.FreeSurfacePointSet(pts, nrm), cerjan = nothing,
            material_mask = BitArray(disk.material), free_surface_mode = :pinned_void)
    else
        bc = nothing
    end
    tAsm = @elapsed numerical = numericalOperatorConstruction(Dict{String,Any}(
        "optRec" => recipe, "modelFam" => family, "absorbingBoundaries" => nothing,
        "maskedRegionInSpace" => nothing, "boundaryConditions" => bc,
        "representation" => "matrixfree"))["numOperators"]
    tPrep = @elapsed volume = prepareLinearSystem(numerical; free_surface_spacing = (1.0, 1.0))
    numerical = nothing
    volume.spaceShape == shape || error("operator grid $(volume.spaceShape) ≠ disk $shape")
    volume.NField == 2 && volume.NForceField == 2 && volume.timePointsUsedForOneStep == 3 ||
        error("unexpected OPT system layout")
    tCut = @elapsed if surface === :pinned
        system = volume; solid = BitArray(disk.material); aggregation = []; nCut = 0
    elseif surface === :air
        system = volume; solid = trues(shape); aggregation = []; nCut = 0
    else
        R = maximum(disk.radius[disk.material])
        R = round(R / 1e3) * 1e3 + 1.0                     # planet radius (material ⇔ r ≤ R)
        ls = flexOPT.levelSetFromFunction(r -> hypot(r[1], r[2]) - R, (disk.xs, disk.zs))
        scheme = flexOPT.CutCellScheme(opt5RecipeParameters())
        geom = flexOPT.CutCellGeometry(ls; maxDegree = scheme.maxDegree, zigzag = surface === :zigzag)
        solid = BitArray(flexOPT.sideMask(geom.levelSet))
        cut = flexOPT.cutNodes(geom); cutSet = Set(cut)
        aggregation = flexOPT.sliverAggregation(geom; extension = :cubic, reach = 2)
        extended = Set(a.node for a in aggregation)
        farVoid = [I for I in CartesianIndices(shape) if !solid[I] && !(I in cutSet) && !(I in extended)]
        if probe !== nothing
            chk = flexOPT.cutCellSelfCheck(scheme, volume, models, probe)
            maximum(values(chk)) < 1e-8 || error("cut-cell rows of an uncut node differ from the volume rows: $chk")
        end
        rows = flexOPT.cutCellRows(scheme, geom, cut, models, volume)
        system = flexOPT.pinRows(flexOPT.applyAggregation(flexOPT.installRows(volume, rows), aggregation), farVoid)
        nCut = length(cut)
        @printf("  %s surface: %d cut nodes (%d material), %d extended/merged void nodes, %d pinned\n",
            surface, nCut, count(I -> solid[I], cut), length(aggregation), length(farVoid))
    end
    volume = nothing
    # ---- condensation u = E u_r
    NP, NF = system.NpointsSpace, system.NField
    LI = LinearIndices(shape)
    tCond = @elapsed begin
        solidPts = [LI[I] for I in CartesianIndices(shape) if solid[I]]
        Ns = length(solidPts)
        reduced = zeros(Int, NP); reduced[solidPts] .= 1:Ns
        Ei, Ej, Ev = Int[], Int[], Float64[]
        for f in 1:NF, (k, p) in enumerate(solidPts)
            push!(Ei, p + (f - 1) * NP); push!(Ej, k + (f - 1) * Ns); push!(Ev, 1.0)
        end
        for a in aggregation, f in 1:NF, (J, w) in a.extension
            kJ = reduced[LI[J]]
            kJ > 0 || error("extension of $(a.node) reads a void node $J")
            push!(Ei, LI[a.node] + (f - 1) * NP); push!(Ej, kJ + (f - 1) * Ns); push!(Ev, w)
        end
        E = sparse(Ei, Ej, Ev, NP * NF, Ns * NF)
        rowsS = [(p - 1) * NF + e for p in solidPts for e in 1:NF]
        Ar = system.A_unknown[rowsS, :] * E
        Lr = system.L_known[rowsS, :]
        Rr = system.R_force[rowsS, :]
    end
    system = nothing
    tPred = @elapsed predictor = prepareLumpedFuturePredictor(Ar, (NpointsSpace = Ns, NField = NF))
    tCSR = @elapsed (Afast = fastSpMV(Ar); Lfast = fastSpMV(Lr); Efast = fastSpMV(E))
    @printf("  OPT5 system %s (%s surface): grid %s, %d material nodes, nnz A_r %.1f M, L_r %.1f M; assembly %.0f s, prepare %.0f s, surface rows %.0f s, condensation %.0f s, lumped blocks %.1f s (cond %.2f..%.2f)\n",
        label, surface, string(shape), Ns, nnz(Ar) / 1e6, nnz(Lr) / 1e6, tAsm, tPrep, tCut, tCond, tPred,
        extrema(predictor.condition_estimates)...)
    flush(stdout)
    return (; Ar, Afast, Lfast, Rr, E, Efast, predictor, Np = NP, NF, Ns, reduced, solid, shape, nCut, surface,
        timings = (assembly = tAsm, prepare = tPrep, surfaceRows = tCut, condensation = tCond, predictor = tPred, csr = tCSR))
end

"1-D Lagrange basis values and derivatives (per unit ξ) at ξ for nodes `offsets`."
function lagrange1D(ξ, offsets)
    n = length(offsets)
    ℓ = zeros(n); dℓ = zeros(n)
    for a in 1:n
        p = 1.0
        for b in 1:n
            b == a && continue
            p *= (ξ - offsets[b]) / (offsets[a] - offsets[b])
        end
        ℓ[a] = p
        s = 0.0
        for c in 1:n
            c == a && continue
            q = 1 / (offsets[a] - offsets[c])
            for b in 1:n
                (b == a || b == c) && continue
                q *= (ξ - offsets[b]) / (offsets[a] - offsets[b])
            end
            s += q
        end
        dℓ[a] = s
    end
    return ℓ, dℓ
end

"""
    opt5MomentSource(disk, position, M, dx) -> Vector of (index, fx, fz)

Body-force density (N m⁻³ per unit moment history) of the moment tensor
(Mxx, Mzz, Mxz) at `position` = (x, z): f_i(x_n) = M_ij ∂_j ℓ_n(x_s) / Δx²,
5 × 5 Lagrange basis around the nearest node. Checks the discrete moments.
"""
function opt5MomentSource(disk, position, M, dx)
    xs, zs = position
    i0 = argmin(abs.(disk.xs .- xs)); k0 = argmin(abs.(disk.zs .- zs))
    ξ = (xs - disk.xs[i0]) / dx; ζ = (zs - disk.zs[k0]) / dx
    off = -2:2
    ℓx, dℓx = lagrange1D(ξ, off); ℓz, dℓz = lagrange1D(ζ, off)
    out = NamedTuple{(:index, :fx, :fz),Tuple{CartesianIndex{2},Float64,Float64}}[]
    for (a, di) in enumerate(off), (b, dk) in enumerate(off)
        I = CartesianIndex(i0 + di, k0 + dk)
        disk.material[I] || error("source stencil touches the void")
        gx = dℓx[a] * ℓz[b] / dx          # ∂x ℓ_n(x_s), 1/m
        gz = ℓx[a] * dℓz[b] / dx
        fx = (M.Mxx * gx + M.Mxz * gz) / dx^2
        fz = (M.Mxz * gx + M.Mzz * gz) / dx^2
        push!(out, (index = I, fx = fx, fz = fz))
    end
    # discrete moments: Σ f ΔV = 0, Σ (x − x_s) f ΔV = M
    ΔV = dx^2
    net = (sum(o.fx for o in out) * ΔV, sum(o.fz for o in out) * ΔV)
    mom(f, X) = sum(f(o) * X(o) for o in out) * ΔV
    px(o) = disk.xs[o.index[1]] - xs; pz(o) = disk.zs[o.index[2]] - zs
    Mxx = mom(o -> o.fx, px); Mzz = mom(o -> o.fz, pz); Mxz1 = mom(o -> o.fx, pz); Mxz2 = mom(o -> o.fz, px)
    scale = max(abs(M.Mxx), abs(M.Mzz), abs(M.Mxz))
    err = maximum(abs, (Mxx - M.Mxx, Mzz - M.Mzz, Mxz1 - M.Mxz, Mxz2 - M.Mxz)) / scale
    maximum(abs, net) / scale * dx < 1e-10 && err < 1e-10 ||
        error("moment-tensor source: net force $(net), moment error $(err)")
    return out
end

"erf, Abramowitz & Stegun 7.1.26 (|error| < 1.5e-7; no SpecialFunctions in the project)."
function erfAS(x)
    s = sign(x); x = abs(x)
    t = 1 / (1 + 0.3275911x)
    y = 1 - (((((1.061405429t - 1.453152027)t) + 1.421413741)t - 0.284496736)t + 0.254829592)t * exp(-x^2)
    return s * y
end

"Standard normal CDF."
normalCDF(x) = 0.5 * (1 + erfAS(x / sqrt(2)))

"Moment history m(t) = ∫ Gaussian moment rate (spectrum exp(−(f T)²)), the continuous form of momentHistory."
momentFunction(t, period; t0 = 1.5period) = (a = period / π; 0.5 * (1 + erfAS((t - t0) / a)))

"""
Lagrange weights at point p from an n × n block of material nodes (n = 4, cubic; then 3, 2 if
no cubic block fits): the block containing p if one is all material, otherwise the one closest
to p (extrapolation by at most one cell, needed when dx > station depth). Returns (linear
indices, weights).
"""
function opt5ReceiverWeights(disk, p, dx)
    x, z = p
    fi = (x - disk.xs[1]) / dx + 1; fk = (z - disk.zs[1]) / dx + 1
    LI = LinearIndices(disk.material)
    for n in (4, 3, 2)
        best = nothing; bestScore = Inf
        for si in floor(Int, fi)-n:floor(Int, fi)+2, sk in floor(Int, fk)-n:floor(Int, fk)+2
            all(disk.material[si+a, sk+b] for a in 0:n-1, b in 0:n-1) || continue
            outside = max(si - fi, fi - (si + n - 1), 0) + max(sk - fk, fk - (sk + n - 1), 0)
            outside > 1 && continue
            score = 10outside + abs(si + (n - 1) / 2 - fi) + abs(sk + (n - 1) / 2 - fk)
            score < bestScore && (best = (si, sk); bestScore = score)
        end
        best === nothing && continue
        si, sk = best
        ℓx, _ = lagrange1D(fi - si, 0:n-1); ℓz, _ = lagrange1D(fk - sk, 0:n-1)
        idx = [LI[si+a, sk+b] for a in 0:n-1 for b in 0:n-1]
        w = [ℓx[a+1] * ℓz[b+1] for a in 0:n-1 for b in 0:n-1]
        return idx, w
    end
    error("no material block around receiver $(p)")
end

"""
    runSeismoOPT5(sys, model, disk, srcPosition, srcM, rec, cfg; label) -> Dict

Explicit lumped predictor–corrector march. `rec` = FD3 receivers (ringReceivers on
the FD3 disk; their node positions `rec.position` are the station points), cfg:
dx, dt, duration, period, outputSampling, snapshotTimes, corrections, rho0.
Returns the keys of runSeismoFD3 ("time", "uVert", "uHoriz", "snapshots", "dt",
"steps", "elapsed") + OPT5 diagnostics.
"""
function runSeismoOPT5(sys, disk, srcPosition, srcM, rec, cfg; label = "", progressEvery = 0)
    Np, NF, Ns = sys.Np, sys.NF, sys.Ns
    dt, dx = cfg.dt, cfg.dx
    steps = ceil(Int, cfg.duration / dt)
    LI = LinearIndices(sys.shape)
    mdisk = merge(disk, (material = sys.solid .& disk.material,))   # material nodes of the scheme (not air)
    # ---- source columns of R: node + (c−1) Np + (s−1) Np NF, s = 1, 2, 3 ↔ t = (n−2, n−1, n) dt
    srcNodes = opt5MomentSource(mdisk, srcPosition, srcM, dx)
    cols = Int[]; dens = Float64[]
    for s in 1:3, c in 1:2, o in srcNodes
        push!(cols, LI[o.index] + (c - 1) * Np + (s - 1) * Np * NF)
        push!(dens, c == 1 ? o.fx : o.fz)
    end
    Rsrc = sys.Rr[:, cols]
    nSrc = length(srcNodes)
    scale = dt^2 / cfg.rho0                         # f' = f Δt²/ρ0
    fvals = zeros(length(cols))
    # ---- receivers (material nodes only: read from the reduced vector)
    nrec = length(rec.φ)
    rw = map(1:nrec) do j
        idx, w = opt5ReceiverWeights(mdisk, rec.position[j], dx)
        (sys.reduced[idx], w)
    end
    all(all(>(0), first(r)) for r in rw) || error("receiver reads a non-material node")
    rawX = zeros(Float32, steps + 1, nrec); rawZ = zeros(Float32, steps + 1, nrec)
    # ---- march state (reduced unknowns, field-major: k + (f−1) Ns)
    known = zeros(Np, NF, 2)                        # slot 2 = uⁿ, slot 1 = uⁿ⁻¹ (whole grid)
    u = zeros(Ns * NF); uPrev = zeros(Ns * NF); uFull = zeros(Np * NF)
    rhs = zeros(Ns * NF); res = similar(rhs); corr = similar(u)
    k = cfg.corrections
    snapSteps = Dict(round(Int, ts / dt) => Float64(ts) for ts in cfg.snapshotTimes)
    snapshots = Dict{Float64,Matrix{Float32}}()
    progress = progressEvery > 0 ? progressEvery : max(1, steps ÷ 20)
    resLog = Tuple{Int,Float64,Float64}[]            # (step, relative residual, max|u|)
    stopped = false; lastStep = steps
    solidCI = findall(sys.solid)                      # reduced index k ↔ solidCI[k]
    # damping of the (unphysical) air nodes r > R: u ← u − γ Δt (u − uⁿ) after each step
    γ = get(cfg, :airDamping, 0.0)
    # node weight 1 − w(r) (w = the air ramp ε^clamp((r − R)/L, 0, 1)): nodes just above the
    # surface, which still carry most of the LID mass, are hardly damped (a dashpot on the free
    # surface would absorb surface waves); the far, light air is damped at the full rate γ
    ramp = get(cfg, :airRamp, nothing)
    airIdx = Int[]; airGdt = Float64[]
    if γ > 0
        for f in 1:NF, (k, I) in enumerate(solidCI)
            disk.material[I] && continue
            wr = ramp === nothing ? 0.0 : ramp.ε^clamp((disk.radius[I] - ramp.R) / ramp.L, 0.0, 1.0)
            push!(airIdx, k + (f - 1) * Ns); push!(airGdt, γ * dt * (1 - wr)^get(cfg, :airDampPower, 1.0))
        end
    end
    tStart = time()
    for n in 1:steps
        for s in 1:3
            mt = momentFunction((n - 3 + s) * dt, cfg.period)
            for c in 1:2, q in 1:nSrc
                j = q + (c - 1) * nSrc + (s - 1) * 2nSrc
                fvals[j] = scale * dens[j] * mt
            end
        end
        mul!(rhs, sys.Lfast, vec(known), -1.0, 0.0)
        mul!(rhs, Rsrc, fvals, 1.0, 1.0)
        corr .= u; u .= 2 .* u .- uPrev; uPrev .= corr          # u ← 2uⁿ − uⁿ⁻¹
        for _ in 1:k
            mul!(res, sys.Afast, u)
            res .= rhs .- res
            applyLumpedFuturePredictor!(corr, sys.predictor, res)
            u .+= corr
        end
        if !isempty(airIdx)
            @inbounds for j in eachindex(airIdx)
                q = airIdx[j]
                u[q] -= airGdt[j] * (u[q] - uPrev[q])          # uPrev holds uⁿ here
            end
        end
        if n % progress == 0 || n == steps
            mul!(res, sys.Afast, u); res .= rhs .- res
            amp, iamp = findmax(abs, u)
            rr = norm(res) / max(norm(rhs), eps())
            push!(resLog, (n, rr, amp))
            el = time() - tStart
            ramp = disk.radius[solidCI[mod1(iamp, Ns)]] / 1e3
            @printf("  %s step %6d/%d t = %7.1f s  max|u| = %.3e m at r = %.0f km  residual %.1e  (%.0f s, ETA %.0f s)\n",
                label, n, steps, n * dt, amp, ramp, rr, el, el / n * (steps - n))
            flush(stdout)
            if !isfinite(amp) || amp > 1e3
                @warn "OPT5 march blew up" label n amp
                stopped = true; lastStep = n; break
            end
        end
        mul!(uFull, sys.Efast, u)
        known[:, :, 1] .= @view known[:, :, 2]
        known[:, :, 2] .= reshape(uFull, Np, NF)
        for j in 1:nrec
            idx, w = rw[j]
            ax = 0.0; az = 0.0
            for q in eachindex(idx)
                ax += w[q] * u[idx[q]]; az += w[q] * u[idx[q] + Ns]
            end
            rawX[n + 1, j] = ax; rawZ[n + 1, j] = az
        end
        if haskey(snapSteps, n)
            snapshots[snapSteps[n]] = Float32.(reshape(hypot.(view(uFull, 1:Np), view(uFull, Np+1:2Np)), sys.shape))
        end
    end
    elapsed = time() - tStart
    # ---- resample to the output axis (linear; dt ≪ outputSampling), rotate to (e_r, e_φ)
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
        x = resample(view(rawX, 1:lastStep+1, j)); z = resample(view(rawZ, 1:lastStep+1, j))
        (ex, ez), (fx, fz) = rec.er[j], rec.eφ[j]
        uVert[:, j] .= x .* ex .+ z .* ez
        uHoriz[:, j] .= x .* fx .+ z .* fz
    end
    @info "$label OPT5 done" dt steps elapsed stopped
    return Dict{String,Any}("time" => times, "uVert" => uVert, "uHoriz" => uHoriz, "snapshots" => snapshots,
        "dt" => dt, "steps" => steps, "elapsed" => elapsed, "stoppedEarly" => stopped, "lastStep" => lastStep,
        "residualLog" => resLog, "corrections" => k, "dx" => dx, "nSourceNodes" => nSrc, "surface" => string(sys.surface),
        "secondsPerStep" => elapsed / max(lastStep, 1))
end

# ---------------------------------------------------------------- comparison with FD3

"Linear interpolation of the columns of u (times t) onto times τ (0 outside)."
function resampleColumns(t, u, τ)
    out = zeros(length(τ), size(u, 2))
    dt = t[2] - t[1]
    for (q, s) in enumerate(τ)
        (s < t[1] || s > t[end]) && continue
        i = clamp(floor(Int, (s - t[1]) / dt) + 1, 1, length(t) - 1)
        w = (s - t[i]) / (t[i+1] - t[i])
        @views out[q, :] .= (1 - w) .* u[i, :] .+ w .* u[i+1, :]
    end
    out
end

"""
FD3 vs OPT5 wiggle section (ground velocity, raw: one scale for the whole panel, shared by both codes).
Traces every `everyDeg` of φ; the panel scale is the 99th percentile of the FD3 trace maxima.
"""
function fdOptSectionFigure(fd, op, pole, comp; everyDeg = 6.0, tmax = SEISMO.duration, gain = 1.2,
        title = "", misfit = nothing)
    τ = collect(0.0:1.0:tmax)
    key = compKey(comp)
    vf = seismoVelocity(resampleColumns(fd["time"], fd[key], τ), 1.0)
    vo = seismoVelocity(resampleColumns(op["time"], op[key], τ), 1.0)
    φ = seismoReceivers.φ
    sel = [j for j in eachindex(φ) if isapprox(mod(φ[j], everyDeg), 0; atol = 1e-6) ||
        isapprox(mod(φ[j], everyDeg), everyDeg; atol = 1e-6)]
    peaks = sort([maximum(abs, @view vf[:, j]) for j in sel])
    ref = peaks[clamp(round(Int, 0.9 * length(peaks)), 1, length(peaks))]
    sp = everyDeg
    fig = Figure(size = (1500, 1900))
    ax = Axis(fig[1, 1]; xlabel = "time (s)", ylabel = "station angle φ (°)", yticks = 0:30:360,
        title = title, titlesize = 15)
    overlayCurves!(ax, pole, SEISMO_DEPTH_KM; phases = ["P", "PP", "PcP", "S", "SS", "ScS", "SKS", "PKP"],
        labels = true, tmax = tmax)
    for (v, col, lw, lab) in ((vf, :black, 0.9, "FD3 (dx 10 km)"), (vo, :red, 0.7, "OPT5"))
        xs = Float64[]; ys = Float64[]
        for j in sel
            append!(xs, τ); push!(xs, NaN)
            append!(ys, φ[j] .+ sp .* gain .* clamp.(v[:, j] ./ ref, -1.5, 1.5)); push!(ys, NaN)
        end
        lines!(ax, xs, ys; color = col, linewidth = lw, label = lab)
    end
    axislegend(ax; position = :rb, framevisible = true)
    xlims!(ax, 0, tmax); ylims!(ax, -sp, 360 + sp)
    if misfit !== nothing
        ax2 = Axis(fig[1, 2]; xlabel = "rel. L2 (OPT5 − FD3)", yticks = 0:30:360, title = "misfit per station")
        lines!(ax2, misfit, φ; color = :black)
        ylims!(ax2, -sp, 360 + sp); xlims!(ax2, 0, max(0.05, min(2.0, 1.1 * maximum(filter(isfinite, misfit)))))
        colsize!(fig.layout, 2, Relative(0.18))
    end
    return fig
end

"""
    fdOptTracesFigure(fd, op, pole; distances, tmax, title)

Single traces, FD3 (black) and OPT5 (red), vertical and horizontal ground velocity at a few
epicentral distances, raw (no normalisation), τ–p P and S times marked.
"""
function fdOptTracesFigure(fd, op, pole; distances = (16, 30, 44, 60, 76), tmax = 1600.0, title = "")
    τ = collect(0.0:1.0:tmax)
    fig = Figure(size = (1400, 260 * length(distances) + 60))
    Label(fig[0, 1:2], title, fontsize = 15, font = :bold)
    for (c, comp) in enumerate((:vert, :horiz))
        vf = seismoVelocity(resampleColumns(fd["time"], fd[compKey(comp)], τ), 1.0)
        vo = seismoVelocity(resampleColumns(op["time"], op[compKey(comp)], τ), 1.0)
        for (r, Δ) in enumerate(distances)
            φ = mod(sourceAngle(pole) + Δ, 360)
            j = argmin(abs.(mod.(seismoReceivers.φ .- φ .+ 180, 360) .- 180))
            ax = Axis(fig[r, c], title = "$(compName(comp)), Δ = $(Δ)°", xlabel = r == length(distances) ? "time (s)" : "",
                ylabel = "m/s")
            lines!(ax, τ, vf[:, j], color = :black, linewidth = 1.0, label = "FD3")
            lines!(ax, τ, vo[:, j], color = :red, linewidth = 1.2, label = "OPT5")
            for ph in ("P", "S")
                i = round(Int, Δ / SEISMO.receiverStepDeg) + 1
                tp = taupPS[ph]["time"][i]
                isfinite(tp) && tp < tmax && vlines!(ax, [tp], color = (:gray, 0.6), linestyle = :dash)
            end
            r == 1 && c == 1 && axislegend(ax, position = :lt)
        end
    end
    fig
end

"""
    firstArrivalMeasure(a, b, t; pre = 20, post = 40, maxLag = 20)

First arrival of trace `a` (FD3 velocity): the first sample above 10 % of the peak of the
150 s that follow the first sample above 1e-3 max|a|. Window −pre/+post s around it;
best-lag cross-correlation of `b` (OPT5) against `a`: (δt = OPT5 − FD3, dlnA = ln(rms b / rms a)
at that lag, cc, onset). Anchored on the trace itself, not on τ–p times.
"""
function firstArrivalMeasure(a, b, t; pre = 20.0, post = 40.0, maxLag = 20.0)
    dt = t[2] - t[1]; n = length(a)
    i1 = findfirst(x -> abs(x) > 1e-3 * maximum(abs, a), a)
    i1 === nothing && return (δt = NaN, dlnA = NaN, cc = NaN, onset = NaN)
    seg = i1:min(i1 + round(Int, 150 / dt), n)
    i0 = i1 - 1 + findfirst(x -> abs(x) > 0.1 * maximum(abs, view(a, seg)), view(a, seg))
    L = round(Int, maxLag / dt)
    w = (i0 - round(Int, pre / dt)):(i0 + round(Int, post / dt))
    (first(w) - L >= 1 && last(w) + L <= n) || return (δt = NaN, dlnA = NaN, cc = NaN, onset = t[i0])
    na = sqrt(sum(abs2, view(a, w)))
    best = (-Inf, 0)
    for ℓ in -L:L
        bb = view(b, w .+ ℓ); nb = sqrt(sum(abs2, bb))
        nb > 0 || continue
        c = sum(view(a, w) .* bb) / (na * nb)
        c > best[1] && (best = (c, ℓ))
    end
    isfinite(best[1]) || return (δt = NaN, dlnA = NaN, cc = NaN, onset = t[i0])
    (δt = best[2] * dt, dlnA = log(sqrt(sum(abs2, view(b, w .+ best[2]))) / na), cc = best[1], onset = t[i0])
end

"Relative L2 per station of ground velocity, OPT5 vs FD3, on [0, tmax] (and excluding the 10° around the source)."
function relativeL2(fd, op, comp; tmax = SEISMO.duration)
    τ = collect(0.0:1.0:tmax)
    key = compKey(comp)
    vf = seismoVelocity(resampleColumns(fd["time"], fd[key], τ), 1.0)
    vo = seismoVelocity(resampleColumns(op["time"], op[key], τ), 1.0)
    [norm(vo[:, j] .- vf[:, j]) / max(norm(vf[:, j]), eps()) for j in axes(vf, 2)]
end
