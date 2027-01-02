# helpers/cutCellElastic3D.jl -- the 3-D free-surface chain of dev/cutCells/run3D.jl,
# packaged for the 3-D dev runs on real models (Rawil first, then Japan Trench, Greenland).
# (Claude-authored, 4 Dec 2026; src/ is not modified.)
#
# This is the chain validated against SPECFEM3D in dev/cutCells (README §3-D, errors.csv:
# flat3D 3-4 %, oblique10/20 4-5 % for cut cells; zigzag = same operators on the stair-step
# level set). It replaces the Dietrich mirror of helpers/greenlandIceWater.jl
# (apply_free_surface_3d), which is a strong-form FD closure and must not be used with the
# weak-form OPT operators.
#
# Copied from run3D.jl, same arithmetic:
#   * recipe: famousEquations("3DsismoTimeIsoHeteroForce"), weak form,
#     taylor_inverse_mode = :weak_operator_optimized, recipe cache version 9 (data/semiSymbolic);
#   * level set -> CutCellGeometry (cut | zigzag) -> cutCellRows (Cerjan weight re-applied on
#     past-time columns of padding points) -> installRows -> applyAggregation (void nodes
#     extended) -> pinRows (far void) -> condensation u = E u_r on the material nodes;
#   * march: A_r u_r = -L_r u_known + R_r f, BiCGStab right-preconditioned by the lumped
#     blocks, tolerance 1e-10.
# Plain functions in Main (as run3D.jl). Needs flexOPT, commonBatchs (myProduceOrLoad) and
# `backend` (src/batchFiles/batchGPU.jl) loaded first.

using StaticArrays, SparseArrays, LinearAlgebra, Printf

"""
    cutCell3DSetup(; scheme="OPT3")

Recipe, cut-cell scheme and void-extension settings exactly as dev/cutCells (env.jl, run3D.jl).
ENV FLEXOPT_CPU_RECIPE=1 uses the Float64 CPU recipe entry (recommended: Float64 self-check).
"""
function cutCell3DSetup(; scheme::AbstractString="OPT3")
    scheme in ("OPT3", "OPT5", "OPT7") || error("scheme must be OPT3, OPT5 or OPT7 (trial)")
    half = Dict("OPT3" => 1, "OPT5" => 2, "OPT7" => 3)[scheme]
    flexOPT.set_default_form!(:weak)
    p = Dict{String,Any}(
        "famousEquationType" => "3DsismoTimeIsoHeteroForce",
        "Δ" => (1.0, 1.0, 1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1,
        "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => 2,
        "variationalForm" => flexOPT.DEFAULT_FORM[],
        "taylor_inverse_mode" => :weak_operator_optimized,
        "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
        "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
        "recipe_backend" => backend,
    )
    if half > 1                              # dev/cutCells/env.jl schemeParameters
        p["orderBspace"] = 1
        p["pointsInSpace"] = 2half + 1
        p["fieldItpl"] = merge(p["fieldItpl"], (offsetSpace=Float64(half),))
        p["materItpl"] = merge(p["materItpl"], (offsetSpace=Float64(half),))
    end
    cacheParameters = Dict{String,Any}(k => v for (k, v) in p if k != "recipe_backend")
    cacheParameters["recipe_cache_version"] = 9
    get(ENV, "FLEXOPT_CPU_RECIPE", "0") == "1" && (cacheParameters["recipe_backend_resolved"] = "cpu")
    recipe = myProduceOrLoad(cacheParameters, "semiSymbolic", "elastic3D_$(scheme)") do config
        runtime = Dict{String,Any}(config)
        pop!(runtime, "hash_id", nothing)
        pop!(runtime, "recipe_cache_version", nothing)
        runtime["recipe_backend"] = backend
        flexOPT.makeOPTsemiSymbolic(runtime)
    end
    recette = recipe["recette"]
    backendType = hasproperty(recette, :recipe_backend_type) ? string(recette.recipe_backend_type) : "unknown"
    float64 = occursin("CPU", backendType)
    float64 || @warn "volume recipe built with $backendType (Float32): self-check at Float32 precision; FLEXOPT_CPU_RECIPE=1 rebuilds it in Float64 on the CPU"
    # one BLAS thread when Julia is threaded (run3D.jl: OpenBLAS threads steal the cores)
    BLAS.set_num_threads(parse(Int, get(ENV, "FLEXOPT_BLAS_THREADS", Threads.nthreads() > 1 ? "1" : string(Sys.CPU_THREADS))))
    return (parameters=p, recipe=recipe, scheme=flexOPT.CutCellScheme(p), name=scheme,
        reach=half,
        extension=Symbol(get(ENV, "FLEXOPT_CUT_EXTENSION", half > 1 ? "cubic" : "linear")),
        selfCheckTolerance=float64 ? 1e-8 : 2e-5)
end

"Lumped-future inverse blocks; at `diagonalPoints` only the point's own coefficients (run3D.jl)."
function cutCell3DPredictorBlocks(A::SparseMatrixCSC, NF::Int, NP::Int, diagonalPoints::BitVector)
    blocks = zeros(NF, NF, NP)
    rv, nzv = rowvals(A), nonzeros(A)
    for c in 1:size(A, 2)
        unknownField = (c - 1) ÷ NP + 1
        colPoint = (c - 1) % NP + 1
        for k in nzrange(A, c)
            r = rv[k]
            point = (r - 1) ÷ NF + 1
            (diagonalPoints[point] && point != colPoint) && continue
            blocks[(r - 1) % NF + 1, unknownField, point] += nzv[k]
        end
    end
    inverse = similar(blocks)
    worst = 0.0
    for p in 1:NP
        B = SMatrix{3,3}(@view blocks[:, :, p])
        inverse[:, :, p] .= inv(B)
        worst = max(worst, cond(B))
    end
    (npoints=NP, nfield=NF, inverse_blocks=inverse, worstCondition=worst)
end

"Right-preconditioned BiCGStab for A x = b with the lumped blocks P (run3D.jl bicgstabLumped!)."
function cutCell3DBiCGStab!(x, A, b, P, w; tol=1e-10, maxit=60)
    nb = max(norm(b), eps())
    mul!(w.r, A, x); w.r .= b .- w.r
    rel = norm(w.r) / nb
    rel <= tol && return 0, rel
    w.rhat .= w.r; w.p .= 0; w.v .= 0
    ρ = α = ω = 1.0
    for it in 1:maxit
        ρnew = dot(w.rhat, w.r)
        β = (ρnew / ρ) * (α / ω); ρ = ρnew
        w.p .= w.r .+ β .* (w.p .- ω .* w.v)
        flexOPT.applyLumpedFuturePredictor!(w.y, P, w.p)
        mul!(w.v, A, w.y)
        α = ρ / dot(w.rhat, w.v)
        w.s .= w.r .- α .* w.v
        if norm(w.s) / nb <= tol
            x .+= α .* w.y
            return it, norm(w.s) / nb
        end
        flexOPT.applyLumpedFuturePredictor!(w.z, P, w.s)
        mul!(w.t, A, w.z)
        ω = dot(w.t, w.s) / dot(w.t, w.t)
        x .+= α .* w.y .+ ω .* w.z
        w.r .= w.s .- ω .* w.t
        rel = norm(w.r) / nb
        rel <= tol && return it, rel
    end
    return maxit, rel
end

"""
    cutCell3DSystem(setup, volume, ls, modelsWhole; geometry=:cut, padLower, Nmodel,
                    cerjanDamping, selfCheckNode, sourceColumns)

From the prepared volume operator (with Cerjan padding) and the level set `ls` on the WHOLE
grid (φ ≤ 0 = solid), build the condensed system of run3D.jl. `modelsWhole` = the scaled
models (ρ, λ, μ) on the whole grid (padding = edge values), the ones the cut rows integrate.
`sourceColumns` = columns of R_force that carry the source (point + NFP(c-1) + NFP NFF(s-1)).
"""
function cutCell3DSystem(setup, volume, ls, modelsWhole; geometry::Symbol=:cut,
        padLower::CartesianIndex{3}, Nmodel::NTuple{3,Int}, cerjanDamping::Real,
        selfCheckNode::CartesianIndex{3}, sourceColumns::Vector{Int})
    geometry in (:cut, :zigzag) || error("geometry must be :cut or :zigzag")
    Nwhole = volume.spaceShape
    NP, NF = volume.NpointsSpace, volume.NField
    tGeom = @elapsed geom = flexOPT.CutCellGeometry(ls; maxDegree=setup.scheme.maxDegree, zigzag=(geometry === :zigzag))
    solid = flexOPT.sideMask(geom.levelSet)
    cut = flexOPT.cutNodes(geom)
    cutSet = Set(cut)
    aggregation = flexOPT.legacyCutCells().sliverAggregation(geom; extension=setup.extension, reach=setup.reach, maxSteps=setup.reach + 3)
    extended = Set(a.node for a in aggregation)
    farVoid = [I for I in CartesianIndices(Nwhole) if !solid[I] && !(I in cutSet) && !(I in extended)]
    nMerged = count(a -> a.aggregate, aggregation)
    @printf("  geometry (%s) %.0f s: %d cut nodes (%d solid), %d void merged, %d extended, %d pinned\n", geometry, tGeom,
        length(cut), count(I -> solid[I], cut), nMerged, length(aggregation) - nMerged, length(farVoid))

    selfCheck = flexOPT.cutCellSelfCheck(setup.scheme, volume, modelsWhole, selfCheckNode)
    worstSelf = maximum(values(selfCheck))
    @printf("  self-check (cut rows of an uncut node vs volume rows): %.1e\n", worstSelf)
    worstSelf < setup.selfCheckTolerance || error("cut-cell rows of an uncut node differ from the volume rows: $selfCheck")
    println("  computing cut-cell rows for $(length(cut)) nodes ..."); flush(stdout)
    tRows = @elapsed rows = flexOPT.cutCellRows(setup.scheme, geom, cut, modelsWhole, volume)
    CIw = CartesianIndices(Nwhole)
    nWeighted = 0
    for (row, entries) in rows.L                       # Cerjan weight on past-time columns of padding points
        for k in eachindex(entries)
            col, v = entries[k]
            Im = CIw[(col - 1) % NP + 1] - padLower
            d2 = sum(max(0, 1 - Im[d], Im[d] - Nmodel[d])^2 for d in 1:3)
            d2 > 0 && (entries[k] = (col, v * exp(-cerjanDamping * d2)); nWeighted += 1)
        end
    end
    @printf("  cut-cell rows %.0f s (%d L entries Cerjan-weighted)\n", tRows, nWeighted)
    system = flexOPT.pinRows(flexOPT.legacyCutCells().applyAggregation(flexOPT.installRows(volume, rows), aggregation), farVoid)
    rows = nothing

    # condensation: u = E u_r on the material nodes; extended void u_v = Σ w u_J, far void u = 0
    LIw = LinearIndices(Nwhole)
    solidPts = [LIw[I] for I in CartesianIndices(Nwhole) if solid[I]]
    Ns = length(solidPts)
    reduced = zeros(Int, NP); reduced[solidPts] .= 1:Ns
    Ei, Ej, Ev = Int[], Int[], Float64[]
    for f in 1:NF, (k, p) in enumerate(solidPts)
        push!(Ei, p + (f - 1) * NP); push!(Ej, k + (f - 1) * Ns); push!(Ev, 1.0)
    end
    for a in aggregation, f in 1:NF, (J, w) in a.extension
        kJ = reduced[LIw[J]]
        kJ > 0 || error("extension of $(a.node) reads a void node $J")
        push!(Ei, LIw[a.node] + (f - 1) * NP); push!(Ej, kJ + (f - 1) * Ns); push!(Ev, w)
    end
    E = sparse(Ei, Ej, Ev, NP * NF, Ns * NF)
    rowsS = [(p - 1) * NF + e for p in solidPts for e in 1:NF]
    tCond = @elapsed begin
        Ar = system.A_unknown[rowsS, :] * E
        Lr = system.L_known[rowsS, :]
        Rsrc = system.R_force[rowsS, sourceColumns]
    end
    system = nothing; GC.gc()
    tPred = @elapsed predictor = cutCell3DPredictorBlocks(Ar, NF, Ns, falses(Ns))
    @printf("  condensed system: %d material nodes (%.0f s); predictor %.0f s, worst block condition %.2e\n",
        Ns, tCond, tPred, predictor.worstCondition)
    spmv = flexOPT.spmvKind()
    radius = setup.reach
    ArOp = flexOPT.fastSpMV(Ar, spmv; shape=Nwhole, NE=NF, radius=radius, rowPoints=solidPts, colPoints=solidPts)
    LrOp = flexOPT.fastSpMV(Lr, spmv; shape=Nwhole, NE=NF, radius=radius, rowPoints=solidPts, colPoints=1:NP)
    @printf("  sparse products: %s, %d threads; max RSS %.1f GB\n", spmv, Threads.nthreads(), Sys.maxrss() / 2^30)
    return (Ar=ArOp, Lr=LrOp, Rsrc=Rsrc, E=E, predictor=predictor, solid=solid, extended=extended,
        solidPts=solidPts, Ns=Ns, NP=NP, NF=NF, Nwhole=Nwhole, geometry=geometry,
        sponge=(hasproperty(volume, :sponge) ? volume.sponge : nothing),   # velocity sponge of the operator's CerjanBoundarySpec
        stats=(nCut=length(cut), nMerged=nMerged, nExtended=length(aggregation) - nMerged,
               nPinned=length(farVoid), selfCheck=worstSelf, rowsTime=tRows, spmv=spmv))
end

"""
    cutCell3DMarch(sys, steps, dt; forceValues!, onStep!, tol=1e-10, maxit=60, blowup=1e8, sponge=:auto)

March of run3D.jl. `forceValues!(fvals, n)` fills the source values (columns of sys.Rsrc) for
the solve of u(n dt); `onStep!(u, n)` receives the full field u (point + NP (field-1)).
`sponge = :auto` uses the velocity sponge of the volume operator (CerjanBoundarySpec kind
:velocity, the default since 9 Dec 2026); `nothing` = none; or an explicit (idx, G).
With the velocity sponge, give `cutCell3DSystem` cerjanDamping = operator_cerjan_damping(spec) = 0.
"""
function cutCell3DMarch(sys, steps::Int, dt::Real; forceValues!::Function, onStep!::Function,
        tol=1e-10, maxit=60, blowup=1e8, sponge=:auto)
    sponge === :auto && (sponge = hasproperty(sys, :sponge) ? sys.sponge : nothing)
    NP, NF, Ns = sys.NP, sys.NF, sys.Ns
    known = zeros(NP, NF, 2)
    nr = Ns * NF
    ur = zeros(nr); rhs = zeros(nr); u = zeros(NP * NF)
    work = (r=zeros(nr), rhat=zeros(nr), p=zeros(nr), v=zeros(nr), s=zeros(nr), t=zeros(nr), y=zeros(nr), z=zeros(nr))
    fvals = zeros(size(sys.Rsrc, 2))
    iters = zeros(Int, steps); resid = zeros(steps)
    t0 = time(); lastStep = steps; stopped = false
    for n in 1:steps
        forceValues!(fvals, n)
        mul!(rhs, sys.Lr, vec(known), -1.0, 0.0)
        mul!(rhs, sys.Rsrc, fvals, 1.0, 1.0)
        used, rel = cutCell3DBiCGStab!(ur, sys.Ar, rhs, sys.predictor, work; tol=tol, maxit=maxit)
        iters[n] = used; resid[n] = rel
        mul!(u, sys.E, ur)
        if sponge !== nothing                     # damp only the increment on the padding nodes
            @inbounds for c in 1:NF, (k, i) in enumerate(sponge.idx)
                j = i + (c - 1) * NP
                u[j] = known[i, c, 2] + sponge.G[k] * (u[j] - known[i, c, 2])
            end
        end
        amp = maximum(abs, u)
        if !isfinite(amp) || amp > blowup
            @warn "stopping: blow-up" n amp
            stopped = true; lastStep = n - 1; break
        end
        known[:, :, 1] .= @view known[:, :, 2]
        known[:, :, 2] .= reshape(u, NP, NF)
        onStep!(u, n)
        if n % max(1, steps ÷ 20) == 0
            el = time() - t0
            @printf("  step %5d / %d  t = %6.2f s  max|u| %.2e  BiCGStab it %d res %.1e  (%.0f s, ETA %.0f s)\n",
                n, steps, n * dt, amp, used, rel, el, el / n * (steps - n))
        end
    end
    return (iterations=iters[1:max(lastStep, 1)], residuals=resid[1:max(lastStep, 1)],
        marchTime=time() - t0, stopped=stopped, lastStep=lastStep)
end

"Trilinear weights and the 8 whole-grid nodes around p (run3D.jl)."
function cutCell3DTrilinear(xw, yw, zw, p)
    h = xw[2] - xw[1]
    f = ((p[1] - xw[1]) / h, (p[2] - yw[1]) / h, (p[3] - zw[1]) / h)
    i0 = floor.(Int, f) .+ 1
    a = f .- (i0 .- 1)
    nodes = CartesianIndex{3}[]; w = Float64[]
    for di in 0:1, dj in 0:1, dk in 0:1
        push!(nodes, CartesianIndex(i0[1] + di, i0[2] + dj, i0[3] + dk))
        push!(w, (di == 1 ? a[1] : 1 - a[1]) * (dj == 1 ? a[2] : 1 - a[2]) * (dk == 1 ? a[3] : 1 - a[3]))
    end
    nodes, w
end
