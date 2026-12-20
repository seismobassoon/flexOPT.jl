#!/usr/bin/env julia
#
# helpers/cmame/paper_figures/hill3DField.jl   (Claude-authored, 16 Dec 2026)
#
# 3-D wavefield for the illustration figure of the CMAME paper (owner, 16 Dec: "wavefront en 3D
# avec une topo courbe", replacing OPT.png): elastic 3-D, OPT3 cut cells under a Gaussian hill,
# vertical point force at 6 km depth, lumped explicit march (extrapolated start, k corrections).
# Same machinery as dev/cutCells/run3D.jl (its set-up part is included verbatim: recipe,
# CutCellScheme, predictor and march helpers); only the geometry (a curved surface instead of a
# plane) and the output (wavefield snapshots instead of receivers) differ.
#
# Output: helpers/cmame/paper_figures/data/hill3D/hill3D_field.jld2 (grids, solid mask, surface,
#         u_x, u_y, u_z on the whole grid at the snapshot times).
#
# Usage (repository root):
#   FLEXOPT_CPU_RECIPE=1 FLEXOPT_MARCH=bicgstab julia --project=. -t 8 helpers/cmame/paper_figures/hill3DField.jl
# (20 Dec 2026: σ·n = 0 ghosts band 5 + transposed test, implicit march (BiCGStab), CFL 0.3; the explicit march
#  with ghosts on a curved 3-D surface needs a predictor that includes the transposed rows. Earlier version:
#  legacy aggregation + lumped march.)

import Pkg
global flexopt_root = normpath(joinpath(@__DIR__, "..", "..", ".."))
Pkg.activate(flexopt_root; io=devnull)
empty!(ARGS)                      # run3D's set-up reads ARGS (case list, --small, ...)

# set-up part of run3D.jl (everything before `function run3D`), included as is
let path = joinpath(flexopt_root, "dev", "cutCells", "run3D.jl")
    src = read(path, String)
    cut = findfirst("function run3D(case)", src)
    include_string(Main, src[1:first(cut)-1], path)
end

const H3 = (height=2500.0, width=3000.0, centre=(3000.0, 2000.0),    # Gaussian hill (m)
    snapshots=[3.0, 3.6, 4.2, 4.8], duration=4.9)

hillSurface(x, y) = H3.height * exp(-((x - H3.centre[1])^2 + (y - H3.centre[2])^2) / (2H3.width^2))
hillPhi(x, y, z) = z - hillSurface(x, y)                     # material where φ ≤ 0

function hillGrid(; dx=GC3.dx, padding=GC3.cerjanCells, halfWidth=GC3.halfWidth, below=GC3.below)
    W = halfWidth
    x = collect(-W:dx:W); y = collect(-W:dx:W)
    top = H3.height
    z = collect((-GC3.sourceDepth - below):dx:(ceil(top / dx) * dx + GC3.voidCapCells * dx))
    P = padding * dx
    (x=x, y=y, z=z, xw=collect((x[1] - P):dx:(x[end] + P)), yw=collect((y[1] - P):dx:(y[end] + P)),
     zw=collect((z[1] - P):dx:z[end]))
end

function runHill3D()
    dx = GC3.dx
    # 20 Dec 2026 (Nobu): σ·n = 0 ghosts + implicit march (BiCGStab); CFL 0.3 (ENV CMAME_CFL)
    dt = parse(Float64, get(ENV, "CMAME_CFL", "0.3")) * dx / GC3.vp
    g = hillGrid()
    Nmodel = (length(g.x), length(g.y), length(g.z))
    Nwhole = (length(g.xw), length(g.yw), length(g.zw))
    P = GC3.cerjanCells
    padLower = CartesianIndex(P, P, P)
    @printf("  model %s, whole %s (%.2f M nodes), Δx = %g m, Δt = %.5f s\n",
        string(Nmodel), string(Nwhole), prod(Nwhole) / 1e6, dx, dt)

    scale2 = (dt / dx)^2
    mk(v, n) = fill(v, n)
    models = [mk(1.0, Nmodel), mk((GC3.vp^2 - 2GC3.vs^2) * scale2, Nmodel), mk(GC3.vs^2 * scale2, Nmodel)]
    modelsWhole = [mk(1.0, Nwhole), mk((GC3.vp^2 - 2GC3.vs^2) * scale2, Nwhole), mk(GC3.vs^2 * scale2, Nwhole)]
    damping = 3.0 / P^2
    cerjan = CerjanBoundarySpec((P, P, P), (P, P, 0); damping=damping)
    timeMarching = recipe3D["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
    family = (models=models, modelPoints=getModelPoints(models[1], 3, timeMarching),
        Δ=(1.0, 1.0, 1.0, 1.0), modelName="hill3D_illustration")
    tBuild = @elapsed volume = prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}(
        "optRec" => recipe3D, "modelFam" => family, "absorbingBoundaries" => nothing,
        "maskedRegionInSpace" => nothing,
        "boundaryConditions" => BoundaryConditionSet(free_surface=nothing, cerjan=cerjan, material_mask=nothing),
        "representation" => "matrixfree"))["numOperators"])
    NP, NF = volume.NpointsSpace, volume.NField
    @printf("  volume operator %.1f s\n", tBuild)

    ls = flexOPT.levelSetFromFunction(r -> hillPhi(r[1], r[2], r[3]), (g.xw, g.yw, g.zw))
    tGeom = @elapsed geom = flexOPT.CutCellGeometry(ls; maxDegree=scheme3D.maxDegree, zigzag=false)
    solid = flexOPT.sideMask(geom.levelSet)
    cut = flexOPT.cutNodes(geom)
    cutSet = Set(cut)
    # σ·n = 0 ghosts (src/cutCells/ghostBoundaries.jl, band 5), transposed test (as dev/stencilKernel/lumpedMarch.jl)
    tGhost = @elapsed begin
        Eg, _ = flexOPT.ghostMapElastic((g.xw, g.yw, g.zw), solid, p -> ghostFoot3D(hillPhi, p; h=1e-3 * dx),
            _ -> ((GC3.vp^2 - 2GC3.vs^2), GC3.vs^2); fit=flexOPT.GhostFit(band=5))
        rowMask = flexOPT.supportRowMask(geom; side=:minus)
    end
    @printf("  geometry %.0f s: %d cut nodes; ghosts %.1f s (%d entries)\n", tGeom, length(cut), tGhost, nnz(Eg))
    # rows once per cut configuration, translated (dev/cutCells/cutRowsDedup.jl, 17 Dec 2026)
    tRows = @elapsed rows = ROWS_DEDUP3D ? cutCellRowsDedup(scheme3D, geom, cut, modelsWhole, volume) :
        flexOPT.cutCellRows(scheme3D, geom, cut, modelsWhole, volume)
    CIw = CartesianIndices(Nwhole)
    one3, Nm = CartesianIndex(1, 1, 1), CartesianIndex(Nmodel)
    for (row, entries) in rows.L
        for k in eachindex(entries)
            col, v = entries[k]
            Im = CIw[(col - 1) % NP + 1] - padLower
            d2 = distance2_point_to_box(Im, one3, Nm)
            d2 > 0 && (entries[k] = (col, v * exp(-damping * d2)))
        end
    end
    @printf("  cut-cell rows %.0f s\n", tRows)
    system = flexOPT.installRows(volume, rows)
    volume = nothing; rows = nothing; GC.gc()

    LIw = LinearIndices(Nwhole)
    solidPts = [LIw[I] for I in CartesianIndices(Nwhole) if solid[I]]
    Ns = length(solidPts)
    reduced = zeros(Int, NP); reduced[solidPts] .= 1:Ns
    E = Eg
    # test side transposed: Tt = Q Eᵀ D Π (Π: residual -> column ordering, Q: field-major -> point-major)
    Π = sparse([lp + (f - 1) * NP for lp in 1:NP for f in 1:NF], [(lp - 1) * NF + f for lp in 1:NP for f in 1:NF], ones(NF * NP), NF * NP, NF * NP)
    Q = sparse([(k - 1) * NF + f for f in 1:NF for k in 1:Ns], [k + (f - 1) * Ns for f in 1:NF for k in 1:Ns], ones(NF * Ns), NF * Ns, NF * Ns)
    Tt = Q * sparse(E') * Diagonal(repeat(Float64.(rowMask), NF)) * Π
    Ar = Tt * system.A_unknown * E
    Lr = Tt * system.L_known
    predictor = predictorBlocks(Ar, NF, Ns, falses(Ns))
    ArOp = flexOPT.fastSpMV(Ar, "csr")
    LrOp = flexOPT.fastSpMV(Lr, "csr")

    # vertical point force (Gaussian weights) at (0, 0, -6 km)
    specs = case3DSourceWeights("flat3D", g.x, g.y, g.z)
    n = [0.0, 0.0, 1.0]
    NFP, NFF = system.NforcePoints, system.NForceField
    srcCols = Int[]; srcVals = Float64[]
    for (i, j, k, w) in specs
        Iw = CartesianIndex(i, j, k) + padLower
        solid[Iw] || error("source touches the void")
        lp = LIw[Iw]
        for s in 1:3, c in 1:3
            push!(srcCols, lp + (c - 1) * NFP + (s - 1) * NFP * NFF)
            push!(srcVals, w * n[c])
        end
    end
    Rsrc = Tt * system.R_force[:, srcCols]
    system = nothing; GC.gc()
    sourceScale = GC3.force * dt^2 / (GC3.rho * dx^3)
    slotOf = repeat(repeat(1:3, inner=3), length(specs))

    steps = ceil(Int, H3.duration / dt)
    snapSteps = [round(Int, t / dt) for t in H3.snapshots]
    known = zeros(NP, NF, 2)
    nr = Ns * NF
    ur = zeros(nr); urm1 = zeros(nr); rhs = zeros(nr); u = zeros(NP * NF)
    work = (r=zeros(nr), rhat=zeros(nr), p=zeros(nr), v=zeros(nr), s=zeros(nr), t=zeros(nr), y=zeros(nr), z=zeros(nr))
    fvals = zeros(length(srcCols))
    snaps = Dict{Float64,Array{Float64,4}}()
    t0 = time()
    for nstep in 1:steps
        for q in eachindex(fvals)
            fvals[q] = sourceScale * srcVals[q] * gc3Ricker((nstep - 3 + slotOf[q]) * dt)
        end
        mul!(rhs, LrOp, vec(known), -1.0, 0.0)
        mul!(rhs, Rsrc, fvals, 1.0, 1.0)
        if MARCH3D == "lumped"
            work.p .= ur; ur .= 2 .* ur .- urm1; urm1 .= work.p
            richardsonLumped!(ur, ArOp, rhs, predictor, work, CORRECTIONS3D; guess=true)
        else
            bicgstabLumped!(ur, ArOp, rhs, predictor, work; tol=pc3D.tolerance, maxit=pc3D.maxIterations)
        end
        mul!(u, E, ur)
        amp = maximum(abs, u)
        (!isfinite(amp) || amp > 1e8) && error("blow-up at step $nstep")
        known[:, :, 1] .= @view known[:, :, 2]
        known[:, :, 2] .= reshape(u, NP, NF)
        k = findfirst(==(nstep), snapSteps)
        if k !== nothing
            snaps[H3.snapshots[k]] = reshape(copy(u), Nwhole..., NF)
        end
        nstep % max(1, steps ÷ 10) == 0 && @printf("  step %d / %d  t = %.2f s  max|u| %.2e  (%.0f s)\n",
            nstep, steps, nstep * dt, amp, time() - t0)
    end
    out = joinpath(@__DIR__, "data", "hill3D")
    mkpath(out)
    f = joinpath(out, "hill3D_field.jld2")
    jldsave(f; xw=g.xw, yw=g.yw, zw=g.zw, x=g.x, y=g.y, z=g.z, solid=Array(solid),
        times=H3.snapshots, snaps=[snaps[t] for t in H3.snapshots], hill=collect(H3.height .* (1, 1)),
        hillParams=(height=H3.height, width=H3.width, centre=H3.centre), source=(0.0, 0.0, -GC3.sourceDepth),
        scheme=CUT_SCHEME, march=MARCH_LABEL3D, dt=dt, buildSeconds=tBuild, marchSeconds=time() - t0)
    println("saved ", f)
end

runHill3D()
