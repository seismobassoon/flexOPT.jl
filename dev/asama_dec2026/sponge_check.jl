# dev/asama_dec2026/sponge_check.jl -- check of the src/ velocity sponge (CerjanBoundarySpec kind, 9 Dec 2026)
#
#   FLEXOPT_CPU_RECIPE=1 julia --project=. -t 4 dev/asama_dec2026/sponge_check.jl
#
# 1. velocitySponge(spec, shape) = the formula used by dev/rawil and dev/asama (padding nodes, G = exp(-d·dist²)).
# 2. A small homogeneous 3-D OPT3 box (no free surface), point force, Cerjan padding on all six faces,
#    marched with src propagateLinearSystem (predictor-corrector, lumped predictor):
#    kind = :velocity (operator without weights + sponge in the marcher) vs :displacement (old).
#    Printed: the largest |u| inside the physical box every 0.5 s. Both must be stable; the sponge
#    must be carried by the prepared (and the cached) operator.

include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))
include(joinpath(flexopt_root, "src", "commonBatchs.jl"))
using .commonBatchs
include(joinpath(flexopt_root, "src", "batchFiles", "batchGPU.jl"))
include(joinpath(flexopt_root, "src", "flexOPT.jl"))
using .flexOPT
using .flexOPT: CerjanBoundarySpec, BoundaryConditionSet, getModelPoints, numericalOperatorConstruction,
    prepareLinearSystem, volumeOperatorKey, cachedVolumeOperator, propagateLinearSystem
include(joinpath(flexopt_root, "helpers", "cutCellElastic3D.jl"))
using Printf, LinearAlgebra, SparseArrays, Statistics

# ---- 1. formula
spec = CerjanBoundarySpec((3, 3, 3), (3, 3, 0); damping=0.01)
@assert spec.kind === :velocity
sp = flexOPT.velocitySponge(spec, (10, 10, 8))
LI = LinearIndices((10, 10, 8)); ref = Dict{Int,Float64}()
for I in CartesianIndices((10, 10, 8))
    Im = I - CartesianIndex(3, 3, 3)
    d2 = sum(max(0, 1 - Im[d], Im[d] - (4, 4, 5)[d])^2 for d in 1:3)
    d2 > 0 && (ref[LI[I]] = exp(-0.01 * d2))
end
@assert Dict(zip(sp.idx, sp.G)) == ref
@assert flexOPT.velocitySponge(CerjanBoundarySpec((3, 3, 3), (3, 3, 0); kind=:displacement), (10, 10, 8)) === nothing
@assert flexOPT.operator_cerjan_damping(spec) == 0 && flexOPT.operator_cerjan_damping(CerjanBoundarySpec((1,), (1,); damping=0.2, kind=:displacement)) == 0.2
println("1. velocitySponge formula: OK (", length(sp.idx), " padding nodes)")

# ---- 2. small box
setup = cutCell3DSetup(; scheme="OPT3")
n, P = (16, 16, 16), 8
Nw = n .+ 2P
dx, vp, vs, rho = 500.0, 6000.0, 3460.0, 2700.0
dt = 0.2 * dx / (sqrt(3) * vp)
s2 = (dt / dx)^2
models = [ones(n), fill((vp^2 - 2vs^2) * s2, n), fill(vs^2 * s2, n)]   # physical box: the Cerjan padding is added by the operator (whole grid Nw)
tm = setup.recipe["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
family = (models=models, modelPoints=getModelPoints(models[1], 3, tm), Δ=(1.0, 1.0, 1.0, 1.0), modelName="spongeCheck")
Nt = round(Int, parse(Float64, get(ENV, "SPONGE_CHECK_T", "6.0")) / dt)
f0 = 1.0; t0 = 1.2
results = Dict{Symbol,Any}()
for kind in (:velocity, :displacement)
    cj = CerjanBoundarySpec((P, P, P), (P, P, P); damping=0.12 / P^2, kind=kind)
    key = volumeOperatorKey(setup.parameters, models; shape=Nw, Δ=family.Δ, cerjan=cj, modelName=family.modelName,
        representation="matrixfree")
    vol, info = cachedVolumeOperator(key; label="spongeCheck2_$(kind)") do
        prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec" => setup.recipe,
            "modelFam" => family, "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing,
            "boundaryConditions" => BoundaryConditionSet(free_surface=nothing, cerjan=cj, material_mask=nothing),
            "representation" => "matrixfree"))["numOperators"])
    end
    # reload from the cache: the sponge must survive pack/unpack
    vol2, _ = cachedVolumeOperator(() -> error("not cached"), key; label="spongeCheck2_$(kind)")
    @assert (vol2.sponge === nothing) == (kind === :displacement)
    kind === :velocity && @assert vol2.sponge.idx == vol.sponge.idx && vol2.sponge.G == vol.sponge.G
    @assert Tuple(vol.spaceShape) == Nw
    @printf("2. %-12s operator %s in %.0f s, sponge %s\n", kind, info.loaded ? "loaded" : "built", info.seconds,
        vol.sponge === nothing ? "none (weights in the operator)" : "$(length(vol.sponge.idx)) nodes")
    src = zeros(vol.NforcePoints, vol.NForceField, Nt + vol.timePointsUsedForOneStep)
    centre = LinearIndices(Nw)[(Nw .÷ 2)...]
    for k in axes(src, 3)
        t = (k - vol.timePointsUsedForOneStep) * dt
        src[centre, 3, k] = flexOPT.Ricker(t, t0, f0) * dt^2 / rho
    end
    scheme = Symbol(get(ENV, "SPONGE_CHECK_SCHEME", "predictor_corrector"))
    r = propagateLinearSystem(vol2, Nt, dt; sourceFull=src, output_stride=round(Int, 0.5 / dt),
        scheme=scheme, predictor_mode=:lumped_future,
        sponge=(get(ENV, "SPONGE_CHECK_OFF", "0") == "1" ? nothing : vol2.sponge), corrector_iterations=3, residual_stride=50)
    if scheme === :predictor_corrector
        rr = filter(isfinite, r.predictor_corrector.relative_residuals)
        @printf("   %s: corrector relative residual median %.1e max %.1e\n", kind, median(rr), maximum(rr))
    end
    @printf("   %s: marching %.0f s\n", kind, r.timing.total_wall_time_s)
    inner = (P+1:P+n[1], P+1:P+n[2], P+1:P+n[3])
    amp = [maximum(abs, selectdim(r.history, 5, k)[inner..., :]) for k in axes(r.history, 5)]
    c0 = Nw .÷ 2
    near = [maximum(abs, selectdim(r.history, 5, k)[c0[1]-2:c0[1]+2, c0[2]-2:c0[2]+2, c0[3]-2:c0[3]+2, :]) for k in axes(r.history, 5)]
    println("   ", kind, " max|u| within 1 km of the source: ", join([@sprintf("%.2e", a) for a in near], " "))
    results[kind] = (times=r.times, amp=amp, stopped=r.stopped_early)
end
println("   t (s)   max|u| inside: velocity   displacement")
for k in eachindex(results[:velocity].times)
    @printf("  %6.2f   %.3e   %.3e\n", results[:velocity].times[k], results[:velocity].amp[k], results[:displacement].amp[k])
end
@assert !results[:velocity].stopped && !results[:displacement].stopped
println("sponge check: OK")
