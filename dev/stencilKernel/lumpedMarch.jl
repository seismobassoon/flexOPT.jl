# dev/stencilKernel/lumpedMarch.jl -- perf step 3: lumped explicit step on a condensed cut-cell system
#
# Same march as dev/cutCells/run3D.jl FLEXOPT_MARCH=lumped, for any prepared system (1-D, 2-D, 3-D):
#   * condensation of the void constraints: u = E u_r, u_r = unknowns of the material nodes,
#     extended / merged void nodes u_v = Σ w u_J (aggregation), pinned far void u = 0;
#   * A_r u_r = -L_r u_known + R_r f, rows of the material nodes only;
#   * lumped-future blocks P of A_r (one NF×NF block per material point: sum of its row's
#     future coefficients), extrapolated start u = 2uⁿ - uⁿ⁻¹, k Richardson corrections
#     u += P (b - A_r u)  (k products A_r per step).
# The condensation is needed because the lumped block of an extension row is 1 - Σw = 0.
#
#   include("dev/stencilKernel/lumpedMarch.jl")
#   prop = condensedLumpedPropagate(system, solid, aggregation, steps, dt; sourceFull, output_stride, corrections=2)
# returns (history, times, stored_steps, stopped_early, timing, residuals) like propagateLinearSystem
# (history layout (space..., field, output_time)).

using SparseArrays, LinearAlgebra, Printf
# 18 Dec 2026 (owner: "OPT5 en 2D ... 9 points non zéro"): ENV FLEXOPT_PREDICTOR=near (near9 in 2-D,
# near27 in 3-D, as dev/cutCells/run3D.jl) keeps each row of A_r on the 3^d points around its node
# (entries further away moved to the nearest of them, so the row sums are kept) and applies it by
# FLEXOPT_P27_SWEEPS (default 1) block-Jacobi sweeps from the lumped-centre guess;
# ENV FLEXOPT_DUMP_AR=<file> saves A_r for dev/numericRecipe/predictor.jl.
const LUMPED_PREDICTOR = get(ENV, "FLEXOPT_PREDICTOR", "centre") in ("near", "near9", "near27") ? "near" : "centre"
const LUMPED_SWEEPS = parse(Int, get(ENV, "FLEXOPT_P27_SWEEPS", "1"))
# 20 Dec 2026 (owner: "2-D sur GPU: oui"): ENV FLEXOPT_GPU = cpu | metal | cuda -> the same march on a
# KernelAbstractions device (flexOPT.deviceCondensedMarch, src/numSolvers/matrixFree/deviceLumped.jl),
# FLEXOPT_GPU_FLOAT = auto (default: Float64 where the device runs it) | 64 | 32 (flexOPT.deviceFloatType)
const LUMPED_GPU = get(ENV, "FLEXOPT_GPU", "")
const LUMPED_GPU_FLOAT = get(ENV, "FLEXOPT_GPU_FLOAT", "auto")
# FLEXOPT_DFT_FREQS = "0.5,1,2" (Hz): running DFT of the whole field in the device march (deviceDFT.jl)
lumpedDftFreqs() = (s = get(ENV, "FLEXOPT_DFT_FREQS", ""); isempty(s) ? Float64[] : parse.(Float64, split(s, ",")))
if LUMPED_GPU == "metal"
    @eval using Metal
elseif LUMPED_GPU == "cuda"
    @eval using CUDA
end
lumpedBackend() = LUMPED_GPU == "metal" ? Base.invokelatest(() -> Metal.MetalBackend()) :
    LUMPED_GPU == "cuda" ? Base.invokelatest(() -> CUDA.CUDABackend()) : flexOPT.KA.CPU()

"Entries of each row of A moved to the nearest of the 3^d points around its node; true diagonal blocks."
function nearPredictor(A::SparseMatrixCSC, NF::Int, NP::Int, idx::Vector{<:Tuple})
    pos = Dict(idx[k] => k for k in eachindex(idx))
    I_, J_, V_ = Int[], Int[], Float64[]
    D = zeros(NF, NF, NP)
    rv, nz = rowvals(A), nonzeros(A)
    for c in 1:size(A, 2)
        q = (c - 1) % NP + 1; f = (c - 1) ÷ NP + 1
        for k in nzrange(A, c)
            r = rv[k]; p = (r - 1) ÷ NF + 1
            q == p && (D[(r - 1) % NF + 1, f, p] += nz[k])
            t = get(pos, idx[p] .+ clamp.(idx[q] .- idx[p], -1, 1), p)
            push!(I_, r); push!(J_, t + NP * (f - 1)); push!(V_, nz[k])
        end
    end
    Dinv = similar(D)
    for p in 1:NP; Dinv[:, :, p] .= inv(D[:, :, p]); end
    sparse(I_, J_, V_, size(A)...), (npoints=NP, nfield=NF, inverse_blocks=Dinv)
end

"Inverse lumped-future blocks of a condensed matrix (rows point-major, unknowns field-major)."
function lumpedBlocks(A::SparseMatrixCSC, NF::Int, NP::Int)
    blocks = zeros(NF, NF, NP)
    rv, nzv = rowvals(A), nonzeros(A)
    for c in 1:size(A, 2)
        unknownField = (c - 1) ÷ NP + 1
        for k in nzrange(A, c)
            r = rv[k]
            blocks[(r - 1) % NF + 1, unknownField, (r - 1) ÷ NF + 1] += nzv[k]
        end
    end
    inverse = similar(blocks)
    worst = 0.0
    for p in 1:NP
        B = blocks[:, :, p]
        inverse[:, :, p] .= inv(B)
        worst = max(worst, cond(B))
    end
    (npoints=NP, nfield=NF, inverse_blocks=inverse, worstCondition=worst)
end

function condensedLumpedPropagate(system, solid::AbstractArray{Bool}, aggregation, Nt::Integer, dt::Real;
        sourceFull, output_stride::Integer=1, corrections::Integer=2, blowup_limit::Real=Inf,
        residual_stride::Integer=0, verbose::Bool=true, ghost=nothing)
    shape = system.spaceShape
    NP, NF = system.NpointsSpace, system.NField
    size(solid) == shape || throw(DimensionMismatch("solid mask $(size(solid)) vs grid $shape"))
    T = system.timePointsUsedForOneStep
    size(sourceFull, 3) >= Nt + T - 1 || throw(DimensionMismatch("sourceFull needs $(Nt + T - 1) time samples"))

    setup = @elapsed begin
        LI = LinearIndices(shape)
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
        if ghost === nothing
            Ar = system.A_unknown[rowsS, :] * E
            Lr = system.L_known[rowsS, :]
            Rr = system.R_force[rowsS, :]
        else
            # 20 Dec 2026 (Nobu): boundary-condition ghosts (src/cutCells/ghostBoundaries.jl): u = E u_r with
            # E = ghostMapElastic (σ·n = 0 at the foot point, exact normal), test side transposed:
            # rows Eᵀ D Π (D: rows whose test support touches the solid; Π: residual -> column ordering),
            # then Q: field-major -> point-major rows, as the lumped blocks expect.
            size(ghost.E) == (NP * NF, Ns * NF) || error("ghost map $(size(ghost.E)) vs ($(NP * NF), $(Ns * NF))")
            E = ghost.E
            Π = sparse([lp + (f - 1) * NP for lp in 1:NP for f in 1:NF], [(lp - 1) * NF + f for lp in 1:NP for f in 1:NF],
                ones(NF * NP), NF * NP, NF * NP)
            Q = sparse([(k - 1) * NF + f for f in 1:NF for k in 1:Ns], [k + (f - 1) * Ns for f in 1:NF for k in 1:Ns],
                ones(NF * Ns), NF * Ns, NF * Ns)
            Tt = Q * sparse(E') * Diagonal(repeat(Float64.(ghost.rowMask), NF)) * Π
            Ar = Tt * system.A_unknown * E
            Lr = Tt * system.L_known
            Rr = Tt * system.R_force
        end
        P = lumpedBlocks(Ar, NF, Ns)
        solidIdx = [Tuple(CartesianIndices(shape)[p]) for p in solidPts]
        if LUMPED_PREDICTOR == "near"
            Pn, Dn = nearPredictor(Ar, NF, Ns, solidIdx)
            tmpN = zeros(Ns * NF); resN = zeros(Ns * NF)
        end
    end
    if get(ENV, "FLEXOPT_DUMP_AR", "") != ""
        JLD2.jldsave(ENV["FLEXOPT_DUMP_AR"]; Ar, NF, Ns, solidIdx, Nwhole=Tuple(shape))
        println("  Ar dumped to ", ENV["FLEXOPT_DUMP_AR"])
    end
    LUMPED_PREDICTOR == "near" && @printf("  near predictor: %d points, nnz %.0f per row (A_r %.0f), %d Jacobi sweeps\n",
        3^length(shape), nnz(Pn) / size(Ar, 1), nnz(Ar) / size(Ar, 1), LUMPED_SWEEPS)
    verbose && @printf("  condensed lumped march: %d material nodes of %d, worst block condition %.2e, %d corrections, setup %.1f s\n",
        Ns, NP, P.worstCondition, corrections, setup)

    known = zeros(size(system.known_lhs_template))
    knownForce = zeros(size(system.known_rhs_template))
    # self-check: the right-hand side from L, R is the system's own b_fun!
    let kf = randn(size(known)), ff = randn(size(knownForce)), b1 = similar(system.b_template)
        system.b_fun!(b1, vcat(vec(kf), vec(ff)))
        b2 = -(system.L_known * vec(kf)) .+ system.R_force * vec(ff)
        err = norm(b1 .- b2) / max(norm(b1), eps())
        err < 1e-12 || error("b_fun! differs from -L u + R f (rel. $err)")
    end

    if LUMPED_GPU != ""
        FT = flexOPT.deviceFloatType(lumpedBackend(); request=LUMPED_GPU_FLOAT)
        g = flexOPT.deviceCondensedMarch(Ar, Lr, Rr, E, P.inverse_blocks,
            LUMPED_PREDICTOR == "near" ? (Pn=Pn, D=Dn.inverse_blocks) : nothing, sourceFull, Nt, dt;
            NP=NP, NF=NF, Ns=Ns, T=T, corrections=corrections, sweeps=LUMPED_SWEEPS, backend=lumpedBackend(), FT=FT,
            freqs=lumpedDftFreqs(),
            output_stride=get(ENV, "FLEXOPT_DFT_CHECK", "0") == "1" ? 1 : output_stride)   # check: every step stored
        verbose && @printf("  device march (%s, %s): %.2f s, device set-up %.1f s (+ initialisation %.1f s)\n",
            LUMPED_GPU, FT, g.marchTime, g.setupTime, g.initTime)
        hist = reshape(g.snapshots, shape..., NF, size(g.snapshots, 2))
        maxamp = maximum(abs, g.snapshots)
        stoppedG = !g.finite || maxamp > blowup_limit
        stoppedG && @warn "device lumped march: blow-up" maxamp
        if !isempty(g.freqs)
            # check against the DFT of the stored snapshots (exact when every step is stored)
            st = g.stored_steps[2:end]
            Uh = hcat([g.snapshots[:, 2:end] * (cis.(-2π * f * st * dt) * (dt * (st[2] - st[1]))) for f in g.freqs]...)
            @printf("  running DFT at %s Hz: rel. diff. to the DFT of the stored snapshots %.2e (stride %d)\n",
                join(g.freqs, ", "), norm(g.spectrum - Uh) / max(norm(Uh), eps()), st[2] - st[1])
        end
        return (; history=hist, times=g.times, stored_steps=g.stored_steps, dt=Float64(dt), stopped_early=stoppedG,
            residuals=Float64[], timing=(setup_s=setup + g.setupTime, marching_wall_time_s=g.marchTime, Ar_s=NaN,
            rhs_s=NaN, device_init_s=g.initTime), nMaterial=Ns, spectrum=reshape(g.spectrum, shape..., NF, length(g.freqs)), freqs=g.freqs)
    end
    nr = Ns * NF
    ur = zeros(nr); urm1 = zeros(nr); rhs = zeros(nr); r = zeros(nr); y = zeros(nr)
    u = zeros(NP * NF)
    requested = Set(vcat(collect(output_stride:output_stride:Nt), Nt))
    snapshots = Array{Float64}[reshape(copy(u), shape..., NF)]
    times = Float64[0.0]; stored = Int[0]
    residuals = Float64[]
    stopped = false
    tA = 0.0; tL = 0.0
    march = @elapsed for step in 1:Nt
        knownForce .= @view sourceFull[:, :, step:step+T-1]
        tL += @elapsed begin
            mul!(rhs, Lr, vec(known), -1.0, 0.0)
            mul!(rhs, Rr, vec(knownForce), 1.0, 1.0)
        end
        y .= ur; ur .= 2 .* ur .- urm1; urm1 .= y           # extrapolated start
        for _ in 1:corrections
            tA += @elapsed mul!(r, Ar, ur)
            r .= rhs .- r
            flexOPT.applyLumpedFuturePredictor!(y, P, r)
            if LUMPED_PREDICTOR == "near"
                for _ in 1:LUMPED_SWEEPS
                    tA += @elapsed mul!(resN, Pn, y)
                    resN .= r .- resN
                    flexOPT.applyLumpedFuturePredictor!(tmpN, Dn, resN); y .+= tmpN
                end
            end
            ur .+= y
        end
        if residual_stride > 0 && (step % residual_stride == 0 || step == Nt)
            mul!(r, Ar, ur); r .= rhs .- r
            push!(residuals, norm(r) / max(norm(rhs), eps()))
        end
        mul!(u, E, ur)
        amp = maximum(abs, u)
        if !isfinite(amp) || amp > blowup_limit
            @warn "lumped march: blow-up" step amp
            stopped = true
            break
        end
        if size(known, 3) > 0
            size(known, 3) > 1 && (known[:, :, 1:end-1] .= known[:, :, 2:end])
            known[:, :, end] .= reshape(u, NP, NF)
        end
        if step in requested
            push!(snapshots, reshape(copy(u), shape..., NF)); push!(times, step * Float64(dt)); push!(stored, step)
        end
    end
    verbose && @printf("  lumped march %.2f s (A_r products %.2f s, right-hand side %.2f s)\n", march, tA, tL)
    history = cat(snapshots...; dims=length(shape) + 2)
    (; history, times, stored_steps=stored, dt=Float64(dt), stopped_early=stopped, residuals,
       timing=(setup_s=setup, marching_wall_time_s=march, Ar_s=tA, rhs_s=tL), nMaterial=Ns)
end
