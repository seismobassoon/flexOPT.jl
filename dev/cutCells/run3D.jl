# dev/cutCells/run3D.jl -- flexOPT 3-D topography runs with cut cells (or zigzag)
#
# Cases (geometryCases3D.jl): flat3D, oblique10, oblique20 (planes; Gaussian hill and
# Kirishima come next). Same scheme switches as the 2-D runs (env.jl):
#   FLEXOPT_CUT_SCHEME=OPT3|OPT5, FLEXOPT_CUT_GEOMETRY=cut|zigzag, FLEXOPT_CPU_RECIPE=1.
#
# Numerics
#  * OPT3 recipe of famousEquations("3DsismoTimeIsoHeteroForce"), weak form, Δ = (1,1,1,1).
#  * Operators on the model box + Cerjan padding (4 sides and the bottom, none on top), as
#    dev/greenland_nov2026. The level set, cut cells and cut rows are built on the WHOLE
#    (padded) grid; the Cerjan weight exp(-d·dist²) on past-time columns of padding points
#    is re-applied to the installed cut rows (cutCellRows does not know about Cerjan).
#  * Void nodes: extension rows (u = Lagrange extrapolation), sliver merging, far void
#    pinned -- exactly as in 2-D.
#  * Time marching: predictor-corrector (no LU in 3-D), with the lumped-future blocks of
#    flexOPT except at constraint points (extended and pinned void nodes), where the block
#    is the diagonal coefficient only: the lumped block of an extrapolation row is
#    1 - Σw = 0. Only the receiver nodes are stored.
#
# Run (flexOPT root):
#   FLEXOPT_CPU_RECIPE=1 julia --project=. -t auto dev/cutCells/run3D.jl flat3D oblique10 oblique20
#   FLEXOPT_3D_BOX=large: ±14 km box, 14 km below the source, 20 Cerjan cells (0.6-0.84 M nodes):
#   the clean window then holds the whole signal (≥ 4.4 s).
#   options: --redo (recompute), --small (5 km box, 6 Cerjan cells, 2 s), --tiny (2 km, 0.6 s): pipeline tests
# Cache: data/dev/cutCells/run3D_<hash>.jld2; traces "<line>_<i>" => (u1, u2, un).
# Volume operator cache (shared by cut and zigzag, see src/numSolvers/operatorCache.jl):
#   data/operators/cutcells3d_<scheme>_<case>_<hash>.jld2; FLEXOPT_OPERATOR_CACHE=0 | redo.

if !@isdefined(flexopt_root)
    import Pkg
    global flexopt_root = abspath(joinpath(@__DIR__, "..", ".."))
    Pkg.activate(flexopt_root)
end
include(joinpath(@__DIR__, "env.jl"))
include(joinpath(@__DIR__, "geometryCases3D.jl"))
using StaticArrays, SparseArrays, LinearAlgebra, Printf, JLD2, DrWatson
using .flexOPT: CerjanBoundarySpec, BoundaryConditionSet
# 18 Dec 2026: ENV FLEXOPT_MATRIX_FREE=1 -> the volume operator is never assembled
# (src/numSolvers/matrixFree/mfOperator.jl); FLEXOPT_MF_CHECK=1 -> usual path + comparison of the
# matrix-free products with the assembled ones
const MF3D = get(ENV, "FLEXOPT_MATRIX_FREE", "0") == "1"
const MFCHECK3D = get(ENV, "FLEXOPT_MF_CHECK", "0") == "1"
# 18 Dec 2026 (owner: OK): the Cerjan padding is a VELOCITY sponge (CerjanBoundarySpec kind=:velocity,
# applied by src's marchers, which this script does not use). FLEXOPT_SPONGE = velocity (default):
# u^{n+1} ← u^n + G (u^{n+1} − u^n) on the padding nodes after every step (G = exp(−d·dist²), as
# flexOPT.velocitySponge), no weight in any row. FLEXOPT_SPONGE = rows: the runs before 18 Dec (weights
# exp(−d·dist²) on the past-time columns of the cut rows only, i.e. practically no absorption).
const SPONGE3D = get(ENV, "FLEXOPT_SPONGE", "velocity")
SPONGE3D in ("velocity", "rows", "none") || error("FLEXOPT_SPONGE = velocity | rows | none")   # none: long-march stability tests
# matrix-free operators and device march: src/numSolvers/matrixFree (since 20 Dec 2026)
using .flexOPT: MFAr, MFLr, mfPreparedStub, mfStencils, mfCerjanWeights, mfBuild, mfPredictors,
    mfSourceMatrix, mfCondensation, mfDeviceMarch
using KernelAbstractions
const KA = KernelAbstractions
# 18 Dec 2026: ENV FLEXOPT_GPU = cpu | metal | cuda -> lumped march on a KernelAbstractions device
# (src/numSolvers/matrixFree/mfDevice.jl; needs FLEXOPT_MATRIX_FREE=1), FLEXOPT_GPU_FLOAT = auto (default) | 64 | 32 (flexOPT.deviceFloatType)
const MFGPU3D = get(ENV, "FLEXOPT_GPU", "")
const MFGPU_FLOAT3D = get(ENV, "FLEXOPT_GPU_FLOAT", "auto")
if MFGPU3D == "metal"
    using Metal
elseif MFGPU3D == "cuda"
    using CUDA
end
mfBackend(name) = name == "metal" ? Metal.MetalBackend() : name == "cuda" ? CUDA.CUDABackend() : KA.CPU()
# resolved bits of the device march ("32"/"64"; auto -> what the device runs), also in the cache key
mfGpuBits3D() = flexOPT.deviceFloatType(mfBackend(MFGPU3D); request=MFGPU_FLOAT3D, verbose=false) == Float32 ? "32" : "64"

const RUN3D_VERSION = "v1-2026-11-26"
SMALL3D = "--small" in ARGS
TINY3D = "--tiny" in ARGS
REDO3D = "--redo" in ARGS
cases3D = filter(a -> !startswith(a, "--"), ARGS)
isempty(cases3D) && (cases3D = collect(CASES3D))
size3D = TINY3D ? (halfWidth=2e3, below=2.5e3, padding=3, duration=0.6) :
    SMALL3D ? (halfWidth=5e3, below=5e3, padding=6, duration=2.0) :
    get(ENV, "FLEXOPT_3D_BOX", "standard") == "large" ? (halfWidth=14e3, below=14e3, padding=20, duration=GC3.duration) :
    (halfWidth=GC3.halfWidth, below=GC3.below, padding=GC3.cerjanCells, duration=GC3.duration)
haskey(ENV, "FLEXOPT_3D_DURATION") && (size3D = merge(size3D, (duration=parse(Float64, ENV["FLEXOPT_3D_DURATION"]),)))
pc3D = (tolerance=1e-10, maxIterations=60, relaxation=1.0)
# perf step 3 (lumping): FLEXOPT_MARCH=bicgstab (default, reference) | lumped
#   lumped: x = P b (explicit lumped step), then FLEXOPT_CORRECTIONS=k Richardson corrections
#   x += P (b - A x): k products Ar per step (k = 0: pure explicit step).
MARCH3D = get(ENV, "FLEXOPT_MARCH", "bicgstab")
# CMAME_CFL=c: Δt = c·Δx/vp (cost study, Dec 2026) instead of 0.2Δx/(2√3 vp) ≈ 0.0577 Δx/vp
CFL3D = parse(Float64, get(ENV, "CMAME_CFL", "NaN"))
MARCH3D in ("bicgstab", "lumped") || error("FLEXOPT_MARCH must be bicgstab or lumped")
CORRECTIONS3D = parse(Int, get(ENV, "FLEXOPT_CORRECTIONS", "1"))
# predictor of the lumped march (17 Dec 2026, owner's idea): centre (row sums lumped to the node,
# default) | near27: every entry of a row moved to the nearest of the 27 points around the node
# (row sums kept), inverted approximately by FLEXOPT_P27_SWEEPS block-Jacobi sweeps started from
# the centre guess. OPT5 3-D tiny: ρ(I - QA) = 1.23 (centre, diverges), 0.56 / 0.40 (near27, 1 / 2
# sweeps), 0.13 (near27 exact inverse); dev/numericRecipe/predictor.jl.
PREDICTOR3D = get(ENV, "FLEXOPT_PREDICTOR", "centre")
PREDICTOR3D in ("centre", "near27") || error("FLEXOPT_PREDICTOR must be centre or near27")
P27SWEEPS3D = parse(Int, get(ENV, "FLEXOPT_P27_SWEEPS", "2"))
ROWS_DEDUP3D = get(ENV, "FLEXOPT_ROWS_DEDUP", "1") == "1"
include(joinpath(@__DIR__, "cutRowsDedup.jl"))
#   FLEXOPT_GUESS=extrap (default): start from x = 2u^n - u^(n-1), so the corrections act on the
#   second time difference (Takeuchi & Geller 2000 idea); = pb: start from x = P b (Dec. 1 first test).
GUESS3D = get(ENV, "FLEXOPT_GUESS", "extrap")
GUESS3D in ("extrap", "pb") || error("FLEXOPT_GUESS must be extrap or pb")
MARCH_LABEL3D = MARCH3D == "bicgstab" ? "bicgstab" : GUESS3D == "pb" ? "lumped$(CORRECTIONS3D)" : "lumpedX$(CORRECTIONS3D)"
SPAI3D = nothing                       # set in run3D by FLEXOPT_P27_SPAI
get(ENV, "FLEXOPT_P27_SPAI", "") != "" && include(joinpath(@__DIR__, "spaiPredictor.jl"))
# 21 Dec 2026 (N. Fuji): FLEXOPT_NITSCHE=1 (layer3D, matrix-free): the interface is a cut interface welded by Nitsche-OPT
# (dev/cutCells/nitsche3D), each side with its own point material, instead of averaged moduli
const NITSCHE3D = get(ENV, "FLEXOPT_NITSCHE", "0") == "1"
if NITSCHE3D
    ENV["FLEXOPT_MATERIAL_POINT"] = "1"
    include(joinpath(@__DIR__, "nitsche3D", "nitsche3D.jl"))
end
PREDICTOR3D == "near27" && MARCH3D == "lumped" && (MARCH_LABEL3D *= "_near27s$(P27SWEEPS3D)")

# ------------------------------------------------------------------ recipe and cut-cell scheme
optParameters3D = Dict{String,Any}(
    "famousEquationType" => "3DsismoTimeIsoHeteroForce",
    "Δ" => (1.0, 1.0, 1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1,
    "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => 2,
    "variationalForm" => DEFAULT_FORM[],
    "taylor_inverse_mode" => :weak_operator_optimized,
    "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "recipe_backend" => backend,
)
optParameters3D = schemeParameters(optParameters3D, CUT_SCHEME)
recipe3D = cachedRecipe(optParameters3D, "elastic3D_$(CUT_SCHEME)")
@time scheme3D = flexOPT.CutCellScheme(optParameters3D)

# OpenBLAS threads (dot, norm in BiCGStab) spin after each call and steal the cores of the
# Julia threads (@threads in the predictor and the sparse products): one BLAS thread when
# Julia is threaded. ENV FLEXOPT_BLAS_THREADS overrides.
BLAS.set_num_threads(parse(Int, get(ENV, "FLEXOPT_BLAS_THREADS", Threads.nthreads() > 1 ? "1" : string(Sys.CPU_THREADS))))
println("  threads: Julia $(Threads.nthreads()), BLAS $(BLAS.get_num_threads())")
const PREDICTOR_SECONDS = Ref(0.0)

# time spent in the sparse products of the march (same arithmetic: results unchanged)
if !@isdefined(TimedOp)
    mutable struct TimedOp{T}
        op::T
        seconds::Float64
        calls::Int
    end
    TimedOp(op) = TimedOp(op, 0.0, 0)
    function LinearAlgebra.mul!(y::AbstractVector, M::TimedOp, x::AbstractVector, α::Number, β::Number)
        t0 = time_ns(); mul!(y, M.op, x, α, β)
        M.seconds += (time_ns() - t0) / 1e9; M.calls += 1
        y
    end
    LinearAlgebra.mul!(y::AbstractVector, M::TimedOp, x::AbstractVector) = mul!(y, M, x, true, false)
end

"Lumped-future inverse blocks; at `diagonalPoints` only the point's own coefficients."
function predictorBlocks(A::SparseMatrixCSC, NF::Int, NP::Int, diagonalPoints::BitVector)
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

"""
    near27Predictor(A, NF, NP, points, shape) -> (P27, D)

P27: the entries of each row of `A` (rows point-major, columns field-major) moved to the nearest
of the 27 points around the row's node (offset clamped to ±1 per axis; the node itself if that
point is not an unknown), so that the row sums are kept; D: the true 3×3 diagonal blocks.
"""
function near27Predictor(A::SparseMatrixCSC, NF::Int, NP::Int, points::Vector{Int}, shape)
    CI = CartesianIndices(Tuple(shape))
    ijk = [Tuple(CI[p]) for p in points]
    pos = Dict(ijk[k] => k for k in eachindex(ijk))
    I_, J_, V_ = Int[], Int[], Float64[]
    rv, nz = rowvals(A), nonzeros(A)
    for c in 1:size(A, 2)
        q = (c - 1) % NP + 1; f = (c - 1) ÷ NP + 1
        for k in nzrange(A, c)
            r = rv[k]; p = (r - 1) ÷ NF + 1
            o = clamp.(ijk[q] .- ijk[p], -1, 1)
            t = get(pos, ijk[p] .+ o, p)
            push!(I_, r); push!(J_, t + NP * (f - 1)); push!(V_, nz[k])
        end
    end
    P27 = sparse(I_, J_, V_, size(A)...)
    return P27, predictorBlocks(A, NF, NP, trues(NP))
end

"""
    near27Variant(op, variant, solid, centreBlocks, vrows) -> (P27, D, centre)

20 Dec 2026 (Nobu): near27 predictor of the ghost-reduced operator with the rows near Γ simplified (the complete
operator stays in the corrector). Near Γ = rows that read a non-material point. Variants for these rows:
(a) the entries at void points dropped (no extension, no transposed void rows); (b) as (a), then each row rescaled,
per field, to the row sums of the complete reduced row (transposed void rows included); (c) negative extension
weights set to 0 and each extension row rescaled to keep its sums, transposed void rows with the same extension;
(d) the uncut interior stencil of the node, restricted to the material points. Other rows: near27 as usual.
P27: entries moved to the nearest of the 27 points; D: diagonal blocks of the variant rows; centre: their row sums.
"""
function near27Variant(op, variant::String, solid, centreBlocks, vrows)
    NP, NF = op.NP, op.NF; Ns = length(op.pts)
    LI = LinearIndices(op.shape); CI = CartesianIndices(op.shape)
    reduced = zeros(Int, NP); reduced[op.pts] .= 1:Ns
    isSolidPt(p) = solid[CI[p]]
    E = op.E
    if variant == "c"
        I_, J_, V_ = findnz(E)
        grp = Dict{Tuple{Int,Int},Tuple{Float64,Float64}}()      # (row, field) -> (sum, positive sum)
        for n in eachindex(I_)
            key = (I_[n], (J_[n] - 1) ÷ Ns + 1); s0, sp = get(grp, key, (0.0, 0.0))
            grp[key] = (s0 + V_[n], sp + max(V_[n], 0.0))
        end
        for n in eachindex(I_)
            s0, sp = grp[(I_[n], (J_[n] - 1) ÷ Ns + 1)]
            V_[n] = V_[n] > 0 && sp > 0 ? V_[n] * s0 / sp : 0.0
        end
        E = dropzeros!(sparse(I_, J_, V_, size(op.E)...))
    end
    Et = sparse(transpose(E))
    irrIndex = Dict(r => j for (j, r) in enumerate(op.irrRows))
    ijk = [CI[p] for p in op.pts]; pos = Dict(ijk[k] => k for k in 1:Ns)
    # transposed void rows: only (c) keeps them, with the clipped extension
    Gc = nothing
    if variant == "c" && size(op.gT, 2) > 0
        gI, gJ, gV = Int[], Int[], Float64[]
        for (j, vrow) in enumerate(vrows)            # vrow: point-major full row of void row j (as mfBuild)
            Gp = (vrow - 1) ÷ NF + 1; ev = (vrow - 1) % NF + 1
            for kk in nzrange(Et, Gp + (ev - 1) * NP)
                c = rowvals(Et)[kk]; k = (c - 1) % Ns + 1; f = (c - 1) ÷ Ns + 1
                push!(gI, (k - 1) * NF + f); push!(gJ, j); push!(gV, nonzeros(Et)[kk])
            end
        end
        gTc = sparse(gI, gJ, gV, Ns * NF, size(op.gT, 2))
        Gc = gTc * (sparse(transpose(op.gA)) * E)
        GcT[] = sparse(transpose(Gc))
        @printf("  variant c: %d void rows, G nnz %d\n", length(vrows), nnz(Gc))
    end
    blocksFull = similar(centreBlocks); for k in 1:Ns; blocksFull[:, :, k] .= inv(centreBlocks[:, :, k]); end
    I_, J_, V_ = Int[], Int[], Float64[]
    D = zeros(NF, NF, Ns); C = zeros(NF, NF, Ns); nNear = 0
    rowEntries = Tuple{Int,Float64}[]                 # (full column, value)
    acc = Dict{Int,Float64}()
    for k in 1:Ns, e in 1:NF
        empty!(rowEntries); empty!(acc)
        G = ijk[k]; l = op.level[k]
        stencilRow!() = for (q, o) in enumerate(op.cioff)
            J = G + o; checkbounds(Bool, LI, J) || continue
            for f in 1:NF; v = op.st.A[e, f, q, l]; v != 0 && push!(rowEntries, (LI[J] + (f - 1) * NP, v)); end
        end
        if op.irregular[k] && variant != "d"
            j = irrIndex[(k - 1) * NF + e]
            for kk in nzrange(op.SA, j); push!(rowEntries, (rowvals(op.SA)[kk], nonzeros(op.SA)[kk])); end
        else
            stencilRow!()
        end
        near = any(t -> !isSolidPt((t[1] - 1) % NP + 1), rowEntries) || op.irregular[k]
        near && e == 1 && (nNear += 1)
        add!(kk, f, v) = (col = kk + Ns * (f - 1); acc[col] = get(acc, col, 0.0) + v)
        if !near || variant == "c"
            for (c, v) in rowEntries, kk in nzrange(Et, c)
                cc = rowvals(Et)[kk]; add!((cc - 1) % Ns + 1, (cc - 1) ÷ Ns + 1, v * nonzeros(Et)[kk])
            end
            if Gc !== nothing
                r = (k - 1) * NF + e
                for kk in nzrange(GcT[], r); cc = rowvals(GcT[])[kk]; add!((cc - 1) % Ns + 1, (cc - 1) ÷ Ns + 1, nonzeros(GcT[])[kk]); end
            end
        else                                          # (a), (b), (d): material points only
            for (c, v) in rowEntries
                p = (c - 1) % NP + 1; f = (c - 1) ÷ NP + 1
                isSolidPt(p) && reduced[p] > 0 && add!(reduced[p], f, v)
            end
            if variant == "b"                        # rescale per field to the complete row sums
                sums = zeros(NF); for (col, v) in acc; sums[(col - 1) ÷ Ns + 1] += v; end
                for (col, v) in acc
                    f = (col - 1) ÷ Ns + 1
                    fac = abs(sums[f]) > 1e-14 * maximum(abs, sums) ? blocksFull[e, f, k] / sums[f] : 1.0
                    (0.2 <= fac <= 5) && (acc[col] = v * fac)      # no rescaling where the sum nearly vanishes or flips
                end
            end
        end
        row = (k - 1) * NF + e
        for (col, v) in acc
            kk = (col - 1) % Ns + 1; f = (col - 1) ÷ Ns + 1
            C[e, f, k] += v; kk == k && (D[e, f, k] += v)
            o = CartesianIndex(clamp.(Tuple(ijk[kk] - G), -1, 1))
            t = get(pos, G + o, k)
            push!(I_, row); push!(J_, t + Ns * (f - 1)); push!(V_, v)
        end
    end
    inv3!(B) = (for k in axes(B, 3); B[:, :, k] .= inv(B[:, :, k]); end; B)
    worst = maximum(cond(C[:, :, k]) for k in 1:Ns)
    @printf("  near27 variant (%s): %d rows near Γ of %d, worst lumped block condition %.2e\n", variant, nNear, Ns, worst)
    P27 = sparse(I_, J_, V_, Ns * NF, Ns * NF)
    P27, (npoints=Ns, nfield=NF, inverse_blocks=inv3!(D), worstCondition=NaN),
        (npoints=Ns, nfield=NF, inverse_blocks=inv3!(C), worstCondition=worst)
end
const GcT = Ref{Any}(nothing)

"Q r ≈ P27⁻¹ r: centre (lumped) guess, then `sweeps` block-Jacobi sweeps with the true diagonal blocks."
function applyNear27!(y, r, centre, P27op, D, sweeps, tmp, res)
    flexOPT.applyLumpedFuturePredictor!(y, centre, r)
    for _ in 1:sweeps
        mul!(res, P27op, y); res .= r .- res
        flexOPT.applyLumpedFuturePredictor!(tmp, D, res); y .+= tmp
    end
    return y
end

"""
    bicgstabLumped!(x, A, b, P, w; tol, maxit)

Right-preconditioned BiCGStab for A x = b, preconditioner = the lumped-future blocks P
(rows point-major, unknowns field-major, as flexOPT). `x` holds the initial guess (the
previous step). Returns (iterations, final relative residual).
"""
function bicgstabLumped!(x, A, b, P, w; tol=1e-10, maxit=60)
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
        tP = time_ns(); flexOPT.applyLumpedFuturePredictor!(w.y, P, w.p); PREDICTOR_SECONDS[] += (time_ns() - tP) / 1e9
        mul!(w.v, A, w.y)
        α = ρ / dot(w.rhat, w.v)
        w.s .= w.r .- α .* w.v
        if norm(w.s) / nb <= tol
            x .+= α .* w.y
            return it, norm(w.s) / nb
        end
        tP = time_ns(); flexOPT.applyLumpedFuturePredictor!(w.z, P, w.s); PREDICTOR_SECONDS[] += (time_ns() - tP) / 1e9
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
    richardsonLumped!(x, A, b, P, w, k; monitor=false)

Lumped predictor x = P b (or, with `guess=true`, the initial x as given), then k Richardson corrections x += P (b - A x) (k products A x).
With `monitor`, one extra product gives the relative residual of the accepted x (else NaN).
"""
_applyQ!(y, P, r) = P isa Function ? P(y, r) : flexOPT.applyLumpedFuturePredictor!(y, P, r)

function richardsonLumped!(x, A, b, P, w, k; monitor=false, guess=false)
    if !guess        # else x already holds the initial guess (e.g. 2u^n - u^(n-1))
        tP = time_ns(); _applyQ!(x, P, b); PREDICTOR_SECONDS[] += (time_ns() - tP) / 1e9
    end
    for _ in 1:k
        mul!(w.r, A, x); w.r .= b .- w.r
        tP = time_ns(); _applyQ!(w.y, P, w.r); PREDICTOR_SECONDS[] += (time_ns() - tP) / 1e9
        x .+= w.y
    end
    monitor || return k, NaN
    mul!(w.r, A, x); w.r .= b .- w.r
    return k, norm(w.r) / max(norm(b), eps())
end

# 18 Dec 2026: ENV FLEXOPT_REC_INTERP=cubic -> receivers by tensor Lagrange cubic interpolation
# (64 nodes) instead of trilinear: off-node receivers (Δx = 375 m) otherwise add an O(Δx²) error
const REC_INTERP3D = get(ENV, "FLEXOPT_REC_INTERP", "linear")
# 20 Dec 2026 (N. Fuji): σ·n = 0 ghosts (src/cutCells/ghostBoundaries.jl, 3-D) with the transposed test,
# instead of the legacy aggregation; matrix-free only. FLEXOPT_GHOST=1, band FLEXOPT_GHOST_BAND (default 5).
const GHOST3D = get(ENV, "FLEXOPT_GHOST", "0") == "1"
const GHOST_BAND3D = parse(Float64, get(ENV, "FLEXOPT_GHOST_BAND", "5"))
"Foot point on φ = 0 by Newton (numerical gradient), unit normal there, distance; nothing if it fails."
function ghostFoot3D(φ, p; h=1.0)
    grad(q) = [(φ(q[1] + h, q[2], q[3]) - φ(q[1] - h, q[2], q[3])) / 2h, (φ(q[1], q[2] + h, q[3]) - φ(q[1], q[2] - h, q[3])) / 2h,
               (φ(q[1], q[2], q[3] + h) - φ(q[1], q[2], q[3] - h)) / 2h]
    q = collect(Float64, p)
    for _ in 1:50
        f = φ(q...); g = grad(q); g2 = sum(abs2, g)
        g2 == 0 && return nothing
        dq = f / g2 .* g; q .-= dq
        maximum(abs, dq) < 1e-9 && break
    end
    # closest point: q may slide along Γ; a few tangential corrections p - q ∥ ∇φ(q)
    for _ in 1:20
        g = grad(q); n = g / sqrt(sum(abs2, g))
        t = (collect(p) .- q); t .-= dot(t, n) .* n
        maximum(abs, t) < 1e-9 && break
        q .+= t
        for _ in 1:20
            f = φ(q...); g = grad(q); q .-= f / sum(abs2, g) .* g; abs(f) < 1e-10 && break
        end
    end
    g = grad(q); n = g / sqrt(sum(abs2, g))
    abs(φ(q...)) < 1e-6 || return nothing
    (Tuple(q), Tuple(n), sqrt(sum(abs2, collect(p) .- q)))
end
"Tensor Lagrange cubic weights and the 64 whole-grid nodes around p."
function tricubic(xw, yw, zw, p)
    h = xw[2] - xw[1]
    f = ((p[1] - xw[1]) / h, (p[2] - yw[1]) / h, (p[3] - zw[1]) / h)
    i0 = floor.(Int, f) .+ 1
    a = f .- (i0 .- 1)
    lag(t) = (s = (-1.0, 0.0, 1.0, 2.0); [prod((t - s[m]) / (s[k] - s[m]) for m in 1:4 if m != k) for k in 1:4])
    wx, wy, wz = lag(a[1]), lag(a[2]), lag(a[3])
    nodes = CartesianIndex{3}[]; w = Float64[]
    for di in 1:4, dj in 1:4, dk in 1:4
        push!(nodes, CartesianIndex(i0[1] + di - 2, i0[2] + dj - 2, i0[3] + dk - 2))
        push!(w, wx[di] * wy[dj] * wz[dk])
    end
    nodes, w
end

"Trilinear weights and the 8 whole-grid nodes around p."
function trilinear(xw, yw, zw, p)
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

function run3D(case)
    dx = GC3.dx
    dt = isnan(CFL3D) ? 0.20 * dx / (sqrt(3) * GC3.vp * 2) : CFL3D * dx / GC3.vp
    g = case3DGrid(case; halfWidth=size3D.halfWidth, below=size3D.below, padding=size3D.padding)
    Nmodel = (length(g.x), length(g.y), length(g.z))
    Nwhole = (length(g.xw), length(g.yw), length(g.zw))
    P = size3D.padding
    padLower = CartesianIndex(P, P, P)
    @printf("  model %s, whole %s (%.2f M nodes, %.2f M unknowns), Δx = %g m, Δt = %.5f s\n",
        string(Nmodel), string(Nwhole), prod(Nwhole) / 1e6, 3prod(Nwhole) / 1e6, dx, dt)

    # material (homogeneous, scaled), operators with Cerjan padding
    scale2 = (dt / dx)^2
    # ρ relative to GC3.rho (the source scaling uses GC3.rho: the source is in the half-space),
    # λ/ρ0 and μ/ρ0 scaled by (Δt/Δx)²; layered for layer3D (case3DMaterial), else homogeneous
    # (layer3D: moduli averaged over the cell of the node, case3DModuli)
    function mk(zs, n)
        mods = [case3DModuli(case, zs[k], dx) for k in 1:n[3]]
        col(v) = repeat(reshape(v, 1, 1, :), n[1], n[2], 1)
        [col([m[1] / GC3.rho for m in mods]), col([m[2] / GC3.rho * scale2 for m in mods]),
         col([m[3] / GC3.rho * scale2 for m in mods])]
    end
    models = mk(g.z, Nmodel)
    modelsWhole = mk(g.zw, Nwhole)
    damping = 3.0 / P^2
    cerjan = CerjanBoundarySpec((P, P, P), (P, P, 0); damping=damping)
    timeMarching = recipe3D["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
    family = (models=models, modelPoints=getModelPoints(models[1], 3, timeMarching),
        Δ=(1.0, 1.0, 1.0, 1.0), modelName="cutcells3d_$(case)_$(TINY3D ? "tiny" : SMALL3D ? "small" : "std")")
    # volume operator: independent of the geometry (cut / zigzag) -> cached on disk, shared
    # by both geometries and by reruns on the same grid (src/numSolvers/operatorCache.jl)
    opKey = flexOPT.volumeOperatorKey(optParameters3D, models; shape=Nwhole, Δ=family.Δ, cerjan=cerjan,
        modelName=family.modelName, representation="matrixfree")
    volume, opInfo = MF3D ? (mfPreparedStub(Nwhole), (loaded=false, seconds=0.0, file="")) :
        flexOPT.cachedVolumeOperator(opKey; label="cutcells3d_$(CUT_SCHEME)_$(case)") do
        prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}(
            "optRec" => recipe3D, "modelFam" => family, "absorbingBoundaries" => nothing,
            "maskedRegionInSpace" => nothing,
            "boundaryConditions" => BoundaryConditionSet(free_surface=nothing, cerjan=cerjan, material_mask=nothing),
            "representation" => "matrixfree"))["numOperators"])
    end
    tBuild = opInfo.seconds
    MF3D ? println("  matrix-free: no volume operator") : println(opInfo.loaded ? "  volume operator loaded from cache: $(opInfo.file)" :
        "  volume operator built" * (isempty(opInfo.file) ? " (cache disabled)" : " and cached: $(opInfo.file)"))
    volume.spaceShape == Nwhole || error("operator grid $(volume.spaceShape) differs from $Nwhole")
    NP, NF = volume.NpointsSpace, volume.NField
    MF3D || @printf("  volume operator: %.1f s, nnz A %.1f M, L %.1f M, R %.1f M\n", tBuild,
        nnz(volume.A_unknown) / 1e6, nnz(volume.L_known) / 1e6, nnz(volume.R_force) / 1e6)

    # geometry on the whole grid
    φ = case3DPhi(case)
    ls = flexOPT.levelSetFromFunction(r -> φ(r[1], r[2], r[3]), (g.xw, g.yw, g.zw))
    # 22 Dec 2026 (N. Fuji, dev/cutCells/README.md "Nodes grazed by the surface"): prototype of the snapping of grazed nodes.
    # ENV FLEXOPT_SNAP_EPS = ε (fraction of Δx, default 0 = off): a node whose distance |φ|/|∇φ| to Γ is below ε Δx gets
    # φ = 0, i.e. it lies on the surface and belongs to the solid.
    SNAP_EPS = parse(Float64, get(ENV, "FLEXOPT_SNAP_EPS", "0"))
    if SNAP_EPS > 0
        nSnap = 0; hgr = 1e-3dx; dmin = Inf
        for I in CartesianIndices(ls.φ)
            v = ls.φ[I]; abs(v) < 10SNAP_EPS * dx || continue
            q = (g.xw[I[1]], g.yw[I[2]], g.zw[I[3]])
            gn = sqrt(((φ(q[1] + hgr, q[2], q[3]) - φ(q[1] - hgr, q[2], q[3])) / 2hgr)^2 + ((φ(q[1], q[2] + hgr, q[3]) - φ(q[1], q[2] - hgr, q[3])) / 2hgr)^2 +
                      ((φ(q[1], q[2], q[3] + hgr) - φ(q[1], q[2], q[3] - hgr)) / 2hgr)^2)
            d = abs(v) / gn; v != 0 && (dmin = min(dmin, d / dx))
            d < SNAP_EPS * dx && v != 0 && (ls.φ[I] = 0.0; nSnap += 1)
        end
        @printf("  snapping: %d nodes within %.0e Δx of Γ put on Γ (closest non-zero distance %.1e Δx)\n", nSnap, SNAP_EPS, dmin)
    else
        dmin = minimum(abs(v) for v in ls.φ if v != 0; init=Inf) / dx
        @printf("  no snapping; smallest non-zero |φ| at a node: %.1e Δx\n", dmin)
    end
    tGeom = @elapsed geom = flexOPT.CutCellGeometry(ls; maxDegree=scheme3D.maxDegree, zigzag=(CUT_GEOMETRY == "zigzag"))
    solid = flexOPT.sideMask(geom.levelSet)
    cut = flexOPT.cutNodes(geom)
    cutSet = Set(cut)
    aggregation = GHOST3D ? NamedTuple[] :
        flexOPT.legacyCutCells().sliverAggregation(geom; extension=CUT_EXTENSION, reach=CUT_REACH, maxSteps=CUT_REACH + 3)   # legacy
    GHOST3D && !MF3D && error("FLEXOPT_GHOST=1 in 3-D: matrix-free only (FLEXOPT_MATRIX_FREE=1)")
    tGhost = 0.0; Eghost = nothing; ghostVoid = nothing
    if GHOST3D
        tGhost = @elapsed begin
            lame3(xb) = (m = case3DModuli(case, xb[3] - 1e-6 * dx, dx); (m[2], m[3]))
            Eghost, _ = flexOPT.ghostMapElastic((g.xw, g.yw, g.zw), solid, p -> ghostFoot3D(φ, p; h=1e-3 * dx), lame3;
                fit=flexOPT.GhostFit(band=GHOST_BAND3D))
            mask = flexOPT.supportRowMask(geom; side=:minus)
            ghostVoid = [I for I in CartesianIndices(Nwhole) if !solid[I] && mask[LinearIndices(Nwhole)[I]] > 0]
            get(ENV, "FLEXOPT_GHOST_TRANSPOSED", "1") == "0" && (ghostVoid = nothing)    # diagnosis: void rows dropped
            # ghost rows that no stencil reads (beyond the stencil half-width of every material node and void row)
            # are dropped: same results, smaller E (band 5 builds them all)
            readable = copy(solid); ghostVoid === nothing || (for I in ghostVoid; readable[I] = true; end)
            reach = falses(Nwhole)
            for I in CartesianIndices(Nwhole)
                readable[I] || continue
                for o in CartesianIndices(ntuple(_ -> -CUT_REACH:CUT_REACH, 3))
                    J = I + o; checkbounds(Bool, reach, J) && (reach[J] = true)
                end
            end
            keepRow = repeat(vec(reach), 3)
            nBefore = nnz(Eghost)
            Eghost = Diagonal(Float64.(keepRow)) * Eghost; dropzeros!(Eghost)
            @printf("  ghost rows read by a stencil: %d of %d entries kept\n", nnz(Eghost), nBefore)
        end
        @printf("  ghosts (σ·n = 0, q = 2, band %.1f): %d entries, %d void rows nodes, %.1f s\n", GHOST_BAND3D,
            nnz(Eghost), ghostVoid === nothing ? 0 : length(ghostVoid), tGhost)
    end
    extended = Set(a.node for a in aggregation)
    farVoid = [I for I in CartesianIndices(Nwhole) if !solid[I] && !(I in cutSet) && !(I in extended)]
    nMerged = count(a -> a.aggregate, aggregation)
    @printf("  geometry %.0f s: %d cut nodes (%d solid), %d void merged, %d extended, %d pinned\n", tGeom,
        length(cut), count(I -> solid[I], cut), nMerged, length(aggregation) - nMerged, length(farVoid))

    # self-check at the source node, cut rows, Cerjan weights on their past-time columns
    srcWhole = CartesianIndex(argmin(abs.(g.xw .- case3DSource(case)[1])), argmin(abs.(g.yw .- case3DSource(case)[2])),
        argmin(abs.(g.zw .- case3DSource(case)[3])))
    selfCheck = MF3D ? Dict(:A => 0.0) : flexOPT.cutCellSelfCheck(scheme3D, volume, modelsWhole, srcWhole)
    @show selfCheck
    maximum(values(selfCheck)) < selfCheckTolerance(recipe3D) || error("cut-cell rows of an uncut node differ from the volume rows: $selfCheck")
    println("  computing cut-cell rows for $(length(cut)) nodes ..."); flush(stdout)
    # cut-cell rows cached on disk (flat3D OPT5 at 500 m: 53 min)
    rowsKey = commonBatchs.hash_parameters(Dict{String,Any}("case" => case, "scheme" => CUT_SCHEME,
        "geometry" => CUT_GEOMETRY, "dx" => dx, "dt" => dt, "whole" => collect(Nwhole), "nCut" => length(cut),
        "halfWidth" => size3D.halfWidth, "below" => size3D.below, "padding" => size3D.padding))
    rowsFile = datadir("dev/cutCells", "rows3D_$(rowsKey).jld2")
    # FLEXOPT_ROWS_DEDUP=1 (default): rows computed once per cut configuration (cutRowsDedup.jl);
    # FLEXOPT_ROWS_CHECK=1: compare them with the cached rows of the node-by-node computation
    computeRows() = ROWS_DEDUP3D ? cutCellRowsDedup(scheme3D, geom, cut, modelsWhole, volume) :
        flexOPT.cutCellRows(scheme3D, geom, cut, modelsWhole, volume)
    if get(ENV, "FLEXOPT_ROWS_CHECK", "") == "1" && isfile(rowsFile)
        ref = JLD2.load(rowsFile, "rows")
        tNew = @elapsed new = computeRows()
        worst = 0.0; scale = 0.0; same = true
        for key in (:A, :L, :R)
            a, b = getproperty(ref, key), getproperty(new, key)
            same &= Set(keys(a)) == Set(keys(b))
            for (row, ea) in a
                da = Dict{Int,Float64}(); for (c, v) in ea; da[c] = get(da, c, 0.0) + v; end
                db = Dict{Int,Float64}(); for (c, v) in get(b, row, []); db[c] = get(db, c, 0.0) + v; end
                for c in union(keys(da), keys(db))
                    worst = max(worst, abs(get(da, c, 0.0) - get(db, c, 0.0))); scale = max(scale, abs(get(da, c, 0.0)))
                end
            end
        end
        @printf("  ROWS CHECK: same rows %s, max |Δ| %.3e (max entry %.3e), %.0f s vs cached\n", same, worst, scale, tNew)
        flush(stdout)
    end
    # FLEXOPT_ROWS_CACHE=0: recompute the rows (construction times) even if they are on disk
    tRows = @elapsed rows = if isfile(rowsFile) && get(ENV, "FLEXOPT_ROWS_CACHE", "1") == "1"
        println("  cut-cell rows loaded from ", rowsFile); JLD2.load(rowsFile, "rows")
    else
        r = computeRows()
        mkpath(dirname(rowsFile)); JLD2.jldsave(rowsFile; rows=r); r
    end
    rowsRaw = (MF3D || MFCHECK3D) ? deepcopy(rows) : nothing     # matrix-free: unweighted L (weights on the known field)
    CIw = CartesianIndices(Nwhole)
    one3, Nm = CartesianIndex(1, 1, 1), CartesianIndex(Nmodel)
    nWeighted = 0
    SPONGE3D == "rows" && for (row, entries) in rows.L
        for k in eachindex(entries)
            col, v = entries[k]
            Im = CIw[(col - 1) % NP + 1] - padLower
            d2 = distance2_point_to_box(Im, one3, Nm)
            d2 > 0 && (entries[k] = (col, v * exp(-damping * d2)); nWeighted += 1)
        end
    end
    @printf("  cut-cell rows %.0f s (%d L entries Cerjan-weighted)\n", tRows, nWeighted)
    if MF3D || MFCHECK3D
        GC.gc()
        tMF = @elapsed begin
            stubMF = mfPreparedStub(Nwhole)
            stMF, levelOfMF = mfStencils(scheme3D, modelsWhole, Nwhole, stubMF)
            solidPtsMF, EMF = mfCondensation(solid, aggregation, Nwhole, NF)
            GHOST3D && (EMF = Eghost)
            niI = nothing; cutMF = cut
            if NITSCHE3D
                case == "layer3D" || error("FLEXOPT_NITSCHE=1: layer3D only")
                tNi = @elapsed begin
                    mod3(m) = (r = m[3]; (r / GC3.rho, r * (m[1]^2 - 2m[2]^2) / GC3.rho * scale2, r * m[2]^2 / GC3.rho * scale2))
                    # the interface rows are kept on disk (FLEXOPT_NITSCHE_CACHE=0: recomputed, for construction times)
                    fNi = datadir("dev/cutCells/nitsche3D", "interface_$(commonBatchs.hash_parameters(Dict{String,Any}("scheme" => CUT_SCHEME, "dx" => dx, "dt" => dt,
                        "whole" => collect(Nwhole), "z" => g.zw[1], "depth" => GL3.depth, "opt" => string(Nitsche3DOptions())))).jls")
                    if isfile(fNi) && get(ENV, "FLEXOPT_NITSCHE_CACHE", "1") == "1"
                        niI = deserialize(fNi)
                    else
                        niI = nitscheInterface3D(optParameters3D, scheme3D, (g.xw, g.yw, g.zw), (x, y, z) -> z + GL3.depth, p -> (p[1], p[2], -GL3.depth),
                            solid, mod3((GC3.vp, GC3.vs, GC3.rho)), mod3((GL3.vp, GL3.vs, GL3.rho)), stubMF; planar=true)
                        niI = (; (k => getfield(niI, k) for k in keys(niI) if k != :pre)...)
                        mkpath(dirname(fNi)); serialize(fNi, niI)
                    end
                    cutMF = vcat(collect(cut), nitscheMergeRows!(rowsRaw, niI))
                end
                @printf("  Nitsche-OPT interface rows %.1f s\n", tNi)
            end
            wCMF = SPONGE3D == "rows" ? mfCerjanWeights(Nwhole, padLower, Nmodel, damping) : ones(NP)
            mfOp, irrRMF = mfBuild(stMF, levelOfMF, rowsRaw, aggregation, solid, cutMF, EMF, solidPtsMF, wCMF, stubMF; ghostVoid=ghostVoid)
            NITSCHE3D && (mfOp = nitscheAppendVoid(mfOp, niI))
            mfCentre, mfP27, mfD27 = mfPredictors(mfOp; near27=(PREDICTOR3D == "near27"))
            # 20 Dec 2026 (Nobu): near27 including the transposed void rows G = gT gAᵀ E (curved 3-D surface);
            # the src near27 keeps them only in the centre row sums. Test option, off by default (FLEXOPT_P27_GHOST=1: on; diverges on the hill).
            if GHOST3D && PREDICTOR3D == "near27" && size(mfOp.gT, 2) > 0 && get(ENV, "FLEXOPT_P27_GHOST", "0") == "1"
                Ns_ = length(solidPtsMF)
                Gv = mfOp.gT * (sparse(transpose(mfOp.gA)) * EMF)
                Pg, _ = near27Predictor(Gv, NF, Ns_, solidPtsMF, Nwhole)
                mfP27 = mfP27 + Pg
                Draw = similar(mfD27.inverse_blocks)
                for k in 1:Ns_; Draw[:, :, k] .= inv(mfD27.inverse_blocks[:, :, k]); end
                rvG, nzG = rowvals(Gv), nonzeros(Gv)
                for c in 1:size(Gv, 2), kk in nzrange(Gv, c)
                    r = rvG[kk]; pr = (r - 1) ÷ NF + 1; e = (r - 1) % NF + 1
                    q = (c - 1) % Ns_ + 1; f = (c - 1) ÷ Ns_ + 1
                    q == pr && (Draw[e, f, pr] += nzG[kk])
                end
                for k in 1:Ns_; Draw[:, :, k] .= inv(Draw[:, :, k]); end
                mfD27 = (npoints=Ns_, nfield=NF, inverse_blocks=Draw, worstCondition=NaN)
                @printf("  near27 with the transposed void rows: G nnz %d\n", nnz(Gv))
            end
        end
        # 20 Dec 2026 (Nobu): near27 truncated near the cut cells (it is only the predictor; one that converges fast is wanted).
        # FLEXOPT_P27_TRUNC = r (in Δx): rows of nodes with |φ| < r Δx keep only their own 3×3 block ("diag", the true
        # diagonal block, transposed void rows included with FLEXOPT_P27_GHOST=1) or all their entries lumped to the node
        # ("lump", FLEXOPT_P27_TRUNC_MODE=lump); the other rows keep the 27-point redistribution.
        if MF3D && PREDICTOR3D == "near27" && get(ENV, "FLEXOPT_P27_TRUNC", "") != ""
            rT = parse(Float64, ENV["FLEXOPT_P27_TRUNC"]); modeT = get(ENV, "FLEXOPT_P27_TRUNC_MODE", "diag")
            Ns_ = length(solidPtsMF); CIt = CartesianIndices(Nwhole)
            band = [abs(φ(g.xw[CIt[p][1]], g.yw[CIt[p][2]], g.zw[CIt[p][3]])) < rT * dx for p in solidPtsMF]
            It, Jt, Vt = findnz(mfP27)
            for n in eachindex(It)
                pr = (It[n] - 1) ÷ NF + 1
                band[pr] || continue
                q = (Jt[n] - 1) % Ns_ + 1; f = (Jt[n] - 1) ÷ Ns_ + 1
                q == pr && continue
                modeT == "lump" ? (Jt[n] = pr + Ns_ * (f - 1)) : (Vt[n] = 0.0)
            end
            mfP27 = dropzeros!(sparse(It, Jt, Vt, size(mfP27)...))
            if modeT == "lump"     # the Jacobi sweeps of the band rows use their lumped blocks
                Draw = similar(mfD27.inverse_blocks)
                for k in 1:Ns_; Draw[:, :, k] .= inv(mfD27.inverse_blocks[:, :, k]); end
                rvP, nzP = rowvals(mfP27), nonzeros(mfP27)
                L = zeros(NF, NF, Ns_)
                for c in 1:size(mfP27, 2), kk in nzrange(mfP27, c)
                    r = rvP[kk]; pr = (r - 1) ÷ NF + 1
                    band[pr] && (L[(r - 1) % NF + 1, (c - 1) ÷ Ns_ + 1, pr] += nzP[kk])
                end
                for k in 1:Ns_; band[k] && (Draw[:, :, k] .= L[:, :, k]); Draw[:, :, k] .= inv(Draw[:, :, k]); end
                mfD27 = (npoints=Ns_, nfield=NF, inverse_blocks=Draw, worstCondition=NaN)
            end
            @printf("  near27 truncated (%s) within %.1f Δx of Γ: %d of %d rows\n", modeT, rT, count(band), Ns_)
        end
        if MF3D && PREDICTOR3D == "near27" && get(ENV, "FLEXOPT_P27_VARIANT", "") != ""
            vrowsV = ghostVoid === nothing ? Int[] : [(LinearIndices(Nwhole)[G] - 1) * NF + e for G in ghostVoid for e in 1:NF
                if haskey(rowsRaw.A, (LinearIndices(Nwhole)[G] - 1) * NF + e)]
            mfP27, mfD27, mfCentre = near27Variant(mfOp, ENV["FLEXOPT_P27_VARIANT"], solid, mfCentre.inverse_blocks, vrowsV)
        end
        # hybrid predictor study (dev/cutCells/spaiPredictor.jl, 21 Dec 2026): FLEXOPT_P27_SPAI="band,r" uses SPAI rows within
        # band Δx of Γ (patch (2r+1)³) in the CPU march; FLEXOPT_DUMP_MF=<file> saves the complete condensed operator (ghosts and
        # transposed void rows included) and the predictors, then stops. Small boxes: the operator is assembled.
        if MF3D && (get(ENV, "FLEXOPT_DUMP_MF", "") != "" || get(ENV, "FLEXOPT_P27_SPAI", "") != "")
            Ns_ = length(solidPtsMF); Et_ = sparse(transpose(EMF)); Id = Int[]; Jd = Int[]; Vd = Float64[]
            irrIndex = Dict(r => j for (j, r) in enumerate(mfOp.irrRows))
            CId = CartesianIndices(Nwhole); nodes = [Tuple(CId[p]) for p in solidPtsMF]
            # Nitsche: band around the welded interface (near27 converges at the flat free surface)
            dist = NITSCHE3D ? [(g.zw[I[3]] + GL3.depth) / dx for I in nodes] : [φ(g.xw[I[1]], g.yw[I[2]], g.zw[I[3]]) / dx for I in nodes]
            # 22 Dec 2026: for SPAI only the rows of the patches around the band are assembled (|dist| < band + r + 1),
            # so that the set-up no longer needs the whole condensed operator (FLEXOPT_DUMP_MF: all rows)
            rowsNeeded = get(ENV, "FLEXOPT_DUMP_MF", "") != "" ? trues(Ns_) :
                (bwr = parse.(Float64, split(ENV["FLEXOPT_P27_SPAI"], ",")); abs.(dist) .< bwr[1] + bwr[2] + 1)
            for k in findall(rowsNeeded), e in 1:NF
                flexOPT.mfEachCondensed(mfOp, Et_, Ns_, k, e, irrIndex, (kc, f, v) -> (push!(Id, (k - 1) * NF + e); push!(Jd, kc + (f - 1) * Ns_); push!(Vd, v)))
            end
            Ad = sparse(Id, Jd, Vd, Ns_ * NF, Ns_ * NF)
            rowSel = [(k - 1) * NF + e for k in findall(rowsNeeded) for e in 1:NF]
            if size(mfOp.gT, 2) > 0
                Dsel = sparse(rowSel, rowSel, ones(length(rowSel)), Ns_ * NF, Ns_ * NF)
                Ad += Dsel * (mfOp.gT * (sparse(transpose(mfOp.gA)) * EMF))
            end
            xt = randn(Ns_ * NF); yt = similar(xt); mul!(yt, MFAr(mfOp), xt)
            @printf("  condensed operator assembled (%d of %d nodes): check vs matrix-free product %.1e\n", count(rowsNeeded), Ns_,
                norm((Ad * xt - yt)[rowSel]) / norm(yt[rowSel]))
            if get(ENV, "FLEXOPT_DUMP_MF", "") != ""
                JLD2.jldsave(ENV["FLEXOPT_DUMP_MF"]; A=Ad, P27=mfP27, D27=mfD27, centre=mfCentre.inverse_blocks, nodes, NF, Ns=Ns_, dist, shape=Tuple(Nwhole))
                exit(0)
            end
            bwS, rS = parse.(Float64, split(ENV["FLEXOPT_P27_SPAI"], ","))
            spaiQ, spaiMask = spaiMatrix(Ad, nodes, dist, Ns_, NF, bwS, Int(rS))
            global SPAI3D = (Q=flexOPT.fastSpMV(spaiQ, "csr"), mask=spaiMask, Qraw=spaiQ); Ad = nothing
        end
        @printf("  matrix-free set-up %.1f s, live %.1f GB, max RSS %.1f GB\n", tMF, Base.gc_live_bytes() / 1e9, Sys.maxrss() / 1e9)
        flush(stdout)
    end
    if MF3D
        LIw = LinearIndices(Nwhole)
        solidPts = solidPtsMF; Ns = length(solidPts); E = EMF
        rowsS = Int[]
        predictor = mfCentre
        marchPredictor = predictor
        if MARCH3D == "lumped" && PREDICTOR3D == "near27"
            P27op = flexOPT.fastSpMV(mfP27, "csr")
            tmp27 = zeros(Ns * NF); res27 = zeros(Ns * NF)
            marchPredictor = SPAI3D === nothing ? ((y, r) -> applyNear27!(y, r, predictor, P27op, mfD27, P27SWEEPS3D, tmp27, res27)) :
                hybridPredictor(predictor.inverse_blocks, mfD27.inverse_blocks, P27op, SPAI3D.Q, SPAI3D.mask, P27SWEEPS3D, Ns, NF)
            @printf("  near27 predictor (matrix-free set-up): nnz %.0f per row, %d Jacobi sweeps\n", nnz(mfP27) / (Ns * NF), P27SWEEPS3D)
        end
        ArOp, LrOp = MFAr(mfOp), MFLr(mfOp)
        # 20 Dec 2026 (Nobu): ρ(I - Q A) of the corrections (power iteration), where the dominant mode sits
        if get(ENV, "FLEXOPT_RHO", "0") == "1"
            nRho = Ns * NF; x = randn(nRho); x ./= norm(x); y = similar(x); q = similar(x); ρest = 0.0
            for it in 1:parse(Int, get(ENV, "FLEXOPT_RHO_IT", "300"))
                mul!(y, ArOp, x); marchPredictor isa NamedTuple ? flexOPT.applyLumpedFuturePredictor!(q, marchPredictor, y) : marchPredictor(q, y); y .= x .- q
                ρest = norm(y); x .= y ./ ρest
                it % 50 == 0 && @printf("  rho(I-QA) it %d: %.4f\n", it, ρest)
            end
            amp = [norm(x[(k - 1) * NF .+ (1:NF)]) for k in 1:Ns]
            CIw_ = CartesianIndices(Nwhole); kmax = argmax(amp); I0 = CIw_[solidPts[kmax]]
            dφ = φ(g.xw[I0[1]], g.yw[I0[2]], g.zw[I0[3]]) / dx
            near = sum(amp[k]^2 for k in 1:Ns if abs(φ(g.xw[CIw_[solidPts[k]][1]], g.yw[CIw_[solidPts[k]][2]], g.zw[CIw_[solidPts[k]][3]])) < 3dx)
            @printf("  rho(I-QA) = %.4f; dominant mode max at φ = %.2f Δx, %.0f %% of its energy within 3 Δx of Γ\n", ρest, dφ, 100near)
            flush(stdout)
        end
        spmv = "matrixfree"
        system = stubMF; rows = nothing; rowsRaw = nothing; GC.gc()
        @printf("  condensed system (matrix-free): %d material nodes, worst block condition %.2e\n", Ns, predictor.worstCondition)
    else
        @printf("  memory before installing rows: %.1f GB (max RSS)\n", Sys.maxrss() / 1e9)
        # one stage at a time, the previous matrices freed before the next (17 Dec 2026: 73 GB peak at 500 m)
        GC.gc(true)
        @printf("  before installing: live %.1f GB (volume A+L+R %.1f GB)\n", Base.gc_live_bytes() / 1e9,
            12 * (nnz(volume.A_unknown) + nnz(volume.L_known) + nnz(volume.R_force)) / 1e9); flush(stdout)
        if get(ENV, "FLEXOPT_MEM_PROBE", "") == "1"     # 18 Dec 2026: where the live memory sits
            for (name, obj) in (("recipe3D", recipe3D), ("scheme3D", scheme3D), ("volume", volume), ("geom", geom),
                    ("rows", rows), ("aggregation", aggregation), ("modelsWhole", modelsWhole))
                @printf("  MEM %-12s %8.2f GB\n", name, Base.summarysize(obj) / 1e9); flush(stdout)
            end
            for f in fieldnames(typeof(volume))
                sz = Base.summarysize(getfield(volume, f)); sz > 1e8 && @printf("  MEM volume.%-20s %8.2f GB\n", f, sz / 1e9)
            end
            for f in fieldnames(typeof(geom))
                sz = Base.summarysize(getfield(geom, f)); sz > 1e8 && @printf("  MEM geom.%-22s %8.2f GB\n", f, sz / 1e9)
            end
        end
        system = flexOPT.installRows(volume, rows); volume = nothing; rows = nothing; GC.gc()
        @printf("  rows installed: live %.1f GB\n", Base.gc_live_bytes() / 1e9); flush(stdout)
        system = flexOPT.legacyCutCells().applyAggregation(system, aggregation); GC.gc()
        isempty(farVoid) || (system = flexOPT.pinRows(system, farVoid); GC.gc())
        @printf("  aggregation applied: live %.1f GB, max RSS %.1f GB\n", Base.gc_live_bytes() / 1e9, Sys.maxrss() / 1e9)

        # condensation of the void constraints: u = E u_r, u_r = unknowns of the material nodes;
        # extended void nodes u_v = Σ w u_J (J material), far void u = 0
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
        end
        if get(ENV, "FLEXOPT_DUMP_AR", "") != ""        # condensed system for offline predictor studies
            solidIdx = [Tuple(CartesianIndices(Nwhole)[p]) for p in solidPts]
            JLD2.jldsave(ENV["FLEXOPT_DUMP_AR"]; Ar, NF, Ns, solidIdx, Nwhole=Tuple(Nwhole))
            println("  Ar dumped to ", ENV["FLEXOPT_DUMP_AR"])
        end
        tPred = @elapsed predictor = predictorBlocks(Ar, NF, Ns, falses(Ns))
        @printf("  condensed system: %d material nodes (%.0f s); predictor %.0f s, worst block condition %.2e\n",
            Ns, tCond, tPred, predictor.worstCondition)

        marchPredictor = predictor
        if MARCH3D == "lumped" && PREDICTOR3D == "near27"
            tP27 = @elapsed begin
                P27, D27 = near27Predictor(Ar, NF, Ns, solidPts, Nwhole)
                P27op = flexOPT.fastSpMV(P27, flexOPT.spmvKind() == "stencil" ? "csr" : flexOPT.spmvKind())
                tmp27 = zeros(size(Ar, 1)); res27 = zeros(size(Ar, 1))
                marchPredictor = (y, r) -> applyNear27!(y, r, predictor, P27op, D27, P27SWEEPS3D, tmp27, res27)
            end
            @printf("  near27 predictor: nnz %.0f per row, %d Jacobi sweeps (%.1f s)\n", nnz(P27) / size(Ar, 1), P27SWEEPS3D, tP27)
        end

        if MFCHECK3D        # matrix-free products vs the assembled ones (same random vectors)
            xr = randn(Ns * NF); kk = randn(NP * NF * 2)
            y1 = Ar * xr; y2 = zeros(Ns * NF); mul!(y2, MFAr(mfOp), xr)
            @printf("  MF CHECK A_r: rel. diff %.2e\n", norm(y1 - y2) / norm(y1))
            y1 = Lr * kk; mul!(y2, MFLr(mfOp), kk)
            @printf("  MF CHECK L_r: rel. diff %.2e\n", norm(y1 - y2) / norm(y1))
            inside = repeat(mfOp.wC .== 1.0, NF * 2)
            for (lab, msk) in (("inside", inside), ("padding", .!inside)), t in 1:2
                kt = zeros(NP * NF * 2); rng = (t - 1) * NP * NF + 1:t * NP * NF
                kt[rng] .= (kk .* msk)[rng]
                y1 = Lr * kt; mul!(y2, MFLr(mfOp), kt)
                @printf("  MF CHECK L_r columns %s level %d: rel. diff %.2e (|y| %.2e)\n", lab, t, norm(y1 - y2) / norm(y1), norm(y1))
            end
            LIc = LinearIndices(Nwhole); ic, jc, kc = cld.(Nwhole, 2)
            for (lab, pts) in (("x line", [CartesianIndex(i, jc, kc) for i in 1:Nwhole[1]]),
                               ("z line", [CartesianIndex(ic, jc, k) for k in 1:Nwhole[3]]))
                ws = Float64[]
                for G in pts
                    j = LIc[G]; e1 = zeros(NP * NF * 2); e1[j + NP * NF] = 1.0
                    y1 = Lr * e1; mul!(y2, MFLr(mfOp), e1)
                    i = argmax(abs.(y2)); push!(ws, y2[i] == 0 ? NaN : y1[i] / y2[i] * mfOp.wC[j])
                end
                println("  MF CHECK assembled weight, $lab: ", round.(ws; sigdigits=4))
                println("  MF CHECK my weight,        $lab: ", round.([mfOp.wC[LIc[G]] for G in pts]; sigdigits=4))
            end
            println("  MF CHECK padLower $(padLower), Nmodel $(Nmodel), whole $(Nwhole), damping $(damping)")
            let G = CartesianIndex(2, jc, kc), j = LinearIndices(Nwhole)[G], e1 = zeros(NP * NF * 2)
                e1[j + NP * NF] = 1.0; y1 = Lr * e1; mul!(y2, MFLr(mfOp), e1)
                CIc = CartesianIndices(Nwhole)
                for i in eachindex(y2)
                    (y2[i] == 0 && y1[i] == 0) && continue
                    P_ = CIc[solidPts[(i - 1) ÷ NF + 1]]
                    abs(y2[i]) > 1e-3 * maximum(abs, y2) || continue
                    @printf("  MF CHECK col %s row %s e%d: assembled %.4e mine/w %.4e ratio %.4f\n", Tuple(G), Tuple(P_), (i - 1) % NF + 1,
                        y1[i], y2[i] / mfOp.wC[j], y1[i] / (y2[i] / mfOp.wC[j]))
                end
            end
            mul!(y2, MFLr(mfOp), kk, -2.0, 0.0); y2 .+= 3 .* y1; mul!(y2, MFLr(mfOp), kk, 2.0, 1.0)
            @printf("  MF CHECK L_r (α, β): rel. diff %.2e\n", norm(3 .* y1 - y2) / norm(y1))
            @printf("  MF CHECK centre blocks: max diff %.2e\n", maximum(abs.(predictor.inverse_blocks .- mfCentre.inverse_blocks)))
            if PREDICTOR3D == "near27"
                P27c, D27c = near27Predictor(Ar, NF, Ns, solidPts, Nwhole)
                @printf("  MF CHECK near27: P27 max diff %.2e, D blocks %.2e\n", maximum(abs.(P27c - mfP27)),
                    maximum(abs.(D27c.inverse_blocks .- mfD27.inverse_blocks)))
            end
            flush(stdout)
        end
        # sparse products of the march (perf step 2, src/numSolvers/stencilOperator.jl):
        # FLEXOPT_SPMV=csr (default, threaded) | csc (SparseArrays, 1 thread) | stencil (threaded, 27/125 pts)
        spmv = flexOPT.spmvKind()
        stencilRadius = CUT_SCHEME == "OPT5" ? 2 : 1
        tSpmv = @elapsed begin
            ArOp = flexOPT.fastSpMV(Ar, spmv; shape=Nwhole, NE=NF, radius=stencilRadius, rowPoints=solidPts, colPoints=solidPts)
            LrOp = flexOPT.fastSpMV(Lr, spmv; shape=Nwhole, NE=NF, radius=stencilRadius, rowPoints=solidPts, colPoints=1:NP)
        end
        if spmv != "csc"
            Ar = nothing; Lr = nothing; GC.gc()
            info = ArOp isa flexOPT.StencilOperator ? @sprintf(" (Ar: %d stencil points, %d CSR rows)",
                flexOPT.nRegularPoints(ArOp), flexOPT.nIrregularRows(ArOp)) : ""
            @printf("  sparse products: %s, %d threads, set up in %.1f s%s\n", spmv, Threads.nthreads(), tSpmv, info)
        end

    end

    # source: Gaussian weights (model-box nodes) → whole grid, 9 force columns per node
    specs = case3DSourceWeights(case, g.x, g.y, g.z)
    n = case3DForce(case)
    NFP, NFF = system.NforcePoints, system.NForceField
    srcCols = Int[]; srcVals = Float64[]           # value = weight · direction component; × wavelet(t)
    for (i, j, k, w) in specs
        Iw = CartesianIndex(i, j, k) + padLower
        solid[Iw] || error("source touches the void")
        lp = LIw[Iw]
        for s in 1:3, c in 1:3
            push!(srcCols, lp + (c - 1) * NFP + (s - 1) * NFP * NFF)
            push!(srcVals, w * n[c])
        end
    end
    Rsrc = MF3D ? mfSourceMatrix(mfOp, irrRMF, srcCols, stubMF) : system.R_force[rowsS, srcCols]
    if MFCHECK3D
        @printf("  MF CHECK source: max diff %.2e (max %.2e)\n", maximum(abs.(Rsrc - mfSourceMatrix(mfOp, irrRMF, srcCols, stubMF))),
            maximum(abs.(Rsrc)))
    end
    system = nothing; GC.gc()
    sourceScale = GC3.force * dt^2 / (GC3.rho * dx^3)
    slotOf = repeat(repeat(1:3, inner=3), length(specs))     # s for each column (c fastest)

    # receivers
    receivers = case3DReceivers(case)
    recNodes = Dict{String,Tuple{Vector{Int},Vector{Float64}}}()
    for line in (:deep, :shallow), (ir, p) in enumerate(receivers[line])
        nodes, w = REC_INTERP3D == "cubic" ? tricubic(g.xw, g.yw, g.zw, p.r) : trilinear(g.xw, g.yw, g.zw, p.r)
        if !all(I -> checkbounds(Bool, solid, I), nodes)
            (TINY3D || SMALL3D) || error("receiver $line $ir outside the grid")
            continue                                   # test sizes: receivers off the small box are skipped
        end
        all(solid[I] for I in nodes) || error("receiver $line $ir interpolates from the void")
        recNodes["$(line)_$(ir)"] = ([LIw[I] for I in nodes], w)
    end

    # march: A_r u_r = -L_r u_known + R_r f, BiCGStab preconditioned by the lumped blocks
    steps = ceil(Int, size3D.duration / dt)
    known = zeros(NP, NF, 2)
    nr = Ns * NF
    ur = zeros(nr); urm1 = zeros(nr); rhs = zeros(nr); u = zeros(NP * NF); urPrev = zeros(nr)
    # velocity sponge on the condensed unknowns (field-major: k + Ns (f − 1))
    spongeR = let sp = flexOPT.velocitySponge(cerjan, Tuple(Nwhole))
        red = zeros(Int, NP); red[solidPts] .= 1:Ns
        keep = [i for i in eachindex(sp.idx) if red[sp.idx[i]] > 0]
        SPONGE3D == "velocity" ? (idx=red[sp.idx[keep]], G=sp.G[keep]) : (idx=Int[], G=Float64[])
    end
    @printf("  sponge: %s, %d condensed padding nodes\n", SPONGE3D, length(spongeR.idx))
    work = (r=zeros(nr), rhat=zeros(nr), p=zeros(nr), v=zeros(nr), s=zeros(nr), t=zeros(nr), y=zeros(nr), z=zeros(nr))
    fvals = zeros(length(srcCols))
    rec = Dict(k => zeros(3, steps + 1) for k in keys(recNodes))
    iters = zeros(Int, steps); resid = zeros(steps)
    if MFGPU3D != ""
        (MF3D && MARCH3D == "lumped" && GUESS3D == "extrap") || error("FLEXOPT_GPU needs FLEXOPT_MATRIX_FREE=1 and the lumped march")
        gpuBackend = mfBackend(MFGPU3D)
        gpuT = flexOPT.deviceFloatType(gpuBackend; request=MFGPU_FLOAT3D)
        @printf("  device march: %s, %s\n", MFGPU3D, gpuT); flush(stdout)
        gpu = mfDeviceMarch(mfOp, mfCentre, mfP27, mfD27, Rsrc, srcVals, slotOf, sourceScale, gc3Ricker, recNodes, steps, dt;
            corrections=CORRECTIONS3D, sweeps=P27SWEEPS3D, near27=(PREDICTOR3D == "near27"), backend=gpuBackend, T=gpuT,
            sponge=spongeR, spai=(SPAI3D === nothing ? nothing : (Q=SPAI3D.Qraw, mask=SPAI3D.mask)), freqs=(s = get(ENV, "FLEXOPT_DFT_FREQS", ""); isempty(s) ? Float64[] : parse.(Float64, split(s, ","))))
        rec = gpu.rec; marchTime = gpu.marchTime
        if !isempty(gpu.freqs)   # check: the running DFT at the receiver nodes vs the DFT of the receiver traces
            for (key, (lps, w)) in Iterators.take(sort(collect(recNodes); by=first), 1), f in gpu.freqs
                q = findfirst(==(f), gpu.freqs)
                Ur = [sum(w[i] * gpu.spectrum[lps[i] + NP * (c - 1), q] for i in eachindex(lps)) for c in 1:3]
                Ut = [sum(rec[key][c, n+1] * cis(-2π * f * n * dt) * dt for n in 1:steps) for c in 1:3]
                @printf("  running DFT %s at %.2f Hz: rel. diff. to the DFT of the trace %.2e\n", key, f,
                    maximum(abs, Ur - Ut) / max(maximum(abs, Ut), eps()))
            end
        end
        @printf("  march %.1f s on %s (%s), device set-up %.1f s (+ initialisation %.1f s)\n", marchTime, MFGPU3D, gpuT,
            gpu.setupTime, gpu.initTime)
    else
        ArT, LrT = TimedOp(ArOp), TimedOp(LrOp)
        tSolve = 0.0; tRhs = 0.0; PREDICTOR_SECONDS[] = 0.0
        t0 = time(); stopped = false; lastStep = steps
        for nstep in 1:steps
            for q in eachindex(fvals)
                fvals[q] = sourceScale * srcVals[q] * gc3Ricker((nstep - 3 + slotOf[q]) * dt)
            end
            tRhs += @elapsed begin
                mul!(rhs, LrT, vec(known), -1.0, 0.0)
                mul!(rhs, Rsrc, fvals, 1.0, 1.0)
            end
            tS = time_ns()
            urPrev .= ur
            if MARCH3D == "lumped" && GUESS3D == "extrap"     # ur ← 2u^n - u^(n-1), urm1 ← u^n
                work.p .= ur; ur .= 2 .* ur .- urm1; urm1 .= work.p
            end
            used, rel = MARCH3D == "bicgstab" ?
                bicgstabLumped!(ur, ArT, rhs, predictor, work; tol=pc3D.tolerance, maxit=pc3D.maxIterations) :
                richardsonLumped!(ur, ArT, rhs, marchPredictor, work, CORRECTIONS3D;
                    monitor=nstep % max(1, steps ÷ 20) == 0, guess=GUESS3D == "extrap")
            tSolve += (time_ns() - tS) / 1e9
            iters[nstep] = used; resid[nstep] = rel
            @inbounds for f in 1:NF, (q, k) in enumerate(spongeR.idx)
                j = k + (f - 1) * Ns
                ur[j] = urPrev[j] + spongeR.G[q] * (ur[j] - urPrev[j])
            end
            mul!(u, E, ur)
            amp = maximum(abs, u)
            if !isfinite(amp) || amp > 1e8
                @warn "stopping: blow-up" nstep amp
                stopped = true; lastStep = nstep - 1; break
            end
            known[:, :, 1] .= @view known[:, :, 2]
            known[:, :, 2] .= reshape(u, NP, NF)
            for (key, (lps, w)) in recNodes, c in 1:3
                rec[key][c, nstep+1] = sum(w[q] * u[lps[q] + (c - 1) * NP] for q in eachindex(lps))
            end
            if nstep % max(1, steps ÷ 20) == 0
                el = time() - t0
                @printf("  step %5d / %d  t = %.2f s  max|u| %.2e  solver it %d res %.1e  (%.0f s, ETA %.0f s)\n",
                    nstep, steps, nstep * dt, amp, used, resid[nstep], el, el / nstep * (steps - nstep))
            end
        end
        stopped && error("propagation stopped early (blow-up) for $case")
        marchTime = time() - t0
        @printf("  march %.1f s = BiCGStab %.1f s [Ar products %.1f s (%d, %.2f ms each), predictor %.1f s, vectors %.1f s]\n",
            marchTime, tSolve, ArT.seconds, ArT.calls, 1e3 * ArT.seconds / max(ArT.calls, 1), PREDICTOR_SECONDS[],
            tSolve - ArT.seconds - PREDICTOR_SECONDS[])
        @printf("        + right-hand side %.1f s [Lr products %.1f s (%.2f ms each)] + rest of the step %.1f s\n",
            tRhs, LrT.seconds, 1e3 * LrT.seconds / max(LrT.calls, 1), marchTime - tSolve - tRhs)
    end
    traces = Dict{String,Any}()
    for line in (:deep, :shallow), (ir, p) in enumerate(receivers[line])
        haskey(rec, "$(line)_$(ir)") || continue
        r = rec["$(line)_$(ir)"]
        u1, u2, un = case3DRotate(case, r[1, :], r[2, :], r[3, :])
        traces["$(line)_$(ir)"] = (xp_km=p.xp / 1e3, yp_km=p.yp / 1e3, line=String(line), u1=u1, u2=u2, un=un)
    end
    Dict{String,Any}("case" => case, "times" => collect(0:steps) .* dt, "traces" => traces,
        "selfCheck" => selfCheck, "nCut" => length(cut), "nMerged" => nMerged,
        "nExtended" => length(aggregation) - nMerged, "solverIterations" => iters, "solverResiduals" => resid,
        "marchTime" => marchTime, "rowsTime" => tRows, "spmv" => spmv, "wholeShape" => Nwhole,
        "volumeTime" => tBuild, "volumeLoaded" => opInfo.loaded, "geometryTime" => tGeom, "dt" => dt, "dx" => dx,
        "steps" => steps, "threads" => Threads.nthreads(), "scheme" => CUT_SCHEME,
        "predictor" => PREDICTOR3D, "matrixFree" => MF3D, "device" => MFGPU3D, "sponge" => SPONGE3D,
        "ghostTime" => tGhost, "boundary" => GHOST3D ? "ghost" : "aggregation", "receivers" => REC_INTERP3D,
        "mfSetupTime" => (MF3D ? tMF : 0.0) + (MFGPU3D != "" ? gpu.setupTime : 0.0),
        "deviceInitTime" => MFGPU3D != "" ? gpu.initTime : 0.0,
        "material" => (case == "layer3D" && get(ENV, "FLEXOPT_MATERIAL_POINT", "0") != "1") ?
            "cellAverage" * (get(ENV, "FLEXOPT_MATERIAL_AVG", "arithmetic") == "harmonic" ? "Harmonic" : "") : "point")
end

params3D(case) = Dict{String,Any}("stage" => "run3D", "case" => case, "scheme" => CUT_SCHEME,
    "geometry" => CUT_GEOMETRY, "extension" => String(CUT_EXTENSION), "dx" => GC3.dx,
    "halfWidth" => size3D.halfWidth, "below" => size3D.below, "padding" => size3D.padding,
    "duration" => size3D.duration, "codeVersion" => RUN3D_VERSION,
    (CMAME_3D_SET == "standard" ? () : ("set" => CMAME_3D_SET,))...,
    (get(ENV, "FLEXOPT_P27_SPAI", "") == "" ? () : ("spai" => ENV["FLEXOPT_P27_SPAI"],))...,
    (get(ENV, "FLEXOPT_SNAP_EPS", "0") == "0" ? () : ("snapEps" => ENV["FLEXOPT_SNAP_EPS"],))...,
    (get(ENV, "FLEXOPT_SURFACE_OFFSET", "0") == "0" ? () : ("surfaceOffset" => ENV["FLEXOPT_SURFACE_OFFSET"],))...,
    (get(ENV, "FLEXOPT_HILL_TAIL", "0") == "1" && case == "hill3D" ? ("hillTail" => "full",) : ())...,
    (NITSCHE3D ? ("nitsche" => string(Nitsche3DOptions()),) : ())...,
    (isnan(CFL3D) ? () : ("cfl" => CFL3D,))...,
    (MARCH3D == "bicgstab" ? () : ("march" => MARCH_LABEL3D,))...,
    (REC_INTERP3D == "cubic" ? ("receivers" => "cubic",) : ())...,
    (GHOST3D ? ("boundary" => "ghost", "ghostBand" => GHOST_BAND3D) : ())...,
    (SPONGE3D == "velocity" ? ("sponge" => "velocity",) : SPONGE3D == "none" ? ("sponge" => "none",) : ())...,
    (MFGPU3D != "" ? ("device" => "$(MFGPU3D)$(mfGpuBits3D())",) : ())...,
    (MF3D ? ("operator" => flexOPT.mfCerjanVolume() ? "matrixFreeCerjanVolume" : "matrixFree",) : ())...,
    (case == "layer3D" && get(ENV, "FLEXOPT_MATERIAL_POINT", "0") != "1" ? ("material" => "cellAverage" * (get(ENV, "FLEXOPT_MATERIAL_AVG", "arithmetic") == "harmonic" ? "Harmonic" : ""),) : ())...)
cacheFile3D(case) = datadir("dev/cutCells", "run3D_$(commonBatchs.hash_parameters(params3D(case))).jld2")

results3D = Dict{String,Any}()
for case in cases3D
    println("\n== 3-D $(CUT_VARIANT): $case (θ = $(case3DTheta(case))°, φ = $(case3DAzimuth(case))°)",
        TINY3D ? "  [--tiny]" : SMALL3D ? "  [--small]" : "")
    REDO3D && isfile(cacheFile3D(case)) && rm(cacheFile3D(case))
    results3D[case] = myProduceOrLoad(cfg -> run3D(case), params3D(case), "dev/cutCells", "run3D")
    tr = results3D[case]["traces"]["deep_3"]
    @printf("  check above the source: max(|u_1|,|u_2|)/max|u_n| = %.3f (≈ 0)\n",
        max(maximum(abs, tr.u1), maximum(abs, tr.u2)) / max(maximum(abs, tr.un), eps()))
    println("  -> ", cacheFile3D(case))
    if MARCH3D != "bicgstab"           # compare with the BiCGStab reference (raw traces) if cached
        refParams = delete!(copy(params3D(case)), "march")
        refFile = datadir("dev/cutCells", "run3D_$(commonBatchs.hash_parameters(refParams)).jld2")
        if isfile(refFile)
            ref = load(refFile)
            ref = haskey(ref, "traces") ? ref : first(values(ref))
            worst = 0.0; l2n = 0.0; l2d = 0.0
            for (key, t) in results3D[case]["traces"], comp in (:u1, :u2, :un)
                a, b = getproperty(t, comp), getproperty(ref["traces"][key], comp)
                worst = max(worst, maximum(abs, a .- b)); l2n += sum(abs2, a .- b); l2d += sum(abs2, b)
            end
            peak = maximum(maximum(abs, getproperty(t, c)) for t in values(ref["traces"]) for c in (:u1, :u2, :un))
            @printf("  vs BiCGStab 1e-10 (all traces, raw): max|Δu|/max|u| = %.2e, ‖Δu‖/‖u‖ = %.2e; march %.1f s vs %.1f s\n",
                worst / peak, sqrt(l2n / l2d), results3D[case]["marchTime"], ref["marchTime"])
        else
            println("  (no BiCGStab reference cached: run without FLEXOPT_MARCH first)")
        end
    end
end
