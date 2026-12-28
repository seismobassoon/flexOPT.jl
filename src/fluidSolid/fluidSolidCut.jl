# src/fluidSolid/fluidSolidCut.jl -- fluid–solid interface (sea floor) that does NOT follow the grid, for the u + P
# frequency-domain coupling of src/fluidSolid/fluidSolidUP.jl, built on the cut-cell machinery of src/cutCells
# (weak form, cut moments, sliver aggregation). Claude-authored 2026-12-18 (Nobu's option A); moved from helpers/ to src/fluidSolid
# on Nobu's OK (18 Dec, 12:15) after the dev/japanTrench_dec2026 stages `cut`, `tilt`, `trench`.
#
# Level set φ on the grid: φ <= 0 solid (side "−"), φ > 0 fluid (side "+"); n = ∇φ/|∇φ| points into the fluid.
# Weak form, each side over its own part of the test-function support (cutCellRows), plus the interface terms:
#   solid rows   (−∇·σ − ρω²u = f):   cut row + (1/dx) ∫_Γ w p n dΓ                   (σ·n = −p n)
#   fluid rows   (−∇·(∇p/ρ) − ω²p/(ρc²) = 0):   cut row/ρf + (ω²/dx) ∫_Γ w u·n dΓ     (∂ₙp = ρf ω² u·n)
# with the grid scaled to Δ = 1 (Γ integrals in cell units; the 1/dx comes from K = −∇·(C/dx² ∇)).
# Trial values on Γ: multilinear interpolation of the cell corners (the hat basis of the OPT3 test functions);
# corners on the other side are the extended values of sliverAggregation. Γ inside a cell: the piecewise-planar
# zero set of φ on the Kuhn simplices (the same geometry as the cut moments), 3-point Gauss per segment (2-D),
# a degree-5 rule per triangle (3-D).
#
# Unknown layout as FluidSolidUP: index(node, f) = node + (f − 1) Np, f = 1 p, 2…D+1 u.
#
# boundary = :ghost (default since 20 Dec 2026, N. Fuji: "fluidSolidCut aux fantômes"): instead of sliver aggregation,
# the other-side nodes within `fit.band` cells of Γ get GHOST values (src/cutCells/ghostBoundaries.jl, exact normals
# from the level set): u extended with σ·n = 0 (ghostMapElastic), p with ∂p/∂n = 0 (ghostMapScalar); the true
# condition σ·n = −p n, ∂ₙp = ρf ω² u·n is carried by the Γ integrals (B) applied to the ghost-extended fields, and
# every block is reduced on the test side by the same map (Eᵀ D X E, D = rows whose support touches the own side):
# the two coupling blocks stay exact transposes. The reduced blocks are stored back in the full (D+1)Np layout:
# rows of own nodes = reduced rows, rows of ghost nodes = the extension constraint x_I − (E x_own)_I = 0 (rhs 0,
# listed in `constrained` as before), identity rows elsewhere; callers are unchanged. 3-D with a fluid: no 3-D
# scalar ghost map yet → legacy aggregation (warning). boundary = :legacy: flexOPT.legacyCutCells() aggregation.
module FluidSolidCut
using SparseArrays, LinearAlgebra, StaticArrays
const FO = parentmodule(@__MODULE__)          # flexOPT (this file is include'd inside it)
export CutUPParts, cutUPParts, cutUPOperator, interfaceMatrix

"""
    weakPrepared(recipe, models; name) -> prepared

Volume operator (prepareLinearSystem) of a weak-form static / frequency recipe on the grid of `models`.
"""
function weakPrepared(recipe, models; name="cutUP")
    fam = (models=models, modelPoints=size(models[1]), Δ=ntuple(_ -> 1.0, ndims(models[1])), modelName=name)
    num = FO.numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe, "modelFam" => fam,
        "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing, "representation" => "matrixfree"))["numOperators"]
    FO.prepareLinearSystem(num)
end

"Volume + cut rows of one material set on one side; returns (A, R) with rows in the BLOCK layout."
function cutSide(recipe, scheme, geom, models, side; name="cutUP")
    prep = weakPrepared(recipe, models; name=name)
    cut = FO.cutNodes(geom; side=side)
    rows = FO.cutCellRows(scheme, geom, cut, models, prep; side=side)
    prep = FO.installRows(prep, rows)
    NF, Np = prep.NField, prep.NpointsSpace
    pr = [NF * (p - 1) + f for f in 1:NF for p in 1:Np]
    prep.A_unknown[pr, :], prep.R_force[pr, :]
end

"""
    interfaceMatrix(ls) -> (B, D)

B[i + (c−1)Np, j] = ∫_Γ w_i N_j n_c dΓ (cell units), Γ = {φ = 0} (piecewise planar on Kuhn simplices),
w_i, N_j the multilinear hats of nodes i, j. D Np × Np.
"""
function interfaceMatrix(ls)
    φ = ls.φ; shape = size(φ); D = length(shape); Np = prod(shape); LI = LinearIndices(shape)
    corners = CartesianIndices(ntuple(_ -> 0:1, D))
    hat(k, y) = prod(k[d] == 1 ? y[d] : 1 - y[d] for d in 1:D)
    I_ = Int[]; J_ = Int[]; V_ = Float64[]
    gx = (-sqrt(3 / 5), 0.0, sqrt(3 / 5)); gw = (5 / 9, 8 / 9, 5 / 9)
    # degree-5 triangle rule (Dunavant, 7 points; barycentric, weights sum 1)
    a1, b1 = 0.059715871789770, 0.470142064105115; a2, b2 = 0.797426985353087, 0.101286507323456
    triP = ((1 / 3, 1 / 3, 1 / 3), (a1, b1, b1), (b1, a1, b1), (b1, b1, a1), (a2, b2, b2), (b2, a2, b2), (b2, b2, a2))
    triW = (0.225, 0.132394152788506, 0.132394152788506, 0.132394152788506, 0.125939180544827, 0.125939180544827, 0.125939180544827)
    for c in CartesianIndices(shape .- 1)
        φc = [φ[c+k] for k in corners]
        (all(<=(0.0), φc) || all(>(0.0), φc)) && continue
        for simplex in FO.kuhnSimplices(D)
            V = [SVector{D,Float64}(v) for v in simplex]
            f = [φ[c+CartesianIndex(v)] for v in simplex]
            any(<=(0.0), f) && any(>(0.0), f) || continue
            # gradient of the linear φ on the simplex: [V_k − V_1] g = f_k − f_1
            Mg = reduce(vcat, [transpose(V[k] - V[1]) for k in 2:D+1]); g = Mg \ (f[2:end] .- f[1])
            n = g / norm(g)
            P = SVector{D,Float64}[]
            for a in 1:D+1, b in a+1:D+1
                (f[a] <= 0) == (f[b] <= 0) && continue
                t = f[a] / (f[a] - f[b]); push!(P, V[a] + t * (V[b] - V[a]))
            end
            quad = Tuple{SVector{D,Float64},Float64}[]
            if D == 2
                length(P) == 2 || continue
                L = norm(P[2] - P[1]); L < 1e-14 && continue
                for q in 1:3
                    push!(quad, ((P[1] + P[2]) / 2 + gx[q] * (P[2] - P[1]) / 2, gw[q] * L / 2))
                end
            else
                tris = length(P) == 3 ? [(P[1], P[2], P[3])] : length(P) == 4 ? _quadTris(P) : continue
                for (A, B, C) in tris
                    area = norm(cross(B - A, C - A)) / 2; area < 1e-14 && continue
                    for q in eachindex(triW)
                        l = triP[q]; push!(quad, (l[1] * A + l[2] * B + l[3] * C, triW[q] * area))
                    end
                end
            end
            for (y, wq) in quad, ki in corners, kj in corners
                v = wq * hat(ki, y) * hat(kj, y)
                v == 0 && continue
                i = LI[c+ki]; j = LI[c+kj]
                for d in 1:D
                    push!(I_, i + (d - 1) * Np); push!(J_, j); push!(V_, v * n[d])
                end
            end
        end
    end
    sparse(I_, J_, V_, D * Np, Np), D
end
# a planar quadrilateral from 4 unordered points: order by angle around the centroid, split in two
function _quadTris(P)
    c = sum(P) / 4; e1 = normalize(P[1] - c); nrm = normalize(cross(P[2] - P[1], P[3] - P[1]))
    norm(nrm) > 0 || (nrm = normalize(cross(P[2] - P[1], P[4] - P[1])))
    e2 = cross(nrm, e1)
    Q = sort(P; by=p -> atan(dot(p - c, e2), dot(p - c, e1)))
    [(Q[1], Q[2], Q[3]), (Q[1], Q[3], Q[4])]
end

"""
    CutUPParts

Frequency-independent pieces of the cut u + P operator on one grid (see `cutUPParts`).
"""
struct CutUPParts{D}
    shape::NTuple{D,Int}; dx::Float64; ρf::Float64; cf::Float64; ηf::Float64
    Kp::SparseMatrixCSC{Float64,Int}; Mp::SparseMatrixCSC{Float64,Int}           # fluid: −∇·(∇/dx²), mass (Np²)
    Ku::SparseMatrixCSC{Float64,Int}; Mu::SparseMatrixCSC{Float64,Int}           # solid: stiffness (λ,μ/dx²), mass ρ
    Mg::SparseMatrixCSC{Float64,Int}; Ru::SparseMatrixCSC{Float64,Int}           # sponge mass ργ, force map
    Mpg::SparseMatrixCSC{Float64,Int}                                           # fluid sponge mass γf
    B::SparseMatrixCSC{Float64,Int}                                             # ∫_Γ w N n (D Np × Np)
    fluidRows::BitVector; solidRows::BitVector                                  # nodes with an equation
    aggP::Vector{Any}; aggU::Vector{Any}                                        # sliverAggregation, both sides (:legacy)
    hasFluid::Bool
    G::SparseMatrixCSC{Float64,Int}                                             # ghost constraint rows (:ghost), N × N
    ghostRows::Vector{Int}                                                      # rows of G (full layout)
    boundary::Symbol
    Bp::SparseMatrixCSC{Float64,Int}                                            # (:ghost) fluid rows ← u, = Bᵀ if no rowMask
end

"""
    cutUPParts(recipe, scheme, ls, dx; λ, μ, ρ, γ=nothing, ρf, cf, ηf=0, fluid=true)

`recipe`: weak-form `2DsismoFreqIsoHetero` / `3DsismoFreqIsoHetero` (makeOPTsemiSymbolic), `scheme` its
`CutCellScheme`; `ls` a CutLevelSet on the operator grid (spacing 1 = one cell); λ, μ, ρ, γ (sponge) solid
arrays EXTENDED over the whole grid. `fluid=false`: no fluid at all (φ > 0 is void: cut free surface).
"""
function cutUPParts(recipe, scheme, ls, dx; λ, μ, ρ, γ=nothing, γf=nothing, ρf, cf, ηf=0.0, fluid=true, maxSteps=4,
                    boundary::Symbol=:ghost, fit=FO.GhostFit(), rowMask=nothing)
    shape = size(ls.φ); D = length(shape); Np = prod(shape); z = zeros(shape)
    if boundary === :ghost && D == 3 && fluid
        @warn "cutUPParts: no 3-D scalar ghost map yet, fluid in 3-D uses the legacy aggregation" maxlog = 1
        boundary = :legacy
    end
    boundary === :ghost && return _cutUPPartsGhost(recipe, scheme, ls, dx; λ, μ, ρ, γ, γf, ρf, cf, ηf, fluid, fit, rowMask)
    boundary === :legacy || error("boundary = :ghost or :legacy")
    geom = FO.CutCellGeometry(ls; maxDegree=scheme.maxDegree)
    Ku, Ru = cutSide(recipe, scheme, geom, [z, λ ./ dx^2, μ ./ dx^2], :minus; name="cutUP_K")
    Mu, _ = cutSide(recipe, scheme, geom, [ρ, z, z], :minus; name="cutUP_M")
    Mg = γ === nothing ? spzeros(D * Np, D * Np) : cutSide(recipe, scheme, geom, [ρ .* γ, z, z], :minus; name="cutUP_G")[1]
    solidMask = FO.sideMask(ls; side=:minus)
    sRows = falses(Np)
    for I in CartesianIndices(shape)
        solidMask[I] && (sRows[LinearIndices(shape)[I]] = true)
    end
    for I in FO.cutNodes(geom; side=:minus)
        sRows[LinearIndices(shape)[I]] = true
    end
    aggU = FO.legacyCutCells().sliverAggregation(geom;   # legacy (20 Dec 2026), until the ghost path
    side=:minus, extension=:linear, reach=1, maxSteps=maxSteps)
    if fluid
        o = ones(shape); a = 1 / dx^2
        Kf, _ = cutSide(recipe, scheme, geom, [z, -a .* o, a .* o], :plus; name="cutUP_Kp")
        Mf, _ = cutSide(recipe, scheme, geom, [o, z, z], :plus; name="cutUP_Mp")
        Kp = Kf[1:Np, 1:Np]; Mp = Mf[1:Np, 1:Np]              # block layout: rows 1:Np are the u1 rows
        Mpg = γf === nothing ? spzeros(Np, Np) : cutSide(recipe, scheme, geom, [γf, z, z], :plus; name="cutUP_Gp")[1][1:Np, 1:Np]
        fluidMask = FO.sideMask(ls; side=:plus)
        fRows = falses(Np)
        for I in CartesianIndices(shape)
            fluidMask[I] && (fRows[LinearIndices(shape)[I]] = true)
        end
        for I in FO.cutNodes(geom; side=:plus)
            fRows[LinearIndices(shape)[I]] = true
        end
        aggP = FO.legacyCutCells().sliverAggregation(geom; side=:plus, extension=:linear, reach=1, maxSteps=maxSteps)
        B, _ = interfaceMatrix(ls)
    else
        Kp = spzeros(Np, Np); Mp = spzeros(Np, Np); Mpg = spzeros(Np, Np); fRows = falses(Np); aggP = Any[]; B = spzeros(D * Np, Np)
    end
    CutUPParts{D}(shape, dx, ρf, cf, ηf, Kp, Mp, Ku, Mu, Mg, Ru, Mpg, B, fRows, sRows, aggP, aggU, fluid,
                  spzeros((D + 1) * Np, (D + 1) * Np), Int[], :legacy, spzeros(Np, D * Np))
end

"foot point, unit normal (into the fluid, φ > 0) and signed distance of x (axes units) on Γ = {φ = 0}; nothing if lost"
function _levelSetFoot(ls, x)
    D = length(x); h = minimum(ls.spacing)
    val(y) = FO.levelSetValue(ls, SVector{D,Float64}(y))
    function grad(y)
        δ = 1e-4 * h
        SVector{D,Float64}(ntuple(d -> (val(y .+ δ .* ntuple(e -> e == d, D)) - val(y .- δ .* ntuple(e -> e == d, D))) / (2δ), D))
    end
    lo = ntuple(d -> ls.axes[d][1], D); hi = ntuple(d -> ls.axes[d][end], D)
    inside(y) = all(lo[d] + 1e-3h <= y[d] <= hi[d] - 1e-3h for d in 1:D)
    y = SVector{D,Float64}(x); inside(y) || return nothing
    φ0 = val(y)
    for _ in 1:8
        g = grad(y); ng = sum(abs2, g); ng < 1e-30 && return nothing
        φv = val(y); y = y - φv * g / ng
        inside(y) || return nothing
        abs(val(y)) < 1e-10 * h && break
    end
    g = grad(y); n = g / sqrt(sum(abs2, g))
    return (Tuple(y), Tuple(n), sign(φ0) * sqrt(sum(abs2, y - SVector{D,Float64}(x))))
end

"embedding of the own unknowns (ghost-map column order k + (c−1)Nown) into the full block layout node + (c−1)Np"
function _embed(ownIndex, Np, nc)
    No = length(ownIndex)
    sparse([ownIndex[k] + (c - 1) * Np for c in 1:nc for k in 1:No], [k + (c - 1) * No for c in 1:nc for k in 1:No],
           ones(nc * No), nc * Np, nc * No)
end

function _cutUPPartsGhost(recipe, scheme, ls, dx; λ, μ, ρ, γ, γf, ρf, cf, ηf, fluid, fit, rowMask)
    shape = size(ls.φ); D = length(shape); Np = prod(shape); z = zeros(shape); N = (D + 1) * Np
    # rowMask (per node, optional): rows that are real equations. The test-side reduction Eᵀ D R E sends the residual
    # of a ghost node to the own nodes that define it: rows of nodes the caller discards later (edge columns of a
    # Bloch-folded grid, whose twins are inside) must not be sent, or they pollute the interior rows.
    rm = rowMask === nothing ? ones(Np) : Float64.(vec(rowMask))
    geom = FO.CutCellGeometry(ls; maxDegree=scheme.maxDegree)
    ax = ls.axes
    foot = x -> _levelSetFoot(ls, x)
    # ---- solid: u with σ·n = 0 ghosts
    solidOwn = FO.sideMask(ls; side=:minus)
    CI = CartesianIndices(shape)
    function lame(xb)
        best = nothing; bd = Inf
        i0 = ntuple(d -> clamp(round(Int, (xb[d] - ax[d][1]) / ls.spacing[d]) + 1, 1, shape[d]), D)
        for o in CartesianIndices(ntuple(_ -> -2:2, D))
            I = CartesianIndex(i0) + o; checkbounds(Bool, solidOwn, I) && solidOwn[I] || continue
            dd = sum(abs2, ntuple(d -> ax[d][I[d]] - xb[d], D)); dd < bd && (bd = dd; best = I)
        end
        best === nothing ? (1.0, 1.0) : (λ[best], μ[best])
    end
    EE, ownS = FO.ghostMapElastic(Tuple(ax), solidOwn, foot, lame; fit=fit)
    Ss = _embed(ownS, Np, D)
    Dms = Diagonal(repeat(FO.supportRowMask(geom; side=:minus) .* rm, D))
    redU(X) = Ss * (EE' * (Dms * X) * EE) * Ss'
    Ku, Ru = cutSide(recipe, scheme, geom, [z, λ ./ dx^2, μ ./ dx^2], :minus; name="cutUP_K")
    Mu, _ = cutSide(recipe, scheme, geom, [ρ, z, z], :minus; name="cutUP_M")
    Mg = γ === nothing ? spzeros(D * Np, D * Np) : cutSide(recipe, scheme, geom, [ρ .* γ, z, z], :minus; name="cutUP_G")[1]
    RuR = Ss * (EE' * (Dms * Ru))
    sRows = falses(Np); sRows[ownS] .= true
    # ghost rows of u: x_r − (EE Ssᵀ x)_r
    Gi = Int[]; Gj = Int[]; Gv = Float64[]; ghostRows = Int[]
    ownSet = falses(D * Np); for c in 1:D; ownSet[ownS .+ (c - 1) * Np] .= true; end
    EEf = EE * Ss'                                            # full ← full (own columns only)
    EEt = sparse(EEf')
    for r in 1:D*Np
        ownSet[r] && continue
        cols = nzrange(EEt, r); isempty(cols) && continue
        R = Np + r; push!(ghostRows, R); push!(Gi, R); push!(Gj, R); push!(Gv, 1.0)
        for k in cols; push!(Gi, R); push!(Gj, Np + rowvals(EEt)[k]); push!(Gv, -nonzeros(EEt)[k]); end
    end
    if fluid
        fluidOwn = FO.sideMask(ls; side=:plus)
        EP, ownF = FO.ghostMapScalar(Tuple(ax), fluidOwn, foot; fit=fit)
        Sp = _embed(ownF, Np, 1)
        Dmf = Diagonal(FO.supportRowMask(geom; side=:plus) .* rm)
        redP(X) = Sp * (EP' * (Dmf * X) * EP) * Sp'
        o = ones(shape); a = 1 / dx^2
        Kf, _ = cutSide(recipe, scheme, geom, [z, -a .* o, a .* o], :plus; name="cutUP_Kp")
        Mf, _ = cutSide(recipe, scheme, geom, [o, z, z], :plus; name="cutUP_Mp")
        Kp = redP(Kf[1:Np, 1:Np]); Mp = redP(Mf[1:Np, 1:Np])
        Mpg = γf === nothing ? spzeros(Np, Np) : redP(cutSide(recipe, scheme, geom, [γf, z, z], :plus; name="cutUP_Gp")[1][1:Np, 1:Np])
        B0, _ = interfaceMatrix(ls)
        B = Ss * (EE' * (Diagonal(repeat(rm, D)) * B0) * EP) * Sp'      # solid rows ← p (test rows masked, trials kept)
        Bp = Sp * (EP' * (Diagonal(rm) * sparse(B0')) * EE) * Ss'      # fluid rows ← u (= Bᵀ when rowMask ≡ 1)
        fRows = falses(Np); fRows[ownF] .= true
        EPt = sparse((EP * Sp')')
        for r in 1:Np
            fRows[r] && continue
            cols = nzrange(EPt, r); isempty(cols) && continue
            push!(ghostRows, r); push!(Gi, r); push!(Gj, r); push!(Gv, 1.0)
            for k in cols; push!(Gi, r); push!(Gj, rowvals(EPt)[k]); push!(Gv, -nonzeros(EPt)[k]); end
        end
    else
        Kp = spzeros(Np, Np); Mp = spzeros(Np, Np); Mpg = spzeros(Np, Np); fRows = falses(Np); B = spzeros(D * Np, Np)
        Bp = spzeros(Np, D * Np)
    end
    G = sparse(Gi, Gj, Gv, N, N)
    CutUPParts{D}(shape, dx, ρf, cf, ηf, Kp, Mp, redU(Ku), redU(Mu), redU(Mg), RuR, Mpg, B, fRows, sRows, Any[], Any[],
                  fluid, G, sort!(ghostRows), :ghost, Bp)
end

"""
    cutUPOperator(P, ω; Au=nothing) -> (A, constrained)

(D+1)Np operator at ω: fluid rows (cut, /ρf, + ω²/dx B'u), solid rows (cut, + B p/dx), slivers aggregated
(row merged into the target, own row = extension constraint), identity rows where no equation.
`constrained`: rows that are constraints (their right-hand side must be 0). Boundary rows (free surface p = 0,
pinned bottom, Bloch fold) are the caller's.
"""
function cutUPOperator(P::CutUPParts{D}, ω; Au=nothing) where {D}
    # (:ghost: a caller's `Au` must be in the reduced full layout, i.e. built from P.Ku, P.Mu, P.Mg)
    Np = prod(P.shape); N = (D + 1) * Np; dx = P.dx; LI = LinearIndices(P.shape)
    Ap = (-(ω^2) .* P.Mp .+ (im * ω) .* P.Mpg) ./ (P.ρf * P.cf^2) .+ ((1 + im * P.ηf) / P.ρf) .* P.Kp
    Au === nothing && (Au = -(ω^2) .* P.Mu .+ (im * ω) .* P.Mg .+ P.Ku)
    Cpu = (ω^2 / dx) .* (P.boundary === :ghost ? P.Bp : sparse(transpose(P.B)))   # fluid rows ← u (Np × D Np)
    Cup = (1 / dx) .* P.B                                # solid rows ← p (D Np × Np)
    A = [Ap Cpu; Cup Au]
    keep = zeros(N)
    keep[1:Np] .= P.fluidRows
    for f in 1:D
        keep[f*Np+1:(f+1)*Np] .= P.solidRows
    end
    A = Diagonal(keep) * A
    # aggregation: row(target) += row(sliver), then the sliver row becomes the extension constraint
    Ia = Int[]; Ja = Int[]; Va = Float64[]; constrained = Int[]
    Ic = Int[]; Jc = Int[]; Vc = Float64[]
    for (agg, fields) in ((P.aggP, 1:1), (P.aggU, 2:D+1))
        for a in agg
            ln = LI[a.node]; lt = LI[a.target]
            for f in fields
                r = ln + (f - 1) * Np
                a.aggregate && (push!(Ia, lt + (f - 1) * Np); push!(Ja, r); push!(Va, 1.0))
                push!(constrained, r)
                push!(Ic, r); push!(Jc, r); push!(Vc, 1.0)
                for (node, w) in a.extension
                    push!(Ic, r); push!(Jc, LI[node] + (f - 1) * Np); push!(Vc, -w)
                end
            end
        end
    end
    P.boundary === :ghost && append!(constrained, P.ghostRows)   # ghost rows: extension constraints (G, added below)
    Pm = sparse(1:N, 1:N, ones(N), N, N) + sparse(Ia, Ja, Va, N, N)
    A = Pm * A
    k2 = ones(N); k2[constrained] .= 0
    A = Diagonal(k2) * A + sparse(Ic, Jc, ComplexF64.(Vc), N, N)
    P.boundary === :ghost && (A = A + P.G)
    # identity rows: unknowns with no equation and no constraint
    hasRow = keep .!= 0; hasRow[constrained] .= true
    idr = findall(!, hasRow)
    A = A + sparse(idr, idr, ones(ComplexF64, length(idr)), N, N)
    dropzeros!(A), sort!(unique(constrained))
end

end # module
