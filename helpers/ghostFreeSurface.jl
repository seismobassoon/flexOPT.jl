# helpers/ghostFreeSurface.jl -- Claude-authored, December 2026 (src/ is not modified)
#
# One call that gives a notebook the current free surface of flexOPT (N. Fuji, 20-21 Dec 2026):
# cut-cell rows + σ·n = 0 ghosts with the exact normal, test side transposed
# (src/cutCells/ghostBoundaries.jl), for a volume recipe in 2-D or 3-D. It replaces, in the notebooks,
#   * the traction rows of "elasticTractionFree2D" (added to, or replacing, the volume rows),
#   * the surface recipes `clipped_available` / `shifted_full`,
#   * the mirrors (:neumann, :dietrich, :zero_traction_flux),
#   * the stair-step material masks.
#
# The result has the layout of `prepareLinearSystem`, on the full grid, so that
# `propagateLinearSystem(...; scheme=:direct)` and everything after it work unchanged:
#   solid nodes          reduced equation  Eᵀ D (A uⁿ⁺¹ + L₂ uⁿ + L₁ uⁿ⁻¹ - R f) = 0
#   ghost nodes          u - E u_solid = 0   (kept as unknowns: the history holds the ghost values)
#   other void nodes     u = 0
# Use an implicit march. The explicit march needs the SPAI predictor (see src/cutCells/README.md).
#
# Needs flexOPT loaded (`using .flexOPT` or `using flexOPT`).

using LinearAlgebra, SparseArrays

"""
    surfaceHeight(x, h) -> function

Smooth height z = h(x) through the samples (cubic Hermite, centred slopes), constant outside. Its slope
is continuous, so the normal is defined everywhere. `x` uniformly spaced.
`surfaceHeight(x, y, h)`: z = h(x, y), tensor product of the same interpolation.
"""
function surfaceHeight(x::AbstractVector, h::AbstractVector)
    length(x) == length(h) || throw(DimensionMismatch("x and h differ in length"))
    x0, dx, H = Float64(first(x)), Float64(x[2] - x[1]), Float64.(h)
    s -> (w = _hermiteWeights((s - x0) / dx + 1, length(H)); sum(c * H[i] for (i, c) in w))
end
function surfaceHeight(x::AbstractVector, y::AbstractVector, h::AbstractMatrix)
    size(h) == (length(x), length(y)) || throw(DimensionMismatch("h must be (length(x), length(y))"))
    x0, dx, y0, dy, H = Float64(first(x)), Float64(x[2] - x[1]), Float64(first(y)), Float64(y[2] - y[1]), Float64.(h)
    (s, t) -> (wx = _hermiteWeights((s - x0) / dx + 1, length(x)); wy = _hermiteWeights((t - y0) / dy + 1, length(y));
        sum(a * b * H[i, j] for (i, a) in wx, (j, b) in wy))
end
function _hermiteWeights(t, n)
    t <= 1 && return ((1, 1.0), (1, 0.0), (1, 0.0), (1, 0.0))
    t >= n && return ((n, 1.0), (n, 0.0), (n, 0.0), (n, 0.0))
    i = min(floor(Int, t), n - 1); r = t - i
    s0, s1 = r * (1 - r)^2, r^2 * (r - 1)                       # weights of the slopes at i and i + 1
    i > 1 || (s0 = 0.0); i + 1 < n || (s1 = 0.0)
    ((max(i - 1, 1), -s0 / 2), (i, (1 + 2r) * (1 - r)^2 - s1 / 2), (i + 1, r^2 * (3 - 2r) + s0 / 2), (min(i + 2, n), s1 / 2))
end

"""
    spongeDamping(width, courant; reflection=1e-3) -> damping of `CerjanBoundarySpec`

Damping of a velocity sponge of `width` cells, for waves that travel `courant` = c dt / h cells per step. The sponge
multiplies the velocity by exp(-damping * dist^2) at every step, so its strength per second grows as 1 / dt: with a
fixed damping, a small time step turns it into a wall. Here a wave that crosses it and comes back keeps
`reflection` of its amplitude. Take c = Vs, and a width of at least one or two wavelengths
(measured in dev/notebooksBoundaries/spongeReflection.jl).
"""
spongeDamping(width, courant; reflection=1e-3) = 3 * courant * log(1 / reflection) / width^3

include(joinpath(@__DIR__, "cutRowsVariable.jl"))

"Foot point on {φ = 0}, unit outward normal, signed distance: Newton on φ, then sliding along Γ."
function _ghostFootPoint(φ, p::NTuple{N,Real}, h; iterations=30) where {N}
    e = 1e-3h
    unit(j) = ntuple(i -> i == j ? e : 0.0, N)
    grad(q) = ntuple(j -> (φ((q .+ unit(j))...) - φ((q .- unit(j))...)) / 2e, N)
    q = Float64.(p)
    for _ in 1:iterations
        g = grad(q); v = φ(q...)
        q = q .- v .* g ./ sum(abs2, g)
        g = grad(q); n = g ./ sqrt(sum(abs2, g))
        s = (p .- q) .- sum((p .- q) .* n) .* n
        abs(v) + sqrt(sum(abs2, s)) < 1e-9h && break
        q = q .+ 0.7 .* s
    end
    g = grad(q); q = q .- φ(q...) .* g ./ sum(abs2, g)
    g = grad(q); n = g ./ sqrt(sum(abs2, g))
    q, n, sum((p .- q) .* n)
end

"Copy of `models` where every void node takes the value of the nearest solid node (breadth-first)."
function extendIntoVoid(models, solid::AbstractArray{Bool,N}) where {N}
    all(solid) && return [Float64.(m) for m in models]
    source = zeros(Int, size(solid)); LI = LinearIndices(solid)
    front = findall(solid); for I in front; source[I] = LI[I]; end
    steps = [CartesianIndex(ntuple(i -> i == d ? s : 0, N)) for d in N:-1:1 for s in (1, -1)]
    while !isempty(front)
        next = CartesianIndex{N}[]
        for I in front, o in steps
            J = I + o
            checkbounds(Bool, solid, J) && source[J] == 0 && (source[J] = source[I]; push!(next, J))
        end
        front = next
    end
    [Float64.(m)[source] for m in models]
end

"""
    ghostFreeSurface(recipe, parameters, models, φ, axes; cerjan=nothing, strong=false, ...) -> prepared

Operator of `recipe` with the free surface {φ = 0}: `φ(x, z)` (3-D: `φ(x, y, z)`) <= 0 in the solid,
in the unit of the axes and close to a distance; vertical axis last.

* `parameters`: the Dict given to `makeOPTsemiSymbolic` for `recipe`.
* `models`: material arrays on the physical grid, scaled as for the volume operator (elastic
  `[ρ, λ, μ]`, acoustic `[v]`). Values in the void are ignored: they are extended from the solid.
* `axes`: node coordinates of the physical grid, one spacing for all axes; z may point up or down.
* `cerjan`: `CerjanBoundarySpec` or `nothing`; surface and materials continue into the padding.
* `spacing`: the Δ of the recipe (grid units).
* `strong=true`: collocation recipe (conventional FD, orderB = -1). There is no test function to cut,
  so the volume rows of the solid nodes are kept and only their stencils read the ghosts.
* `snap`: a node closer than `snap` cells to the surface is put on it (N. Fuji, 21 Dec 2026).

Void needed above the highest solid node: one row more than the half-width of the stencil (OPT3: 2, OPT5: 3),
because the cut test functions of the first void row are centred there. With one row less the result is wrong, not rough.
Extra fields of the result: `solid`, `ghostNodes`, `cutNodes`, `selfCheck`, `extension` (E), `level`.
"""
function ghostFreeSurface(recipe, parameters, models, φ, axes::NTuple{N,AbstractVector}; cerjan=nothing,
        spacing=ntuple(_ -> 1.0, N + 1), strong::Bool=false, snap=1e-3, name="ghost_free_surface",
        fit=flexOPT.GhostFit(), selfCheckTolerance=2e-5) where {N}
    h = Float64(axes[1][2] - axes[1][1])
    all(a -> isapprox(h, a[2] - a[1]; rtol=1e-6), axes) || throw(ArgumentError("the axes must share one spacing"))
    physical = map(length, axes)
    size(first(models)) == physical || throw(DimensionMismatch("models and axes differ"))
    lower = cerjan === nothing ? ntuple(_ -> 0, N) : cerjan.lower
    upper = cerjan === nothing ? ntuple(_ -> 0, N) : cerjan.upper

    # level set on the whole grid (physical box + Cerjan padding)
    whole = ntuple(d -> [first(axes[d]) + (i - 1 - lower[d]) * h for i in 1:(physical[d] + lower[d] + upper[d])], N)
    level = flexOPT.levelSetFromFunction(p -> (v = φ(p...); abs(v) < snap * h ? 0.0 : v), whole)
    scheme = strong ? nothing : flexOPT.CutCellScheme(parameters)
    cuts = flexOPT.CutCellGeometry(level; maxDegree=strong ? 1 : scheme.maxDegree)
    solid = flexOPT.sideMask(cuts.levelSet)
    any(solid) && !all(solid) || throw(ArgumentError("φ must change sign inside the grid"))
    halfWidth = strong ? 1 : maximum(scheme.pointsShape[1:N]) ÷ 2
    layers = [any(selectdim(solid, N, k)) for k in 1:size(solid, N)]            # rows that hold some solid
    first(layers) && last(layers) &&
        @warn "the surface leaves the grid through its top: fine for a tilted plane, not for a relief"
    room = min(first(layers) ? typemax(Int) : findfirst(layers) - 1,
        last(layers) ? typemax(Int) : length(layers) - findlast(layers))
    needed = strong ? halfWidth : halfWidth + 1                                  # dev/notebooksBoundaries/voidRows.jl
    room >= needed || throw(ArgumentError("$room rows of void outside the surface, $needed needed: extend the grid"))

    # materials: extended over the void on the physical grid, constant into the padding
    inside = ntuple(d -> lower[d]+1:lower[d]+physical[d], N)
    extended = extendIntoVoid(models, solid[inside...])
    pad = ntuple(d -> [clamp(i - lower[d], 1, physical[d]) for i in eachindex(whole[d])], N)
    materials = [m[pad...] for m in extended]

    # volume operator, without any surface treatment
    timeMarching = recipe["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
    family = (models=extended, Δ=spacing, modelName=name,
        modelPoints=flexOPT.getModelPoints(extended[1], parameters["pointsInTime"], timeMarching))
    boundary = cerjan === nothing ? nothing : flexOPT.BoundaryConditionSet(free_surface=nothing, cerjan=cerjan,
        material_mask=nothing, free_surface_mode=:pinned_void)
    volume = flexOPT.prepareLinearSystem(flexOPT.numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe,
        "modelFam" => family, "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing,
        "boundaryConditions" => boundary, "representation" => "matrixfree"))["numOperators"])
    Tuple(volume.spaceShape) == size(solid) ||
        throw(DimensionMismatch("operator grid $(volume.spaceShape), level set $(size(solid))"))
    volume.timePointsUsedForOneStep == 3 || throw(ArgumentError("three time levels expected"))
    NF, Np = volume.NField, volume.NpointsSpace; n = NF * Np

    # rows of the nodes whose test function is cut by the surface
    cutList = CartesianIndex{N}[]; selfCheck = 0.0; system = volume
    if strong
        rowMask = Float64.(vec(solid))
    else
        cutList = flexOPT.cutNodes(cuts)
        # self-check at the deepest node, away from the edges of the grid
        interior = CartesianIndices(map(n -> min(4, n):max(n - 3, 1), size(solid)))
        probe = interior[argmin(view(level.φ, interior))]
        selfCheck = maximum(values(flexOPT.cutCellSelfCheck(scheme, volume, materials, probe)))
        selfCheck < selfCheckTolerance || error("cut rows of an uncut node differ from the volume rows: $selfCheck")
        system = flexOPT.installRows(volume, variableCutCellRows(scheme, cuts, cutList, materials, volume))
        rowMask = flexOPT.supportRowMask(cuts; side=:minus)
    end

    # ghosts: σ·n = 0 (elastic) or ∂u/∂n = 0 (scalar) at the foot point, with the exact normal
    foot(p) = abs(φ(p...)) > 3 * (fit.band + 1) * h ? nothing : _ghostFootPoint(φ, Tuple(p), h)
    nearest(xb) = CartesianIndex(ntuple(d -> clamp(round(Int, (xb[d] - whole[d][1]) / h) + 1, 1, length(whole[d])), N))
    E, own = NF == 1 ? flexOPT.ghostMapScalar(whole, solid, foot; fit) :
        flexOPT.ghostMapElastic(whole, solid, foot, xb -> (I = nearest(xb); (materials[2][I], materials[3][I])); fit)

    # reduced equations on the solid nodes, u_ghost = E u_solid, u = 0 further out
    columns = [p + (f - 1) * Np for f in 1:NF for p in own]                        # full column of each solid unknown
    residual(c) = (mod1(c, Np) - 1) * NF + (c - 1) ÷ Np + 1                        # row of (node, field)
    select = sparse(1:length(columns), columns, 1.0, length(columns), n)
    place = sparse(residual.(columns), 1:length(columns), 1.0, n, length(columns))
    order = sparse([p + (f - 1) * Np for p in 1:Np for f in 1:NF], [(p - 1) * NF + f for p in 1:Np for f in 1:NF], 1.0)
    test = place * ((strong ? select : sparse(E')) * (Diagonal(repeat(rowMask, NF)) * order))
    fill = E * select                                                               # ghosts from the solid values
    isOwn = falses(n); isOwn[columns] .= true
    void = findall(!, isOwn)
    pick = sparse(residual.(void), void, 1.0, n, n)
    pickFill = sparse(residual.(void), void, 1.0, n, n) * fill
    A = test * system.A_unknown * fill + pick - pickFill
    L = hcat(test * system.L_known[:, 1:n] * fill, test * system.L_known[:, n+1:2n] * fill)
    R = test * system.R_force
    foreach(dropzeros!, (A, L, R))
    ghosts = CartesianIndices(solid)[sort!(unique(mod1.(filter(i -> !isOwn[i], findnz(E)[1]), Np)))]
    return flexOPT._prepared_with_matrices(system, A, L, R; solid=solid, ghostNodes=ghosts, cutNodes=cutList,
        selfCheck=selfCheck, extension=E, level=level.φ, axes=whole)
end
