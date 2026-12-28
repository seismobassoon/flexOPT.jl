# src/cutCells/cutCellOperators.jl -- stage 2: OPT rows of cut nodes
#
# For a node whose test-function support is cut by the interface, the OPT
# row is the same weak-form integral as in the volume recipe, taken over the
# material part of the support only. Everything except the integration
# domain is the volume recipe's own:
#
#   * the Taylor inversions Cˡη, Cˡηᶜ (same `taylorCoefInv` cache),
#   * the α tables (bigαFinder) and the natural-weak-form groups,
#   * the 1-D integrands W·Yμ·Yμᶜ·Kμ·Kμᶜ of every coordinate (same
#     `WYYKKIntegralSymbolic` cache; the antiderivatives are differentiated
#     back and expanded, cell by cell, in s = 2y - 1).
#
# What changes is the final product over coordinates (`windowContraction!`
# multiplies 1-D integrals): here the spatial part is
#
#     Σ_cells Σ_a  mS_cell[a] · Π_d c_d,cell(a_d)
#
# with mS the cut-cell moments of CutCellGeometry in the s-basis. Time keeps
# its ordinary 1-D integral. Material values are evaluated numerically, so
# no symbolic recipe is built per node.
#
# Copies of the logic of `_constructAmatrix_single` (makeOPTrecette.jl) and
# of the row/column layout of `numericalOperatorConstruction`
# (makeCostFunctions.jl) and `_split_operator_columns` (linearSolution.jl);
# none of those files is modified. `cutCellSelfCheck` guards against the two
# drifting apart: a node with an uncut support must reproduce the volume row.

using Symbolics

"""
    CutCellBlock

One l.h.s. weak-form group (or the r.h.s.) of an OPT recipe, in numerical form.
"""
struct CutCellBlock
    alphaNodes::Vector{Any}                 # α.node, in the order of the α tables
    alphaExpr::Vector{Int}
    alphaField::Vector{Int}
    vars::Vector{Any}                       # material variables of the block
    table::Array{Int32,3}                   # (2 + 2nCoord, nLoop, nα), as tableForLoop
    tableμ::Matrix{Int32}                   # (nCoord, Pμ)
    tableμᶜ::Matrix{Int32}                  # (nCoord, Pμᶜ)
    C::Array{Float64,3}                     # (P, L, Pμ)
    Cc::Array{Float64,3}                    # (P, L, Pμᶜ)
    spacePieces::Vector{Array{Float64,6}}   # per space axis: (l_n+1, lᶜ_nᶜ+1, Pμ, Pμᶜ, cell, power+1), × Δ
    cellOffsets::Vector{Vector{Int}}        # per space axis: lower node of each cell relative to ν
    timeIntegral::Array{Float64,4}          # (l_n+1, lᶜ_nᶜ+1, Pμ, Pμᶜ); empty for a static recipe
    NExpr::Int
    NField::Int
    timeMarching::Bool                      # false: static / frequency recipe (no time coordinate)
end

"""
    CutCellScheme(params)

Numerical ingredients of the OPT recipe `params` (the same Dict given to
`makeOPTsemiSymbolic`; weak form, one ν geometry, no hierarchical test
functions, no clipped bounds) for cut-cell rows.
"""
struct CutCellScheme
    params::Dict
    lhs::Vector{CutCellBlock}
    rhs::CutCellBlock
    pointsShape::NTuple                     # space-time stencil shape
    pointsIndices::Array                    # SVector of each stencil point (space..., time)
    ν::Vector{Int}                          # stencil centre (space..., time)
    nSpace::Int
    maxDegree::Int                          # s-degree needed per axis
    timeMarching::Bool                      # false: static / frequency recipe (pointsInTime = 1, one level)
end

function CutCellScheme(params::Dict)
    @unpack famousEquationType, Δ, orderBtime, orderBspace, pointsInSpace, pointsInTime,
        supplementaryOrder, fieldItpl, materItpl = params
    for (key, default) in (("trialFunctionRefPoints", nothing), ("testIntegrationBounds", nothing),
                           ("hierarchicalTestFunctions", false), ("evenOrderHalfShiftMode", :none),
                           ("nuGeometryMode", :middle))
        value = _opt_paramget(params, Symbol(key), default)
        (isnothing(default) ? isnothing(value) : Symbol(string(value)) == Symbol(string(default))) ||
            throw(ArgumentError("cut-cell rows need the plain volume recipe: $key = $value is not supported"))
    end
    nuCentre = _opt_paramget(params, :nuCentre, nothing)
    exactTaylorTotalDegree = _opt_paramget(params, :exactTaylorTotalDegree, nothing)
    taylorInverseMode = Symbol(_opt_paramget(params, :taylorInverseMode,
        _opt_paramget(params, :taylor_inverse_mode, :hierarchical_constrained)))
    variationalForm = _normalise_variational_form(_opt_paramget(params, :variationalForm, DEFAULT_FORM[]))
    variationalForm === :natural_weak ||
        throw(ArgumentError("cut-cell rows are defined for the weak form only"))
    Δnum = SVector(Δ)
    trial = (orderBtime=orderBtime, orderBspace=orderBspace, pointsInSpace=pointsInSpace,
        pointsInTime=pointsInTime, nuGeometryMode=:middle, nuCentre=nuCentre,
        exactTaylorTotalDegree=exactTaylorTotalDegree)
    TOμ = TaylorOptions(fieldItpl, supplementaryOrder)
    TOμᶜ = TaylorOptions(materItpl, supplementaryOrder)
    eqL, eqR = famousEquations(famousEquationType)
    groups = weakTermGroups(naturalWeakForm(eqL))
    lhs = CutCellBlock[]
    geometryRef = nothing
    for orders in sort!(collect(keys(groups)); by=identity)
        eq = merge(eqL, (exprs=Tuple(groups[orders]),))
        block, geometryHere = _cutCellBlock(eq, trial, TOμ, TOμᶜ, Δnum, taylorInverseMode, collect(orders))
        isnothing(geometryRef) && (geometryRef = geometryHere)
        geometryHere.pointsShape == geometryRef.pointsShape || error("weak-form groups use different stencils")
        push!(lhs, block)
    end
    rhs, geometryR = _cutCellBlock(eqR, trial, TOμ, TOμᶜ, Δnum, taylorInverseMode,
        zeros(Int, length(eqR.coordinates)))
    geometryR.pointsShape == geometryRef.pointsShape || error("l.h.s. and r.h.s. stencils differ")
    timeMarching = geometryRef.timeMarching
    nSpace = length(eqL.coordinates) - (timeMarching ? 1 : 0)
    maxDegree = maximum(size(p, 6) - 1 for b in vcat(lhs, rhs) for p in b.spacePieces)
    CutCellScheme(params, lhs, rhs, geometryRef.pointsShape, geometryRef.pointsIndices,
        geometryRef.ν, nSpace, maxDegree, timeMarching)
end

function _cutCellBlock(eq, trial, TOμ, TOμᶜ, Δnum, taylor_inverse_mode, testDerivativeOrders)
    numbers = numbersOfTheExpression(eq, trial, TOμ, TOμᶜ)
    # Dec 2026 (Nobu's OK, option A): static / frequency recipes too -- no time coordinate, every stencil point
    # on the one (unknown) level, time factor 1. Time-marching recipes are treated exactly as before.
    timeMarching = numbers.timeMarching
    _, ordersμ0, configsTaylorμ, ordersμᶜ0, configsTaylorμᶜ = investigateDependencies(eq, numbers, trial, TOμ, TOμᶜ)
    bigα, _, _ = bigαFinder(eq, numbers, ordersμ0)
    level = maximum(ordersμ0.orderBspline)
    ordersμ = _orders_at_test_level(ordersμ0, level)
    ordersμᶜ = _orders_at_test_level(ordersμᶜ0, level)
    configsTaylorμ.numberGeometries == 1 || throw(ArgumentError("one ν geometry expected"))

    # -- as _constructAmatrix_single (makeOPTrecette.jl), iConfigGeometry = 1
    @unpack nCoordinates, NtypeofExpr, NtypeofFields = numbers
    vars = eq.vars isa Tuple ? collect(eq.vars) : [eq.vars]
    multiOrdersIndices = configsTaylorμ.multiOrdersIndices
    exactTaylorTotalDegree = configsTaylorμ.exactTaylorTotalDegree
    pointsIndices = configsTaylorμ.availablePointsConfigurations[1]
    middleLinearν = configsTaylorμ.centrePointConfigurations[1]
    μPoints = configsTaylorμ.availableμPoints[1]
    μᶜPoints = configsTaylorμᶜ.availableμPoints[1]
    μaxes = configsTaylorμ.availableμaxes[1]
    μᶜaxes = configsTaylorμᶜ.availableμaxes[1]
    pointν = pointsIndices[middleLinearν]
    orderBspline = ordersμ.orderBspline
    YorderBsplineμ = ordersμ.YorderBspline
    YorderBsplineμᶜ = ordersμᶜ.YorderBspline
    L_MINUS_N = multiOrdersIndices
    L_MINUS_N = L_MINUS_N .- L_MINUS_N[1]

    timeIntegral = Array{Float64,4}(undef, 0, 0, 0, 0)
    spacePieces = Array{Float64,6}[]
    cellOffsets = Vector{Int}[]
    for iCoord in 1:nCoordinates
        maxNodes = pointsIndices[end][iCoord]
        ν = pointν[iCoord]
        lᶜ_nᶜ_max = L_MINUS_N[end][iCoord]
        l_n_max = L_MINUS_N[end][iCoord]
        νRefPoints = collect(1:maxNodes)
        params1D = (orderBspline1D=orderBspline[iCoord], YorderBspline1Dμᶜ=YorderBsplineμᶜ[iCoord],
            YorderBspline1Dμ=YorderBsplineμ[iCoord], μᶜs=μᶜaxes[iCoord], μs=μaxes[iCoord],
            maxNode=pointsIndices[end][iCoord], ν=ν, νRefPoints=νRefPoints, WνOffset=0.0,
            WDerivativeOrder=testDerivativeOrders[iCoord], integrationBounds=nothing,
            lᶜ_nᶜ_max=lᶜ_nᶜ_max, l_n_max=l_n_max, Δ=Δnum[iCoord], ImakeReport=true)
        if timeMarching && iCoord == nCoordinates
            timeIntegral = WYYKKIntegralNumerical(params1D)[:, :, :, :, 1]
        else
            pieces, offsets = _cutCellPieces1D(params1D)
            push!(spacePieces, pieces)
            push!(cellOffsets, offsets)
        end
    end

    coefInversionDict = Dict{String,Any}(@strdict multiOrdersIndices pointsIndices μpointsIndices=μPoints Δ=Δnum)
    coefInversionDict["pinv_version"] = "$(taylor_inverse_mode)_hierarchical_v1"
    coefInversionDict["taylor_inverse_mode"] = taylor_inverse_mode
    coefInversionDict["exact_taylor_total_degree"] = exactTaylorTotalDegree
    C = myProduceOrLoad(TaylorCoefInversion, coefInversionDict, "taylorCoefInv")["CˡηGlobal"]
    coefInversionDict = Dict{String,Any}(@strdict multiOrdersIndices pointsIndices μpointsIndices=μᶜPoints Δ=Δnum)
    coefInversionDict["pinv_version"] = "$(taylor_inverse_mode)_hierarchical_v1"
    coefInversionDict["taylor_inverse_mode"] = taylor_inverse_mode
    coefInversionDict["exact_taylor_total_degree"] = exactTaylorTotalDegree
    Cc = myProduceOrLoad(TaylorCoefInversion, coefInversionDict, "taylorCoefInv")["CˡηGlobal"]

    nLs = length(multiOrdersIndices)
    nTotalSmallα = sum(length(bigα[iExpr, iField]) for iField in 1:NtypeofFields, iExpr in 1:NtypeofExpr)
    LI_L_MINUS_N_plus_1 = LinearIndices(L_MINUS_N .+ vec2car(ones(Int, nCoordinates)))
    tableForLoop = zeros(Int32, 2 + nCoordinates * 2, nLs * nLs, nTotalSmallα)
    alphaNodes, alphaExpr, alphaField = Any[], Int[], Int[]
    indexLinearα = 1
    for iExpr in 1:NtypeofExpr, iField in 1:NtypeofFields
        for eachα in bigα[iExpr, iField]
            nᶜ = eachα.nᶜ - vec2car(ones(Int, nCoordinates))
            n = eachα.n - vec2car(ones(Int, nCoordinates))
            Lᶜ_avail = (nᶜ .+ L_MINUS_N) ∩ L_MINUS_N
            L_avail = (n .+ L_MINUS_N) ∩ L_MINUS_N
            iL = 1
            for l in L_avail, lᶜ in Lᶜ_avail
                tableForLoop[1, iL, indexLinearα] = LI_L_MINUS_N_plus_1[lᶜ+vec2car(ones(Int, nCoordinates))]
                tableForLoop[2, iL, indexLinearα] = LI_L_MINUS_N_plus_1[l+vec2car(ones(Int, nCoordinates))]
                tmplᶜ_nᶜ = lᶜ - nᶜ + vec2car(ones(Int, nCoordinates))
                tmpl_n = l - n + vec2car(ones(Int, nCoordinates))
                for iCoord in 1:nCoordinates
                    tableForLoop[2+iCoord, iL, indexLinearα] = tmplᶜ_nᶜ[iCoord]
                    tableForLoop[2+iCoord+nCoordinates, iL, indexLinearα] = tmpl_n[iCoord]
                end
                iL += 1
            end
            push!(alphaNodes, eachα.node)
            push!(alphaExpr, iExpr)
            push!(alphaField, iField)
            indexLinearα += 1
        end
    end
    tableμ = Array{Int32,2}(undef, nCoordinates, length(μPoints))
    for iμ in CartesianIndices(μPoints), iCoord in 1:nCoordinates
        tableμ[iCoord, LinearIndices(μPoints)[iμ]] = iμ[iCoord]
    end
    tableμᶜ = Array{Int32,2}(undef, nCoordinates, length(μᶜPoints))
    for iμᶜ in CartesianIndices(μᶜPoints), iCoord in 1:nCoordinates
        tableμᶜ[iCoord, LinearIndices(μᶜPoints)[iμᶜ]] = iμᶜ[iCoord]
    end

    block = CutCellBlock(alphaNodes, alphaExpr, alphaField, vars, tableForLoop, tableμ, tableμᶜ,
        Float64.(C), Float64.(Cc), spacePieces, cellOffsets, timeIntegral, NtypeofExpr, NtypeofFields, timeMarching)
    geometry = (pointsShape=size(pointsIndices), pointsIndices=pointsIndices,
        ν=collect(Int.(pointν)), timeMarching=timeMarching)
    return block, geometry
end

"""
    _cutCellPieces1D(params1D) -> (pieces, cellOffsets)

The 1-D integrands of one space coordinate, cell by cell, as coefficients in
s = 2y - 1 (y ∈ [0,1] the cell coordinate), multiplied by Δ (dx = Δ dy).
Same `WYYKKIntegralSymbolic` cache key as `WYYKKIntegralNumerical`.
"""
function _cutCellPieces1D(params)
    @unpack orderBspline1D, YorderBspline1Dμᶜ, YorderBspline1Dμ, μᶜs, μs, maxNode, ν,
        lᶜ_nᶜ_max, l_n_max, Δ = params
    WDerivativeOrder = Int(params.WDerivativeOrder)
    νRefPoints = params.νRefPoints
    WνOffset = params.WνOffset
    ImakeReport = params.ImakeReport
    paramsForSymbolic = @strdict orderBspline1D YorderBspline1Dμᶜ YorderBspline1Dμ μᶜs μs maxNode ν νRefPoints WνOffset WDerivativeOrder lᶜ_nᶜ_max l_n_max ImakeReport
    paramsForSymbolic["symbolic_endpoint_version"] = "segmentwise_definite_integrals_v8_overlap_partition"
    output = myProduceOrLoad(WYYKKIntegralPureSymbolic, paramsForSymbolic, "WYYKKIntegralSymbolic")
    W = output["WYYKK_integral"]
    x, Δx = W.variables[1], W.variables[2]
    nodes = [Float64(Symbolics.value(n)) for n in W.nodes]

    # cells [k, k+1] (stencil coordinates) and the segment lying in each
    segmentCell = Int[]
    for ι in 1:length(nodes)-1
        a, b = nodes[ι], nodes[ι+1]
        b - a > 1e-12 || (push!(segmentCell, typemin(Int)); continue)
        k = floor(Int, a + 1e-9)
        (isapprox(a, k; atol=1e-9) && isapprox(b, k + 1; atol=1e-9)) || throw(ArgumentError(
            "segment [$a, $b] is not a whole grid cell: sub-cell breakpoints are not supported yet"))
        push!(segmentCell, k)
    end
    cells = sort!(unique(filter(!=(typemin(Int)), segmentCell)))

    degree = max(orderBspline1D, 0) + max(YorderBspline1Dμ, 0) + max(YorderBspline1Dμᶜ, 0) +
             l_n_max + lᶜ_nᶜ_max
    sFit = [cos((2j - 1) * π / (2 * (degree + 1))) for j in 1:degree+1]   # Chebyshev nodes in s
    V = [s^p for s in sFit, p in 0:degree]
    sCheck = (-0.83, 0.11, 0.67)
    nμ, nμᶜ = length(μs), length(μᶜs)
    pieces = zeros(Float64, l_n_max + 1, lᶜ_nᶜ_max + 1, nμ, nμᶜ, length(cells), degree + 1)
    for (ι, k) in enumerate(segmentCell)
        k == typemin(Int) && continue
        iCell = searchsortedfirst(cells, k)
        xOf(s) = Δ * (k + (s + 1) / 2)
        for iμᶜ in 1:nμᶜ, iμ in 1:nμ, lc in 0:lᶜ_nᶜ_max, l in 0:l_n_max
            antiderivative = W.data[ι, 1, l+1, lc+1, iμ, iμᶜ, 1]
            integrand = Symbolics.derivative(antiderivative, x)
            f(s) = Float64(Symbolics.value(Symbolics.substitute(integrand, Dict(x => xOf(s), Δx => Δ))))
            values = [f(s) for s in sFit]
            c = V \ values
            scale = max(maximum(abs, values), 1.0)
            for s in sCheck
                abs(sum(c[p+1] * s^p for p in 0:degree) - f(s)) <= 1e-9 * scale ||
                    error("1-D integrand is not a polynomial of degree <= $degree on cell $k")
            end
            pieces[l+1, lc+1, iμ, iμᶜ, iCell, :] .= Δ .* c
        end
    end
    return pieces, cells .- ν
end

"Monomial moments (y ∈ [0,1]) → moments of s = 2y - 1, along every axis."
function _sMoments(m::AbstractArray{Float64,N}) where {N}
    p = size(m, 1) - 1
    T = [b <= a ? binomial(a, b) * 2.0^b * (-1.0)^(a - b) : 0.0 for a in 0:p, b in 0:p]
    out = copy(m)
    for d in 1:N
        out = mapslices(v -> T * v, out; dims=d)
    end
    out
end

"""
    cutCellRows(scheme, geom, nodes, models, prepared; side=:minus, model2whole=identity)

Rows of the cut nodes `nodes` (level-set grid indices) in the layout of
`prepared` (`A_unknown`, `L_known`, `R_force`), as
`Dict(row => [(column, value), ...])` for each of the three matrices.

`models` are the material arrays in the order of the equation's material
variables (e.g. `[ρ, λ, μ]`, scaled like the volume operator), defined on
the level-set grid and EXTENDED across the interface (the Taylor expansion
of a cut node still reads its whole stencil; the integral itself only covers
the material part).
"""
function cutCellRows(scheme::CutCellScheme, geom::CutCellGeometry{N}, nodes, models, prepared;
                     side::Symbol=:minus, model2whole=identity) where {N}
    N == scheme.nSpace || throw(DimensionMismatch("geometry is $N-D, scheme is $(scheme.nSpace)-D"))
    geom.maxDegree >= scheme.maxDegree || throw(ArgumentError(
        "build CutCellGeometry with maxDegree >= $(scheme.maxDegree) for this scheme"))
    own = side === :minus ? Int8(1) : Int8(0)
    p = scheme.maxDegree
    trim(m) = m[ntuple(_ -> 1:p+1, N)...]
    fullS = _sMoments(fullCellMoments(N, p))
    zeroS = zeros(Float64, ntuple(_ -> p + 1, N))
    cache = Dict{CartesianIndex{N},Array{Float64,N}}()
    cacheLock = ReentrantLock()                  # the rows of the nodes are computed on threads
    function lookup(c::CartesianIndex{N})
        lock(cacheLock) do
            get!(cache, c) do
                checkbounds(Bool, geom.state, c) || return fullS          # outside the grid: as the volume
                st = geom.state[c]
                st == 2 && return _sMoments(trim(side === :minus ? geom.moments[c] :
                    fullCellMoments(N, geom.maxDegree) .- geom.moments[c]))
                st == own ? fullS : zeroS
            end
        end
    end
    _cutCellRowsWithMoments(scheme, lookup, nodes, models, prepared; model2whole=model2whole)
end

"""
    cutCellSelfCheck(scheme, prepared, models, node; model2whole=identity)

Rows of `node` computed here with every support cell uncut, compared with
the rows of the volume operator `prepared`: returns the largest relative
difference for A, L and R (should be round-off).
"""
function cutCellSelfCheck(scheme::CutCellScheme, prepared, models, node::CartesianIndex;
                          model2whole=identity)
    N = scheme.nSpace
    fullS = _sMoments(fullCellMoments(N, scheme.maxDegree))
    rows = _cutCellRowsWithMoments(scheme, _ -> fullS, [node], models, prepared; model2whole=model2whole)
    errors = map((:A, :L, :R), (prepared.A_unknown, prepared.L_known, prepared.R_force)) do key, M
        worst = 0.0
        for (row, entries) in getproperty(rows, key)
            reference = Vector(M[row, :])
            mine = zeros(length(reference))
            for (col, v) in entries
                mine[col] += v
            end
            scale = max(maximum(abs, reference), eps())
            worst = max(worst, maximum(abs, mine .- reference) / scale)
        end
        worst
    end
    (A=errors[1], L=errors[2], R=errors[3])
end

"""
Rows of `nodes` from the cell moments `lookup(cell)`. In 3-D, the nodes whose whole stencil sees one
material use the recipe `row = Q * t(moments)` (`_cutCellRowsRecipe`), one group per material; the
others (variable material, 2-D, groups smaller than `RECIPE_MIN_NODES`) use the general construction.
`recipe=false`: general construction everywhere.
"""
function _cutCellRowsWithMoments(scheme::CutCellScheme, lookup, nodes, models, prepared;
                                 model2whole=identity, recipe::Bool=true)
    general(list) = _cutCellRowsGeneral(scheme, lookup, list, models, prepared; model2whole=model2whole)
    nodeList = collect(nodes)
    (recipe && scheme.nSpace == 3 && length(nodeList) >= RECIPE_MIN_NODES) || return general(nodeList)
    scheme.pointsShape[end] == prepared.timePointsUsedForOneStep || return general(nodeList)   # error raised there
    groups, others = _uniformMaterialGroups(scheme, nodeList, models)
    isempty(groups) && return general(nodeList)
    out = general(others)
    for (material, group) in groups
        part = _cutCellRowsRecipe(scheme, lookup, group, material, prepared; model2whole=model2whole)
        merge!(out.A, part.A); merge!(out.L, part.L); merge!(out.R, part.R)
    end
    out
end

function _cutCellRowsGeneral(scheme::CutCellScheme, lookup, nodes, models, prepared;
                             model2whole=identity)
    N = scheme.nSpace
    T = prepared.timePointsUsedForOneStep
    if scheme.timeMarching
        scheme.pointsShape[end] == T || throw(DimensionMismatch(
            "stencil has $(scheme.pointsShape[end]) time levels, the system $T"))
    else
        T == 1 || throw(DimensionMismatch("static / frequency scheme, but the system has $T time levels"))
    end
    NP = prepared.NpointsSpace
    NF = prepared.NField
    NFF = prepared.NForceField
    spaceShape = prepared.spaceShape
    pointLinear = LinearIndices(spaceShape)
    modelShape = size(models[1])
    νspace = CartesianIndex(Tuple(scheme.ν[1:N]))
    stencilSpace = [CartesianIndex(Tuple(Int.(pt[1:N]))) - νspace for pt in scheme.pointsIndices]
    stencilTime = scheme.timeMarching ? [Int(pt[end]) for pt in scheme.pointsIndices] : fill(1, length(scheme.pointsIndices))
    blocks = vcat([(b, false) for b in scheme.lhs], [(scheme.rhs, true)])
    entries = [_blockEntries(b, N) for (b, _) in blocks]

    # Dec 2026: the nodes are split into contiguous chunks computed on threads, each with its
    # own dictionaries and node-value cache; every row belongs to one node, so merging the
    # chunks gives exactly the serial result (`lookup` must be thread-safe: it is in cutCellRows).
    nodeList = collect(nodes)
    nChunks = clamp(min(length(nodeList) ÷ 4, 4 * Threads.nthreads()), 1, max(1, length(nodeList)))
    chunks = [nodeList[round(Int, (c - 1) * length(nodeList) / nChunks) + 1:round(Int, c * length(nodeList) / nChunks)]
              for c in 1:nChunks]
    parts = Vector{Any}(undef, nChunks)
    Threads.@threads for c in 1:nChunks
        parts[c] = _cutCellRowsChunk(chunks[c], scheme, lookup, models, prepared, model2whole,
            blocks, entries, N, T, NP, NFF, pointLinear, modelShape, stencilSpace, stencilTime)
    end
    rowsA = Dict{Int,Vector{Tuple{Int,Float64}}}()
    rowsL = Dict{Int,Vector{Tuple{Int,Float64}}}()
    rowsR = Dict{Int,Vector{Tuple{Int,Float64}}}()
    for part in parts
        merge!(rowsA, part.A); merge!(rowsL, part.L); merge!(rowsR, part.R)
    end
    (A=rowsA, L=rowsL, R=rowsR)
end

function _cutCellRowsChunk(nodes, scheme, lookup, models, prepared, model2whole,
                           blocks, entries, N, T, NP, NFF, pointLinear, modelShape, stencilSpace, stencilTime)
    rowsA = Dict{Int,Vector{Tuple{Int,Float64}}}()
    rowsL = Dict{Int,Vector{Tuple{Int,Float64}}}()
    rowsR = Dict{Int,Vector{Tuple{Int,Float64}}}()
    nodeValueCache = Dict{Any,Float64}()
    NF = prepared.NField
    for G in nodes
        lpG = pointLinear[model2whole(G)]
        materialAt = [CartesianIndex(ntuple(d -> clamp(G[d] + off[d], 1, modelShape[d]), N))
                      for off in stencilSpace]
        for (iBlock, (block, isRHS)) in enumerate(blocks)
            coefficients = _cutCellBlockCoefficients(block, scheme, lookup, G, models,
                materialAt, nodeValueCache, entries[iBlock])       # (P, NField or NForce, NExpr)
            for iExpr in 1:block.NExpr
                row = (lpG - 1) * block.NExpr + iExpr
                for p2 in eachindex(stencilSpace), iField in 1:block.NField
                    v = coefficients[p2, iField, iExpr]
                    iszero(v) && continue
                    J = G + stencilSpace[p2]
                    checkbounds(Bool, pointLinear, model2whole(J)) || continue
                    lp = pointLinear[model2whole(J)]
                    iT = stencilTime[p2]
                    if isRHS
                        col = lp + (iField - 1) * NP + (iT - 1) * NP * NFF
                        push!(get!(rowsR, row, Tuple{Int,Float64}[]), (col, v))
                    elseif iT == T
                        push!(get!(rowsA, row, Tuple{Int,Float64}[]), (lp + (iField - 1) * NP, v))
                    else
                        col = lp + (iField - 1) * NP + (iT - 1) * NP * NF
                        push!(get!(rowsL, row, Tuple{Int,Float64}[]), (col, v))
                    end
                end
            end
        end
        # rows with no entry at all in one matrix still have to be replaced
        for iExpr in 1:prepared.NField
            row = (lpG - 1) * prepared.NField + iExpr
            get!(rowsA, row, Tuple{Int,Float64}[])
            get!(rowsL, row, Tuple{Int,Float64}[])
            get!(rowsR, row, Tuple{Int,Float64}[])
        end
    end
    (A=rowsA, L=rowsL, R=rowsR)
end

"""
Node-independent bookkeeping of a block: for every α, the entries
(row of S, column of S, time factor, linear index into the spatial table)
of the contraction that `windowContraction!` performs.
"""
function _blockEntries(block::CutCellBlock, N::Int)
    tm = block.timeMarching
    nCoord = N + (tm ? 1 : 0)
    L = size(block.C, 2)
    Pμ, Pμᶜ = size(block.C, 3), size(block.Cc, 3)
    shapes = [size(piece)[1:4] for piece in block.spacePieces]
    slotLI = [LinearIndices(shape) for shape in shapes]
    spatialLI = LinearIndices(Tuple(prod(shape) for shape in shapes))
    entries = map(eachindex(block.alphaNodes)) do iα
        rows, cols, factors, spatial = Int[], Int[], Float64[], Int[]
        for idx in 1:size(block.table, 2)
            lᶜ = block.table[1, idx, iα]
            l = block.table[2, idx, iα]
            (lᶜ > 0 && l > 0) || continue
            kt = tm ? block.table[2+nCoord, idx, iα] : 1
            lpt = tm ? block.table[2+2nCoord, idx, iα] : 1
            (kt > 0 && lpt > 0) || continue
            all(d -> block.table[2+d, idx, iα] > 0 && block.table[2+nCoord+d, idx, iα] > 0, 1:N) || continue
            for iμᶜ in 1:Pμᶜ, iμ in 1:Pμ
                timeFactor = tm ? block.timeIntegral[lpt, kt, block.tableμ[nCoord, iμ], block.tableμᶜ[nCoord, iμᶜ]] : 1.0
                timeFactor == 0.0 && continue
                slots = ntuple(d -> slotLI[d][block.table[2+nCoord+d, idx, iα], block.table[2+d, idx, iα],
                    block.tableμ[d, iμ], block.tableμᶜ[d, iμᶜ]], N)
                push!(rows, lᶜ + (iμᶜ - 1) * L)
                push!(cols, l + (iμ - 1) * L)
                push!(factors, timeFactor)
                push!(spatial, spatialLI[slots...])
            end
        end
        (rows=rows, cols=cols, factors=factors, spatial=spatial)
    end
    return entries
end

"Contract axis `d` of `A` (its first `k` entries) with the matrix `M` (slots × powers)."
function _contractAxis(A::AbstractArray, M::AbstractMatrix, d::Int, k::Int)
    nd = ndims(A)
    nd == 1 && return M[:, 1:k] * A[1:k]
    perm = (d, (e for e in 1:nd if e != d)...)
    B = permutedims(A, perm)
    rest = size(B)[2:end]
    Bk = reshape(collect(selectdim(B, 1, 1:k)), k, :)
    C = reshape(M[:, 1:k] * Bk, size(M, 1), rest...)
    return permutedims(C, invperm(perm))
end

"""
Spatial factor of every slot combination for one node:
T[s_1, ..., s_N] = Σ_cells Σ_a mS_cell[a] Π_d c_d(s_d, cell_d, a_d).
"""
function _spatialTable(block::CutCellBlock, moments, cellIndices)
    N = length(block.spacePieces)
    mats = [reshape(piece, prod(size(piece)[1:4]), size(piece, 5), size(piece, 6)) for piece in block.spacePieces]
    table = zeros(Float64, Tuple(size(m, 1) for m in mats))
    for K in cellIndices
        A = moments[K]
        for d in 1:N
            M = mats[d][:, K[d], :]
            A = _contractAxis(A, M, d, min(size(M, 2), size(A, d)))
        end
        table .+= A
    end
    return table
end

function _cutCellBlockCoefficients(block::CutCellBlock, scheme, lookup, G, models,
                                   materialAt, nodeValueCache, entries)
    N = scheme.nSpace
    P = size(block.C, 1)
    L = size(block.C, 2)
    Pμ, Pμᶜ = size(block.C, 3), size(block.Cc, 3)
    cellIndices = CartesianIndices(Tuple(length(o) for o in block.cellOffsets))
    moments = Dict(K => lookup(G + CartesianIndex(ntuple(d -> block.cellOffsets[d][K[d]], N)))
                   for K in cellIndices)
    spatialTable = _spatialTable(block, moments, cellIndices)
    Cmat = reshape(block.C, P, L * Pμ)
    Ccmat = reshape(block.Cc, P, L * Pμᶜ)
    coefficients = zeros(Float64, P, block.NField, block.NExpr)
    S = zeros(Float64, L * Pμᶜ, L * Pμ)
    nVars = min(length(block.vars), length(models))
    for iα in eachindex(block.alphaNodes)
        e = entries[iα]
        isempty(e.rows) && continue
        fill!(S, 0.0)
        _accumulateS!(S, e.rows, e.cols, e.factors, e.spatial, spatialTable)
        out = Ccmat * S * transpose(Cmat)            # (material point, field point)
        node = block.alphaNodes[iα]
        iField, iExpr = block.alphaField[iα], block.alphaExpr[iα]
        for p1 in 1:P
            w = _nodeValue(node, block.vars, models, materialAt[p1], nVars, nodeValueCache, iα, block)
            w == 0.0 && continue
            for p2 in 1:P
                coefficients[p2, iField, iExpr] += out[p1, p2] * w
            end
        end
    end
    return coefficients
end

# Function barrier: `spatialTable` is an N-dimensional array whose N is only known at run
# time; looping over it inside `_cutCellBlockCoefficients` dispatched dynamically on every
# entry (~9 M per node in 3-D, 2 s per node). Same arithmetic, same order.
function _accumulateS!(S::Matrix{Float64}, rows::Vector{Int}, cols::Vector{Int},
                       factors::Vector{Float64}, spatial::Vector{Int}, table::Array{Float64})
    @inbounds for k in eachindex(rows)
        S[rows[k], cols[k]] += factors[k] * table[spatial[k]]
    end
    return S
end

const _SYMBOLIC_SUBSTITUTE_LOCK = ReentrantLock()   # Symbolics is not assumed thread-safe

function _nodeValue(node, vars, models, point, nVars, cache, iα, block)
    values = ntuple(i -> Float64(models[i][point]), nVars)
    get!(cache, (objectid(block), iα, values)) do
        substitution = Dict{Any,Any}(vars[i] => values[i] for i in 1:nVars)
        lock(_SYMBOLIC_SUBSTITUTE_LOCK) do
            Float64(Symbolics.value(Symbolics.substitute(node, substitution)))
        end
    end
end

# ---------------------------------------------------------------------------------------------
# Uniform material (Dec 2026, agreed by N. Fuji): one recipe for any cut, linear in the cell moments,
#     row[point, field, equation] = Σ_slots Q[point, slot] · t[slot],
#     t[slot] = Σ_cells ∫_{cell ∩ side} (trial × test polynomial),
# Q = small matrix fixed by the scheme and the material (not by the geometry), t = the cell moments
# contracted axis by axis. Summed over the material points, the Taylor coefficients of a uniform
# material keep their constant term only (2 of 1715 for OPT5), so that almost all the entries of the
# general contraction vanish. Same rows as `_cutCellRowsGeneral` to round-off.
# Checks: dev/cutCells/testRecipeSrc.jl.
# ---------------------------------------------------------------------------------------------

"Smallest group of nodes for which building the matrices Q pays (OPT5: about 20 general nodes)."
const RECIPE_MIN_NODES = 16

struct _RecipeBlock
    R::NTuple{3,Array{Float64,3}}              # per axis: (used slot, cell, power + 1)
    used::Vector{Int}                          # linear indices of the used slots in the 3-axis tensor
    Q::Dict{Tuple{Int,Int},Matrix{Float64}}    # (field, expr) => (stencil point, used slot)
    offsets::Vector{CartesianIndex{3}}         # support cells relative to the node
    nCells::NTuple{3,Int}
end

"Nodes whose whole stencil (clamped to the model as in the general construction) sees one material, per material; the others."
function _uniformMaterialGroups(scheme, nodes, models)
    shape = size(models[1])
    ν = CartesianIndex(Tuple(scheme.ν[1:3]))
    stencil = unique([CartesianIndex(Tuple(Int.(pt[1:3]))) - ν for pt in scheme.pointsIndices])
    at(G) = CartesianIndex(ntuple(d -> clamp(G[d], 1, shape[d]), 3))
    groups = Dict{Vector{Float64},Vector{eltype(nodes)}}()
    others = eltype(nodes)[]
    for G in nodes
        first_ = at(G + stencil[1])
        uniform = all(m -> (v = m[first_]; all(o -> m[at(G + o)] == v, stencil)), models)
        uniform ? push!(get!(() -> eltype(nodes)[], groups, [Float64(m[first_]) for m in models]), G) : push!(others, G)
    end
    for (material, group) in collect(groups)
        length(group) >= RECIPE_MIN_NODES && continue
        append!(others, group); delete!(groups, material)
    end
    groups, others
end

"Entries (column of C, slot per axis) => value of one α, over the material monomials that do not vanish."
function _recipeEntries!(entries::Dict{NTuple{4,Int},Float64}, table::AbstractMatrix{Int32}, tableμ::Matrix{Int32},
                         tableμᶜ::Matrix{Int32}, timeIntegral::Array{Float64,4}, c̄::Vector{Float64}, tol::Float64,
                         L::Int, shapes::NTuple{3,NTuple{4,Int}}, w::Float64)
    slot(q, a, b, c, d) = a + q[1] * (b - 1 + q[2] * (c - 1 + q[3] * (d - 1)))
    active = [any(abs(c̄[l+(mc-1)*L]) > tol for mc in axes(tableμᶜ, 2)) for l in 1:L]
    @inbounds for i in axes(table, 2)
        lc = Int(table[1, i])
        (lc > 0 && active[lc]) || continue
        l = Int(table[2, i])
        l > 0 || continue
        all(q -> table[q, i] > 0, 3:10) || continue
        kt, lpt = table[6, i], table[10, i]
        for mc in axes(tableμᶜ, 2), m in axes(tableμ, 2)
            f = timeIntegral[lpt, kt, tableμ[4, m], tableμᶜ[4, mc]] * c̄[lc+(mc-1)*L]
            f == 0.0 && continue
            s(d) = slot(shapes[d], Int(table[6+d, i]), Int(table[2+d, i]), Int(tableμ[d, m]), Int(tableμᶜ[d, mc]))
            key = (l + (m - 1) * L, s(1), s(2), s(3))
            entries[key] = get(entries, key, 0.0) + w * f
        end
    end
    entries
end

function _RecipeBlock(b::CutCellBlock, material::Vector{Float64})
    P, L = size(b.C, 1), size(b.C, 2)
    C = reshape(b.C, P, :)
    c̄ = vec(sum(reshape(b.Cc, P, :); dims=1))
    tol = 1e-13 * maximum(abs, c̄)
    shapes = ntuple(d -> size(b.spacePieces[d])[1:4], 3)
    onePoint = [[v] for v in material]
    nVars = min(length(b.vars), length(material))
    cache = Dict{Any,Float64}()
    all_ = Dict{Tuple{Int,Int},Dict{NTuple{4,Int},Float64}}()
    for iα in eachindex(b.alphaNodes)
        w = _nodeValue(b.alphaNodes[iα], b.vars, onePoint, 1, nVars, cache, iα, b)
        w == 0 && continue
        entries = get!(() -> Dict{NTuple{4,Int},Float64}(), all_, (b.alphaField[iα], b.alphaExpr[iα]))
        _recipeEntries!(entries, view(b.table, :, :, iα), b.tableμ, b.tableμᶜ, b.timeIntegral, c̄, tol, L, shapes, w)
    end
    slots = [sort!(unique(k[d+1] for a in values(all_) for k in keys(a))) for d in 1:3]
    position = [Dict(s => i for (i, s) in enumerate(slots[d])) for d in 1:3]
    R = ntuple(3) do d
        q = b.spacePieces[d]
        reshape(q, prod(shapes[d]), size(q, 5), size(q, 6))[slots[d], :, :]
    end
    tensor = LinearIndices(Tuple(length.(slots)))
    index(k) = tensor[position[1][k[2]], position[2][k[3]], position[3][k[4]]]
    used = sort!(unique(index(k) for a in values(all_) for k in keys(a)))
    column = Dict(s => i for (i, s) in enumerate(used))
    Q = Dict{Tuple{Int,Int},Matrix{Float64}}()
    for (key, entries) in all_
        g = zeros(size(C, 2), length(used))
        for (k, v) in entries
            g[k[1], column[index(k)]] += v
        end
        Q[key] = C * g
    end
    nCells = Tuple(length.(b.cellOffsets))
    offsets = vec([CartesianIndex(ntuple(d -> b.cellOffsets[d][K[d]], 3)) for K in CartesianIndices(nCells)])
    _RecipeBlock(R, used, Q, offsets, nCells)
end

"Add the contribution of support cell `K`, of moments `A`, to the slot tensor `t`."
function _addCellSlots!(t::Array{Float64,3}, R::NTuple{3,Array{Float64,3}}, K::CartesianIndex{3}, A::Array{Float64,3})
    s1, s2, s3 = size(t)
    n = min(size(A, 1), size(R[1], 3))
    M1, M2, M3 = R[1][:, K[1], 1:n], R[2][:, K[2], 1:n], R[3][:, K[3], 1:n]
    B = reshape(M1 * reshape(A[1:n, 1:n, 1:n], n, n * n), s1, n, n)
    B2 = zeros(s1 * s2, n)
    for c in 1:n
        mul!(reshape(view(B2, :, c), s1, s2), view(B, :, :, c), transpose(M2))
    end
    mul!(reshape(t, s1 * s2, s3), B2, transpose(M3), 1.0, 1.0)
    t
end

function _cutCellRowsRecipe(scheme::CutCellScheme, lookup, nodes, material::Vector{Float64}, prepared;
                            model2whole=identity)
    T = prepared.timePointsUsedForOneStep
    NP, NF, NFF = prepared.NpointsSpace, prepared.NField, prepared.NForceField
    pointLinear = LinearIndices(prepared.spaceShape)
    ν = CartesianIndex(Tuple(scheme.ν[1:3]))
    stencilSpace = [CartesianIndex(Tuple(Int.(pt[1:3]))) - ν for pt in scheme.pointsIndices]
    stencilTime = [Int(pt[end]) for pt in scheme.pointsIndices]
    blocks = [(_RecipeBlock(b, material), isRHS)
              for (b, isRHS) in vcat([(b, false) for b in scheme.lhs], [(scheme.rhs, true)]) if !isempty(b.alphaNodes)]
    # full cells are the most frequent: their contributions are computed once
    fullS = _sMoments(fullCellMoments(3, scheme.maxDegree))
    slotShape(b) = ntuple(d -> size(b.R[d], 1), 3)
    fullSlots = [[_addCellSlots!(zeros(slotShape(b)), b.R, K, fullS) for K in vec(collect(CartesianIndices(b.nCells)))]
                 for (b, _) in blocks]
    entries() = [Tuple{Int,Float64}[] for _ in 1:NF]
    parts = Vector{Any}(undef, length(nodes))
    blasThreads = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    try
        Threads.@threads :dynamic for ig in eachindex(nodes)
            G = nodes[ig]
            rowA, rowL, rowR = entries(), entries(), entries()
            for (ib, (b, isRHS)) in enumerate(blocks)
                t = zeros(slotShape(b))
                for (k, K) in enumerate(CartesianIndices(b.nCells))
                    A = lookup(G + b.offsets[k])
                    if A == fullS
                        t .+= fullSlots[ib][k]
                    elseif any(!iszero, A)
                        _addCellSlots!(t, b.R, K, A)
                    end
                end
                v = t[b.used]
                for ((iField, iExpr), Q) in b.Q
                    y = Q * v
                    for p in eachindex(stencilSpace)
                        iszero(y[p]) && continue
                        J = G + stencilSpace[p]
                        checkbounds(Bool, pointLinear, model2whole(J)) || continue
                        lp, iT = pointLinear[model2whole(J)], stencilTime[p]
                        if isRHS
                            push!(rowR[iExpr], (lp + (iField - 1) * NP + (iT - 1) * NP * NFF, y[p]))
                        elseif iT == T
                            push!(rowA[iExpr], (lp + (iField - 1) * NP, y[p]))
                        else
                            push!(rowL[iExpr], (lp + (iField - 1) * NP + (iT - 1) * NP * NF, y[p]))
                        end
                    end
                end
            end
            parts[ig] = (rowA, rowL, rowR)
        end
    finally
        BLAS.set_num_threads(blasThreads)
    end
    rowsA = Dict{Int,Vector{Tuple{Int,Float64}}}()
    rowsL = Dict{Int,Vector{Tuple{Int,Float64}}}()
    rowsR = Dict{Int,Vector{Tuple{Int,Float64}}}()
    for (ig, G) in enumerate(nodes), iExpr in 1:NF
        row = (pointLinear[model2whole(G)] - 1) * NF + iExpr
        rowsA[row], rowsL[row], rowsR[row] = parts[ig][1][iExpr], parts[ig][2][iExpr], parts[ig][3][iExpr]
    end
    (A=rowsA, L=rowsL, R=rowsR)
end

"""
    installRows(prepared, rows)

Replace the rows of `A_unknown`, `L_known` and `R_force` given by
`rows = (A=Dict, L=Dict, R=Dict)` (e.g. `cutCellRows`).
"""
function installRows(prepared, rows)
    A = _replace_sparse_rows(prepared.A_unknown, rows.A)
    L = _replace_sparse_rows(prepared.L_known, rows.L)
    R = _replace_sparse_rows(prepared.R_force, rows.R)
    _prepared_with_matrices(prepared, A, L, R; cut_cell_rows=sort!(collect(keys(rows.A))))
end

"""
    pinRows(prepared, nodes; model2whole=identity)

u = 0 at `nodes` (every field): identity rows, zero known/force rows. For the
nodes on the void side whose support holds no material at all.
"""
function pinRows(prepared, nodes; model2whole=identity)
    pointLinear = LinearIndices(prepared.spaceShape)
    NP, NF = prepared.NpointsSpace, prepared.NField
    rows = (A=Dict{Int,Vector{Tuple{Int,Float64}}}(), L=Dict{Int,Vector{Tuple{Int,Float64}}}(),
        R=Dict{Int,Vector{Tuple{Int,Float64}}}())
    for G in nodes
        lp = pointLinear[model2whole(G)]
        for f in 1:NF
            row = (lp - 1) * NF + f
            rows.A[row] = [(lp + (f - 1) * NP, 1.0)]
            rows.L[row] = Tuple{Int,Float64}[]
            rows.R[row] = Tuple{Int,Float64}[]
        end
    end
    installRows(prepared, rows)
end
