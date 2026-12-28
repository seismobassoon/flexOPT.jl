# src/cutCells/cutCells.jl -- cut-cell volume integrals for flexOPT
#
# Free surfaces and internal discontinuities that cut the Cartesian grid
# (1-D, 2-D, 3-D). See README.md in this folder for the plan:
#
#   stage 1 (this code): interface description (level set, from a function, a
#            height or GeoPoints points + normals), cell classification,
#            exact moments of the cut part of each cell, stencil crossings
#            and normals;
#   stage 2: OPT rows whose test-function integral covers only the material
#            part of the support (non-separable contraction with the moments);
#   stage 3: internal discontinuities -- each side with its own material,
#            trial interpolation across the interface through the jump
#            conditions (Mizutani 2002, Ovcharenko 2015 eq. 37-38).
#
# Included by src/flexOPT.jl inside module flexOPT.

using StaticArrays
using LinearAlgebra
using SparseArrays

include("simplexIntegration.jl")
include("levelSets.jl")
include("cellMoments.jl")
include("cutNodes.jl")
# Boundaries (N. Fuji's rule, 20 Dec 2026): the σ·n = 0 ghosts (ghostBoundaries.jl, band 5) are the only default
# path for the free surface, Nitsche-OPT (boundary moments) the path for interfaces. The old sliver aggregation +
# column extrapolation lives in legacy/, NOT included: only `flexOPT.legacyCutCells()` loads it (warning
# "deprecated, unstable for long runs"), to reproduce results computed before 20 Dec 2026.
# the operator part needs the rest of flexOPT (recipes, @unpack, @strdict);
# dev/cutCells/run.jl geometry loads the geometry files alone.
(@isdefined(CUTCELLS_GEOMETRY_ONLY) && CUTCELLS_GEOMETRY_ONLY) || include("cutCellOperators.jl")
# boundary / interface conditions through ghosts with exact normals, fluid–solid u–χ coupling (Dec 2026)
include("ghostBoundaries.jl")
# Nitsche-OPT interface terms (boundary moments; 28 Dec 2026, N. Fuji's OK)
include("nitscheInterfaces.jl")

export CutLevelSet, levelSetFromFunction, levelSetFromHeight
export levelSetFromPointsNormals, interfaceFromLocalCoords
export levelSetValue, levelSetNormal, nodeCoordinates, sideMask
export grundmannMollerRule, simplexVolume, addSimplexMonomialMoments!
export kuhnSimplices, clippedSimplexPieces, cellMoments, fullCellMoments
export CutCellGeometry, zigzagLevelSet, cutNodes, nodeSupportCells, stencilCrossings
export CutCellScheme, cutCellRows, cutCellSelfCheck, installRows, pinRows
export GhostFit, ghostMapElastic, ghostMapScalar, supportRowMask, ghostReduce, ghostReducedSystem, rowWeights
export interfaceHatMatrix, circleQuadrature, uChiSystem, projectRegionMeans!

const _CUTCELLS_LEGACY = Ref{Any}(nothing)
"""
    flexOPT.legacyCutCells() -> (; sliverAggregation, applyAggregation, mod)

DEPRECATED, unstable for long runs. Loads `src/cutCells/legacy/CutCellsLegacy.jl` (not included by default) on the
first call and returns its functions (callable from any world age). Use only to reproduce results computed before
20 Dec 2026; new code uses `ghostMapElastic` / `ghostMapScalar` (free surface) and the Nitsche boundary-moment
terms (interfaces). See src/cutCells/legacy/README.md.
"""
function legacyCutCells()
    @warn "flexOPT.CutCellsLegacy (sliver aggregation + column extrapolation): deprecated, unstable for long runs; use the σ·n = 0 ghosts (ghostMapElastic / ghostMapScalar)" maxlog = 1
    if _CUTCELLS_LEGACY[] === nothing
        M = Base.include(@__MODULE__, joinpath(@__DIR__, "legacy", "CutCellsLegacy.jl"))
        late(name) = (a...; k...) -> Base.invokelatest((b...; kk...) -> getglobal(M, name)(b...; kk...), a...; k...)
        _CUTCELLS_LEGACY[] = (sliverAggregation=late(:sliverAggregation), applyAggregation=late(:applyAggregation), mod=M)
    end
    _CUTCELLS_LEGACY[]
end
