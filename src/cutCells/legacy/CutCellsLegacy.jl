# src/cutCells/legacy/CutCellsLegacy.jl -- DEPRECATED cut-cell boundary treatment (archived 20 Dec 2026, N. Fuji).
# Not included by flexOPT; loaded only by `flexOPT.legacyCutCells()`, which warns "deprecated, unstable for long runs".
module CutCellsLegacy
using ..flexOPT
using ..flexOPT: CutCellGeometry, sideMask, nodeCoordinates, levelSetNormal, cutNodes
using LinearAlgebra, SparseArrays, StaticArrays
include("aggregation.jl")
end
