#!/usr/bin/env julia
# helpers/cmame/assembly/assemblyBench.jl (Claude-authored, 16 Dec 2026)
# Times numericalOperatorConstruction + prepareLinearSystem for the tilt0 cut-cell benchmark
# (volume operator only, the step that dominates the construction cost) and saves the
# assembled left/right sparse matrices for a bit-comparison before/after a src/ change.
# Usage: FLEXOPT_CUT_SCHEME=OPT3 FLEXOPT_TILT_DX=500 ASM_TAG=before julia --project=. --threads=8 helpers/cmame/assembly/assemblyBench.jl
import Pkg
global flexopt_root = normpath(joinpath(@__DIR__, "..", "..", ".."))
Pkg.activate(flexopt_root; io=devnull)
using JLD2, LinearAlgebra, Printf, SparseArrays, StaticArrays
include(joinpath(flexopt_root, "dev", "common", "devBootstrap.jl"))
DEV = parseDevArgs(["tiltedPlane", "eta0"]; steps=["tiltedPlane"], defaultStep="tiltedPlane",
    cases=["eta0"], defaultCases=["eta0"])
DEV_OUTPUT_DIR[] = joinpath(@__DIR__, "devOutputs")
include(joinpath(flexopt_root, "dev", "cutCells", "tiltedPlane.jl"))
case = "tilt0"
dx, dt = dxTilt, 0.3 * dxTilt / TP.vp
x, z = caseGrid(case, dx); nx, nz = length(x), length(z)
models = [fill(1.0, nx, nz), fill((TP.vp^2 - 2TP.vs^2) * (dt / dx)^2, nx, nz), fill(TP.vs^2 * (dt / dx)^2, nx, nz)]
timeMarching = recipe2D["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
family = (models=models, modelPoints=getModelPoints(models[1], 3, timeMarching), Δ=(1.0, 1.0, 1.0), modelName="bench")
p = Dict{String,Any}("optRec" => recipe2D, "modelFam" => family, "absorbingBoundaries" => nothing,
    "maskedRegionInSpace" => nothing, "boundaryConditions" => nothing, "representation" => "sparse")
local num
tags = String[]
for rep in 1:2   # first one includes compilation
    t = @elapsed global num = numericalOperatorConstruction(p)["numOperators"]
    tp = @elapsed prepareLinearSystem(num)
    println(@sprintf("%s dx=%d rep %d: numericalOperatorConstruction %.2f s, prepareLinearSystem %.2f s", CUT_SCHEME, dx, rep, t, tp))
end
L = num.numericalOperators.left; R = num.numericalOperators.right
mat(o) = hasproperty(o, :matrix) ? o.matrix : o
out = joinpath(@__DIR__, "mat_$(CUT_SCHEME)_dx$(round(Int, dx))_$(get(ENV, "ASM_TAG", "now")).jld2")
jldsave(out; L=sparse(mat(L)), R=sparse(mat(R)))
println("saved ", out, "  nnz L=", nnz(sparse(mat(L))), " R=", nnz(sparse(mat(R))))
