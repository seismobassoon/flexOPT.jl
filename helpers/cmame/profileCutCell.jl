#!/usr/bin/env julia
#
# helpers/cmame/profileCutCell.jl   (Claude-authored, Dec 2026; does not modify src/ or dev/)
#
# Splits the cost of one dev/cutCells topography run (LU march) into
#   assembly (operator construction + cut-cell rows + aggregation),
#   LU factorisation, and per step: right-hand side b_fun! vs LU solve.
# The system is captured by redefining checkFactorization (called by runTiltedPlane just
# after the system is built, LU march only); the run stops there.
#
# Usage: FLEXOPT_CUT_SCHEME=OPT5 FLEXOPT_TILT_DX=500 julia --project=. --threads=8 \
#            helpers/cmame/profileCutCell.jl tilt0
import Pkg
global flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
Pkg.activate(flexopt_root)
using JLD2, LinearAlgebra, Dates, Printf, StaticArrays, SparseArrays, Profile
case = isempty(ARGS) ? "tilt0" : ARGS[1]
include(joinpath(flexopt_root, "dev", "common", "devBootstrap.jl"))
DEV = parseDevArgs(["tiltedPlane", "eta0"]; steps=["tiltedPlane"], defaultStep="tiltedPlane",
    cases=["eta0"], defaultCases=["eta0"])
DEV_OUTPUT_DIR[] = joinpath(@__DIR__, "outputs", "cost", "devOutputs")
include(joinpath(flexopt_root, "dev", "cutCells", "tiltedPlane.jl"))

struct CaptureStop <: Exception end
const CAPTURED = Ref{Any}(nothing)
checkFactorization(prepared) = (CAPTURED[] = prepared; throw(CaptureStop()))

function profileOnce(case)
    t0 = time()
    try
        runTiltedPlane(case)
    catch err
        err isa CaptureStop || rethrow()
    end
    t_build = time() - t0
    system = CAPTURED[]
    t_lu = @elapsed A, F = flexOPT.prepareConstantMatrix(system; sparse_output=true)
    nsteps = 100
    b = copy(system.b_template)
    inputs = randn(length(system.known_lhs_template) + length(system.known_rhs_template))
    x = zeros(size(A, 1))
    system.b_fun!(b, inputs); x .= F \ b                  # warm-up
    t_rhs = @elapsed for _ in 1:nsteps
        system.b_fun!(b, inputs)
    end
    t_solve = @elapsed for _ in 1:nsteps
        x .= F \ b
    end
    t_spmv = @elapsed for _ in 1:nsteps
        mul!(x, A, b)
    end
    lufac = F isa flexOPT.RowAlignedLU ? F.F : F
    nnzLU = try nnz(lufac.L) + nnz(lufac.U) catch; -1 end
    steps = ceil(Int, TP.duration / dtTilt)
    return (; case, scheme=CUT_SCHEME, dx=dxTilt, steps, n=size(A, 1), nnzA=nnz(A), nnzLU,
        build_s=t_build, lu_s=t_lu, rhs_ms=1e3t_rhs / nsteps, solve_ms=1e3t_solve / nsteps,
        spmvA_ms=1e3t_spmv / nsteps, threads=Threads.nthreads(), blas=BLAS.get_num_threads())
end

if get(ENV, "CMAME_PROFILE_SETUP", "0") == "1"
    # sampling profile of the set-up (second call, JIT already done), flat by function

    try runTiltedPlane(case) catch err; err isa CaptureStop || rethrow() end   # warm-up
    Profile.clear(); Profile.init(n=10^7, delay=0.01)
    try
        @profile runTiltedPlane(case)
    catch err
        err isa CaptureStop || rethrow()
    end
    open(joinpath(@__DIR__, "outputs", "cost", "profile_setup_$(CUT_SCHEME)_$(case).txt"), "w") do io
        Profile.print(IOContext(io, :displaysize => (2000, 250)); format=:flat, sortedby=:count, mincount=50, noisefloor=2)
    end
end
r = profileOnce(case)
println(r)
dir = joinpath(@__DIR__, "outputs", "cost"); mkpath(dir)
jldsave(joinpath(dir, "profile_$(CUT_SCHEME)_$(case)_dx$(round(Int, dxTilt)).jld2"); profile=r)
