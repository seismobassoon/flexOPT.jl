# dev/matrixFree3D/hetero/surface/dumpOp.jl  (Claude, 22 Dec 2026)
# Runs the set-up of dev/cutCells/run3D.jl (tiny box) and saves the matrix-free operator instead of marching: dumpOp.jl FILE CASE --tiny --redo
file = popfirst!(ARGS)
flexopt_root = abspath(joinpath(@__DIR__, "..", "..", "..", ".."))
pushfirst!(LOAD_PATH, flexopt_root); ENV["FLEXOPT_PKG"] = "1"; ENV["FLEXOPT_CPU_RECIPE"] = "1"; ENV["FLEXOPT_MATRIX_FREE"] = "1"
ENV["FLEXOPT_MARCH"] = "lumped"; ENV["FLEXOPT_GPU"] = "cpu"; get!(ENV, "FLEXOPT_CORRECTIONS", "2"); get!(ENV, "CMAME_CFL", "0.3")
get(ENV, "FLEXOPT_CUT_SCHEME", "OPT3") == "OPT5" && get!(ENV, "FLEXOPT_PREDICTOR", "near27")
include(joinpath(flexopt_root, "dev", "cutCells", "env.jl"))
using Serialization
@eval flexOPT function mfDeviceMarch(op, centre, P27, D27, Rsrc, srcVals, slotOf, s, w, rec, steps, dt; kw...)
    nt = (; (f => getfield(op, f) for f in (:level, :pts, :irregular, :cioff, :shape, :NP, :NF, :E, :irrRows, :SA, :SL, :gA, :gL, :gT))..., stA=op.st.A, stL=op.st.L)
    $(serialize)($file, (op=nt, centre=centre.inverse_blocks, P27=P27, D27=(D27 === nothing ? nothing : D27.inverse_blocks), dt=dt)); println("saved ", $file); exit(0)
end
include(joinpath(flexopt_root, "dev", "cutCells", "run3D.jl"))
