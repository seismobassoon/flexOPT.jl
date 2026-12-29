# Loads src/ and helpers/regionalAnisotropy.jl; the scalar kernels are kept in outputs/ (delete after a change of src/motorsOPT).
include(joinpath(@__DIR__, "..", "tiWaves_dec2026", "env.jl"))
include(joinpath(ROOT, "helpers", "regionalAnisotropy.jl")); using .RegionalAnisotropy
using Random, StaticArrays
BLAS.set_num_threads(1)
kernels(points=3, dim=3) = opt3Kernels(; points, dim, cache=joinpath(@__DIR__, "outputs", "kernels_$(dim)D_OPT$(points)_$(VERSION).jls"))
