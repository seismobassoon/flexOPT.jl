#!/usr/bin/env julia
# helpers/cmame/fdStepKernel.jl  (Claude-authored, 16 Dec 2026; does not modify src/)
#
# Per-step time of a plain explicit FD step for the 2-D elastic benchmark grid, with the SAME
# sparse kernel as the lumped predictor–corrector march (dev/stencilKernel/lumpedMarch.jl:
# SparseArrays `mul!` on a SparseMatrixCSC, one thread):
#     u⁺ = 2u − u⁻ + Δt² M⁻¹ (K u)            (one sparse product + 3 vector ops)
# K: 2 fields (ux, uz), every field pair coupled on a full P×P space stencil (P = 3: FD3, P = 5: FD5),
# i.e. 2P² non-zeros per row (upper bound of a 2-D elastic FD stencil with mixed derivatives).
# Coefficients are random (only the sparsity pattern matters for the time).
# Grids: the tilt0 benchmark at Δx = 500 m (39 524 points) and 250 m (155 844 points).
# Output: helpers/cmame/outputs/cost/fd_step_kernel.csv

import Pkg
Pkg.activate(normpath(joinpath(@__DIR__, "..", "..")); io=devnull)
using SparseArrays, LinearAlgebra, Printf, Random

function stencilMatrix(nx, nz, P)
    h = P ÷ 2; N = nx * nz
    I = Int[]; J = Int[]; V = Float64[]
    li(i, k) = i + (k - 1) * nx
    rng = MersenneTwister(1)
    for f in 1:2, k in 1:nz, i in 1:nx, g in 1:2, dk in -h:h, di in -h:h
        ii, kk = i + di, k + dk
        (1 <= ii <= nx && 1 <= kk <= nz) || continue
        push!(I, li(i, k) + (f - 1) * N); push!(J, li(ii, kk) + (g - 1) * N); push!(V, randn(rng))
    end
    return sparse(I, J, V, 2N, 2N)
end

function timeStep(K; nsteps=200)
    n = size(K, 1)
    u = randn(n); um = randn(n); up = similar(u); Ku = similar(u); minv = rand(n)
    step!() = (mul!(Ku, K, u); @. up = 2u - um + 1e-6 * minv * Ku; um .= u; u .= up)
    for _ in 1:5; step!(); end
    t = @elapsed for _ in 1:nsteps; step!(); end
    return 1e3 * t / nsteps
end

rows = String[]
for (dx, nx, nz) in ((500, 202, 196), (250, 402, 388))     # ≈ point counts of the tilt0 grids
    for P in (3, 5)
        K = stencilMatrix(nx, nz, P)
        ms = timeStep(K)
        line = @sprintf("FD%d,%d,%d,%d,%.4f", P, dx, size(K, 1), nnz(K), ms)
        println(line); push!(rows, line)
    end
end
open(joinpath(@__DIR__, "outputs", "cost", "fd_step_kernel.csv"), "w") do io
    println(io, "scheme,dx_m,dof,nnz,ms_per_step_1thread")
    foreach(r -> println(io, r), rows)
end
