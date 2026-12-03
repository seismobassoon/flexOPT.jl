# Check of src/numSolvers/sparseJacobian.jl (Claude-authored, Dec 2026):
# sparse colored Jacobian (DifferentiationInterface) vs dense ForwardDiff Jacobian
# on a nonlinear 1-D stencil residual, with the pattern found by Symbolics.
#   julia +1.13 --project helpers/checkSparseJacobian.jl
using SparseArrays, Symbolics, ForwardDiff, LinearAlgebra
include(joinpath(@__DIR__, "..", "src", "numSolvers", "sparseJacobian.jl"))

function res!(F, U)                     # u'' + u^3 - sin(u) style residual
    n = length(U)
    for i in 1:n
        ul = i > 1 ? U[i-1] : zero(eltype(U))
        ur = i < n ? U[i+1] : zero(eltype(U))
        F[i] = ul - 2U[i] + ur + U[i]^3 - sin(U[i])
    end
    nothing
end

n = 200
U = rand(n); F = zeros(n)
S = Symbolics.jacobian_sparsity(res!, Vector{Num}(undef, n), Vector{Num}(undef, n))
J = sparseJacobianMatrix(S)
cache = SparseJacobianCache(S)

sparseJacobian!(J, res!, F, U, cache)
Jdense = ForwardDiff.jacobian(res!, zeros(n), U)
err = maximum(abs, Matrix(J) - Jdense)
println("nnz = ", nnz(J), "   max |J_sparse - J_dense| = ", err)

# second call with a new closure of the same type must reuse the preparation
U2 = rand(n)
f2! = (F, U) -> res!(F, U)
sparseJacobian!(J, f2!, F, U2, cache)
err2 = maximum(abs, Matrix(J) - ForwardDiff.jacobian(res!, zeros(n), U2))
println("closure call: max err = ", err2)
@assert err < 1e-12 && err2 < 1e-12
println("sparseJacobian OK")
