# Sparse Jacobian through DifferentiationInterface + SparseMatrixColorings.
# Replaces SparseDiffTools (ForwardColorJacCache / forwarddiff_color_jacobian!),
# which is deprecated and blocked the SciML stack on Julia 1.13.
# (Claude-authored, Dec 2026)
#
#   cache = SparseJacobianCache(S)            # S: sparsity pattern (e.g. from Symbolics.jacobian_sparsity)
#   J     = sparseJacobianMatrix(S)           # Float64 sparse matrix with exactly that pattern
#   sparseJacobian!(J, f!, F, U, cache)       # f!(F,U) in place; J filled, F overwritten with f!(U)
#
# The DI "preparation" (coloring + ForwardDiff config) is built lazily on the
# first call and reused as long as f!, F and U keep the same types, so closures
# re-created at every time step (same type) do not trigger a new coloring.

using SparseArrays
import ADTypes
import DifferentiationInterface as DI
import ForwardDiff
using SparseMatrixColorings: GreedyColoringAlgorithm

mutable struct SparseJacobianCache
    backend::Any
    prep::Any
    sig::Any
end

function SparseJacobianCache(S::AbstractMatrix)
    pattern = sparse(map(!iszero, S))
    backend = ADTypes.AutoSparse(
        ADTypes.AutoForwardDiff();
        sparsity_detector  = ADTypes.KnownJacobianSparsityDetector(pattern),
        coloring_algorithm = GreedyColoringAlgorithm(),
    )
    return SparseJacobianCache(backend, nothing, nothing)
end

function sparseJacobianMatrix(S::AbstractMatrix; T=Float64)
    J = SparseMatrixCSC{T}(sparse(map(!iszero, S)))
    fill!(nonzeros(J), zero(T))
    return J
end

function sparseJacobian!(J, f!, F, U, cache::SparseJacobianCache)
    sig = (typeof(f!), typeof(F), typeof(U))
    if cache.prep === nothing || cache.sig != sig
        cache.prep = DI.prepare_jacobian(f!, F, cache.backend, U)
        cache.sig  = sig
    end
    DI.jacobian!(f!, F, J, cache.prep, cache.backend, U)
    return J
end
