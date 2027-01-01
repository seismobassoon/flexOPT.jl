# Implicit Euler step by Newton (line search) or Picard; the Jacobian routine is an argument.
function step!(h, hold, Ks, p, dt, J, pos, jac!; tol=1e-10, maxit=60, linesearch=true)
    N = length(h); R = zeros(N); K = zeros(N); d = zeros(N); trial = similar(h)
    residual!(R, h, hold, Ks, K, d, p, dt); r0 = r = norm(R, Inf)
    for it in 1:maxit
        r <= tol && return it - 1
        jac!(J, pos, h, hold, Ks, p, dt)
        δ = J \ R; s = 1.0; rnew = Inf
        while true
            trial .= h .- s .* δ
            residual!(R, trial, hold, Ks, K, d, p, dt); rnew = norm(R, Inf)
            (!linesearch || rnew < r || s < 1 / 64) && break
            s /= 2
        end
        h .= trial; r = rnew
    end
    error("no convergence: |R| = $r after $maxit iterations (start $r0)")
end
const jacHand! = (a...) -> jacobianTables!(a..., dθ_hand, dKr_hand)
const jacTablesEnzyme! = (a...) -> jacobianTables!(a..., dθ_enzyme, dKr_enzyme)
const jacPicard! = (a...) -> jacobianTables!(a..., dθ_hand, dKr_hand; newton=false)
const jacLocalEnzyme! = (a...) -> jacobianLocal!(a..., gradEnzyme)
const jacLocalForwardDiff! = (a...) -> jacobianLocal!(a..., gradForwardDiff)

"March nt steps; returns all the heads (needed by the adjoint) and the number of iterations."
function march(h0, Ks, p, dt, nt, J, pos, jac!; kw...)
    H = Matrix{Float64}(undef, length(h0), nt + 1); H[:, 1] = h0; h = copy(h0); its = 0
    for n in 1:nt
        its += step!(h, view(H, :, n), Ks, p, dt, J, pos, jac!; kw...); H[:, n + 1] = h
    end
    return H, its
end

"""
Gradient of misfit = ½ Σ (h[sensor, n] - data)² with respect to log Ks. Adjoint in time written by hand (one transposed
solve per step, same sparse matrix as Newton); the products λᵀ∂R/∂h_old and λᵀ∂R/∂Ks come from Enzyme (reverse mode on residual!).
"""
function gradientAdjoint(H, data, sensors, Ks, p, dt, J, pos, jac!)
    N, nt = size(H, 1), size(H, 2) - 1
    gK = zeros(N); ghold = zeros(N); λ = zeros(N)
    R = zeros(N); K = zeros(N); dK = zeros(N); d = zeros(N); dd = zeros(N); seed = zeros(N)
    for n in nt:-1:1
        rhs = -ghold                                   # -(∂R_{n+1}/∂h_n)ᵀ λ_{n+1}
        for (k, i) in pairs(sensors); rhs[i] -= H[i, n + 1] - data[k, n]; end
        h = H[:, n + 1]; hold = H[:, n]
        jac!(J, pos, h, hold, Ks, p, dt)
        λ .= transpose(lu(J)) \ rhs
        fill!(ghold, 0.0); seed .= λ; fill!(dK, 0.0); fill!(dd, 0.0)
        Enzyme.autodiff(Enzyme.Reverse, residual!, Enzyme.Const, Enzyme.Duplicated(R, seed), Enzyme.Const(h),
            Enzyme.Duplicated(hold, ghold), Enzyme.Duplicated(Ks, gK), Enzyme.Duplicated(K, dK), Enzyme.Duplicated(d, dd),
            Enzyme.Const(p), Enzyme.Const(dt))
    end
    return gK .* Ks
end
misfit(H, data, sensors) = sum(abs2, H[sensors, 2:end] .- data) / 2
