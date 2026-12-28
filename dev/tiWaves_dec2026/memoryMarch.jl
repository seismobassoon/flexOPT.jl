"""
    memoryMarch(lin, ncomp, rates, Nt; sourceFull, corrections=2)

Explicit march of a viscoelastic gallery entry (fields u, w¹, …, w^L; rates = ω_l Δt) without the
large implicit system. The memory rows are M[w^l₊(1+x/2) - 2w^l + w^l₋(1-x/2) - x/2 (u₊ - u₋)] = 0,
the same mass stencil M everywhere (uniform rates), i.e. at every node the trapezoidal rule
    w^l₊ = α w^l + β (u₊ + u),   α = (1-x/2)/(1+x/2), β = (x/2)/(1+x/2).
w^l₊ is eliminated from the momentum rows: the system left has the size of the elastic one and goes
through the usual lumped predictor + corrections (src: prepareLumpedFuturePredictor, 1-3 fields).
Returns u at every step, (nodes, components, step).
"""
function memoryMarch(lin, ncomp, rates, Nt; sourceFull, corrections=2, start=:extrapolated)
    np, nf, L = lin.NpointsSpace, lin.NField, length(rates)
    nf == ncomp * (1 + L) || error("fields do not match the number of mechanisms")
    rows = [(p - 1) * nf + c for p in 1:np for c in 1:ncomp]
    A = lin.A_unknown[rows, :]; K = lin.L_known[rows, :]; R = lin.R_force[rows, :]
    cols(l) = (l * ncomp * np + 1):((l + 1) * ncomp * np)          # field block l (0: u)
    N = ncomp * np
    α = [(1 - r / 2) / (1 + r / 2) for r in rates]; β = [(r / 2) / (1 + r / 2) for r in rates]
    Aw = [A[:, cols(l)] for l in 1:L]
    S = A[:, cols(0)] + sum(β[l] * Aw[l] for l in 1:L)
    known(l, τ) = K[:, (τ - 1) * nf * np .+ cols(l)]
    Ko = [known(l, 1) for l in 0:L]; Kn = [known(l, 2) for l in 0:L]   # levels n-1 and n
    P = flexOPT.prepareLumpedFuturePredictor(S, (; NpointsSpace=np, NField=ncomp))
    uo, un, up = zeros(N), zeros(N), zeros(N)
    wo = [zeros(N) for _ in 1:L]; wn = [zeros(N) for _ in 1:L]
    b, r, δ = zeros(N), zeros(N), zeros(N)
    out = zeros(np, ncomp, Nt + 1)
    for step in 1:Nt
        mul!(b, R, vec(@view sourceFull[:, :, step:step+2]))
        mul!(b, Ko[1], uo, -1.0, 1.0); mul!(b, Kn[1], un, -1.0, 1.0)
        for l in 1:L
            mul!(b, Ko[l+1], wo[l], -1.0, 1.0); mul!(b, Kn[l+1], wn[l], -1.0, 1.0)
            r .= α[l] .* wn[l] .+ β[l] .* un
            mul!(b, Aw[l], r, -1.0, 1.0)
        end
        start === :extrapolated ? (up .= 2 .* un .- uo) : flexOPT.applyLumpedFuturePredictor!(up, P, b)
        for _ in 1:corrections
            r .= b; mul!(r, S, up, -1.0, 1.0)
            flexOPT.applyLumpedFuturePredictor!(δ, P, r); up .+= δ
        end
        for l in 1:L
            wo[l] .= wn[l]; wn[l] .= α[l] .* wn[l] .+ β[l] .* (up .+ un)
        end
        uo .= un; un .= up
        out[:, :, step+1] .= reshape(un, np, ncomp)
    end
    return out
end
