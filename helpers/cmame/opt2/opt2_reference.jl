# helpers/cmame/opt2/opt2_reference.jl  (Claude-authored, 16 Dec 2026; does not modify src/)
#
# Independent exact-rational implementation of the 1-D OPT principle used to
#   (i)  cross-check the recipes of makeOPTsemiSymbolic (exactRational, Δ = 1), and
#   (ii) build the variant flexOPT cannot produce without a src/ change: OPT2 with the
#        hat test function centred on the MIDPOINT μ = ν + 1/2 of the 2-point stencil.
#
# Stencil offsets o = (o_1 < … < o_P) relative to the row node ν (Δ = 1). Field u and
# coefficient a are reconstructed by the Lagrange polynomials of degree P-1 on o (this is
# the supplementaryOrder = 0 reconstruction; products are integrated exactly). Test
# functions:
#   :box               indicator of [o_1, o_P], strong form   (flexOPT "FD", orderB = -1)
#   (:hat, c, clip)    hat of half width 1 centred on c; clip = true integrates only over
#                      [o_1, o_P] (flexOPT convention); clip = false integrates over the
#                      whole support, the reconstruction being extrapolated outside.
# Natural weak form for the hat: ∫W (a u)' → -∫W' a u (boundary terms dropped, as in
# flexOPT's :natural_weak; they vanish anyway for an unclipped hat).
#
# Output tensors (exact):  Dm[m,k] coefficient of u_m a_k in the flux-derivative term,
#                          M[m,k]  coefficient of u_m a_k in ∫W a u (mass),
#                          G[m]    coefficient of f_m in ∫W f.

const Q = Rational{BigInt}

pmul(a, b) = (c = zeros(Q, length(a) + length(b) - 1);
    for i in eachindex(a), j in eachindex(b); c[i+j-1] += a[i] * b[j]; end; c)
pder(a) = length(a) == 1 ? Q[0] : [Q(i - 1) * a[i] for i in 2:length(a)]
pint(a, l, r) = sum(a[i] * (Q(r)^i - Q(l)^i) / i for i in eachindex(a))
padd(a, b) = (n = max(length(a), length(b)); [get(a, i, Q(0)) + get(b, i, Q(0)) for i in 1:n])
pscale(a, s) = Q(s) .* a

function lagrange(o)
    P = length(o)
    V = [Q(o[i])^(j - 1) for i in 1:P, j in 1:P]
    C = inv(V)                       # columns: coefficients of L_j
    return [C[:, j] for j in 1:P]
end

"segments (l, r, W polynomial) of the test function"
function test_segments(o, W)
    if W === :box
        return [(Q(o[1]), Q(o[end]), Q[1])]
    end
    _, c, clip = W
    c = Q(c)
    segs = [(c - 1, c, Q[1 - c, 1]), (c, c + 1, Q[1 + c, -1])]
    clip || return segs
    lo, hi = Q(o[1]), Q(o[end])
    return [(max(l, lo), min(r, hi), w) for (l, r, w) in segs if min(r, hi) > max(l, lo)]
end

function reference_recipe(o, W)
    L = lagrange(o); P = length(o)
    segs = test_segments(o, W)
    weak = W !== :box
    Dm = zeros(Q, P, P); M = zeros(Q, P, P); G = zeros(Q, P)
    for m in 1:P
        G[m] = sum(pint(pmul(w, L[m]), l, r) for (l, r, w) in segs)
        for k in 1:P
            au = pmul(L[k], L[m])
            M[m, k] = sum(pint(pmul(w, au), l, r) for (l, r, w) in segs)
            Dm[m, k] = weak ? -sum(pint(pmul(pder(w), au), l, r) for (l, r, w) in segs) :
                               sum(pint(pmul(w, pder(au)), l, r) for (l, r, w) in segs)
        end
    end
    return (; o=collect(o), Dm, M, G)
end
