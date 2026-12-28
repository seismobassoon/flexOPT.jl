# 2.5-D Cartesian entries (medium invariant along y, point source): one wavenumber k = k_y at a time,
# written for famousEquation (dev/ first; to be moved into src/motorsOPT/famousEquations.jl on Nobu's OK).
# Not computed yet (Nobu, 20 Dec 2026: "pas besoin de calculer"): only checked to load.
#
# Convention (real, as the spherical entries with cos mφ / sin mφ; the 3-D field is ∫ dk over k ≥ 0):
#     u_x = U_x(x,z) cos ky,   u_y = U_y(x,z) sin ky,   u_z = U_z(x,z) cos ky,   p = P(x,z) cos ky.
# The 2-D plane is (x, z), stored in flexOPT's coordinates (x, y) (second coordinate = depth z).
# Strain coefficients (cos-type: xx, yy, zz, xz; sin-type: xy, yz):
#     e_xx = ∂xU_x, e_yy = k U_y, e_zz = ∂zU_z, 2e_xz = ∂zU_x + ∂xU_z, 2e_xy = ∂xU_y − k U_x, 2e_yz = ∂zU_y − k U_z
# momentum (cos, sin, cos coefficients):
#     ρ ∂t²U_x − [∂x S_xx + k S_xy + ∂z S_xz] = f_x
#     ρ ∂t²U_y − [∂x S_xy − k S_yy + ∂z S_yz] = f_y
#     ρ ∂t²U_z − [∂x S_xz + k S_yz + ∂z S_zz] = f_z
# This is symmetric (self-adjoint) for real k, as the full 3-D operator.
#
# Entries (one physics per entry):
#   2p5DcartesianAcoustic{Time,Freq}
#   2p5DcartesianElastic{Time,Freq}{SingleForce,MomentTensor}
#   2p5DcartesianAnelasticFreq{SingleForce,MomentTensor}      (complex moduli λ(ω), μ(ω): own entry)
#   2p5DcartesianViscoelasticTime{SingleForce,MomentTensor}   (memory variables at the operator level, as the
#                                                              validated spherical march: τ q̇ + q = K_Q u)

using Symbolics
using flexOPT: x, y, t, ∇₂, ∂t², usefulPartials
const _∂t1c = flexOPT.Differential(flexOPT.t)

"stress coefficients S of the convention above (isotropic λ, μ)"
function _stressCart25D(k, U, λ, μ)
    Ux, Uy, Uz = U
    ∂x_, ∂z_ = ∇₂[1], ∇₂[2]
    tr = ∂x_(Ux) + k * Uy + ∂z_(Uz)
    Sxx = λ * tr + 2μ * ∂x_(Ux)
    Syy = λ * tr + 2μ * k * Uy
    Szz = λ * tr + 2μ * ∂z_(Uz)
    Sxz = μ * (∂z_(Ux) + ∂x_(Uz))
    Sxy = μ * (∂x_(Uy) - k * Ux)
    Syz = μ * (∂z_(Uy) - k * Uz)
    return (; Sxx, Syy, Szz, Sxz, Sxy, Syz)
end

"−(∇·S) coefficients (cos, sin, cos): the positive operator K U"
function _divCart25D(k, S)
    ∂x_, ∂z_ = ∇₂[1], ∇₂[2]
    return (-(∂x_(S.Sxx) + k * S.Sxy + ∂z_(S.Sxz)),
            -(∂x_(S.Sxy) - k * S.Syy + ∂z_(S.Syz)),
            -(∂x_(S.Sxz) + k * S.Syz + ∂z_(S.Szz)))
end

"""
    cartesian25DEntry(; domain = :time | :freq, source = :singleForce | :momentTensor,
                      rheology = :elastic | :anelastic | :viscoelastic) -> famousEquation tuple

The wavenumber `k` is a scalar parameter of the entry (a material-like constant, like ω in frequency entries).
"""
function cartesian25DEntry(; domain::Symbol = :time, source::Symbol = :singleForce, rheology::Symbol = :elastic)
    rheology === :anelastic && domain !== :freq && error("anelastic (complex Q moduli) is a frequency-domain entry")
    rheology === :viscoelastic && domain !== :time && error("viscoelastic (memory variables) is a time-domain entry")
    @variables λ(x,y) μ(x,y) k
    if domain === :time
        @variables ρ(x,y) Ux(x,y,t) Uy(x,y,t) Uz(x,y,t)
        inertia = ρ; coordinates = (x, y, t); acc = u -> ∂t²(u)
    else
        @variables ρω²(x,y) Ux(x,y) Uy(x,y) Uz(x,y)           # ρω² stands for −ω² ρ (e^{iωt})
        inertia = ρω²; coordinates = (x, y); acc = identity
    end
    U = (Ux, Uy, Uz)
    div = _divCart25D(k, _stressCart25D(k, U, λ, μ))
    exprs = Tuple(inertia * acc(U[c]) + div[c] for c in 1:3)
    vars = (inertia, λ, μ, k)
    if rheology === :viscoelastic
        # ρ ü + (K + (c1 + Σ y_l) K_Q) u − Σ_l y_l q_l = f,  τ_l q̇_l + q_l = K_Q u  (λ, μ unrelaxed; λQ, μQ 1/Q-weighted)
        @variables λQ(x,y) μQ(x,y) τl yl Qx(x,y,t) Qy(x,y,t) Qz(x,y,t)
        Qm = (Qx, Qy, Qz)
        dQ = _divCart25D(k, _stressCart25D(k, U, λQ, μQ))
        exprs = (Tuple(exprs[c] - yl * Qm[c] for c in 1:3)...,
                 Tuple(τl * _∂t1c(Qm[c]) + Qm[c] - dQ[c] for c in 1:3)...)
        U = (U..., Qm...)
        vars = (vars..., λQ, μQ, τl, yl)
    end
    if source === :singleForce
        if domain === :time
            @variables fx(x,y,t) fy(x,y,t) fz(x,y,t)
        else
            @variables fx(x,y) fy(x,y) fz(x,y)
        end
        extexprs = (fx, fy, fz); extfields = extexprs; extvars = extexprs
    elseif source === :momentTensor
        # f = −∇·M with the moment density in the same convention (M_xx, M_yy, M_zz, M_xz cos-type; M_xy, M_yz sin-type)
        if domain === :time
            @variables Mxx(x,y,t) Myy(x,y,t) Mzz(x,y,t) Mxz(x,y,t) Mxy(x,y,t) Myz(x,y,t)
        else
            @variables Mxx(x,y) Myy(x,y) Mzz(x,y) Mxz(x,y) Mxy(x,y) Myz(x,y)
        end
        MS = (; Sxx = Mxx, Syy = Myy, Szz = Mzz, Sxz = Mxz, Sxy = Mxy, Syz = Myz)
        extexprs = Tuple(-d for d in _divCart25D(k, MS))
        extfields = (Mxx, Myy, Mzz, Mxz, Mxy, Myz); extvars = extfields
    else
        error("source = :singleForce or :momentTensor")
    end
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, U, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

"2.5-D Cartesian acoustic, p = P cos ky:  a ∂t²P − [∂x(b ∂xP) + ∂z(b ∂zP) − k² b P] = f  (a = 1/κ, b = 1/ρ)"
function cartesian25DAcousticEntry(; domain::Symbol = :time)
    @variables b(x,y) k
    ∂x_, ∂z_ = ∇₂[1], ∇₂[2]
    if domain === :time
        @variables a(x,y) P(x,y,t) f(x,y,t)
        exprs = a * ∂t²(P) - (∂x_(b * ∂x_(P)) + ∂z_(b * ∂z_(P))) + k^2 * b * P
        coordinates = (x, y, t)
    else
        @variables a(x,y) P(x,y) f(x,y)                        # here a stands for −ω²/κ
        exprs = a * P - (∂x_(b * ∂x_(P)) + ∂z_(b * ∂z_(P))) + k^2 * b * P
        coordinates = (x, y)
    end
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, P, (a, b, k), f, f, f, coordinates, ∂, ∂²
end

for (dom, D) in ((:time, "Time"), (:freq, "Freq")), (src, S) in ((:singleForce, "SingleForce"), (:momentTensor, "MomentTensor"))
    for (rh, R) in ((:elastic, "Elastic"), (:anelastic, "Anelastic"), (:viscoelastic, "Viscoelastic"))
        (rh === :anelastic && dom !== :freq) && continue
        (rh === :viscoelastic && dom !== :time) && continue
        name = Symbol("eq_2p5Dcartesian$(R)$(D)$(S)")
        @eval flexOPT.famousEquation(::Val{$(QuoteNode(name))}) = cartesian25DEntry(domain = $(QuoteNode(dom)),
            source = $(QuoteNode(src)), rheology = $(QuoteNode(rh)))
    end
end
for (dom, D) in ((:time, "Time"), (:freq, "Freq"))
    name = Symbol("eq_2p5DcartesianAcoustic$(D)")
    @eval flexOPT.famousEquation(::Val{$(QuoteNode(name))}) = cartesian25DAcousticEntry(domain = $(QuoteNode(dom)))
end

"names of the 2.5-D Cartesian entries"
cartesian25DNames() = vcat(["2p5DcartesianAcousticTime", "2p5DcartesianAcousticFreq"],
    ["2p5Dcartesian$(R)$(D)$(S)" for (R, D) in (("Elastic", "Time"), ("Elastic", "Freq"), ("Anelastic", "Freq"),
     ("Viscoelastic", "Time")) for S in ("SingleForce", "MomentTensor")])
