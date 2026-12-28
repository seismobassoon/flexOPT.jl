# dev/spherical25D_dec2026/lib/spherical25DEquations.jl
#
# DRAFT (not in src/): famousEquations-style entries for 2.5-D elastic waves in a spherical Earth, AxiSEM-like.
# The source sits on the symmetry axis; the meridian half-plane (s ≥ 0, z) is meshed and the field is a sum of
# azimuthal orders,  u(s, φ, z) = Σ_m [ U_s^m(s,z) cos mφ,  U_φ^m(s,z) sin mφ,  U_z^m(s,z) cos mφ ]  (cylindrical
# components; the sin/cos partner of each order is the same problem with φ → φ + π/2m). With this real convention
# ∂φ becomes ±m and every equation is real.
#
# Coordinates: s ≡ x (distance to the axis), z ≡ y (along the axis), so the gallery helpers (∇₂ = [∂x; ∂y],
# usefulPartials) apply unchanged.
#
# Strain of one order (cos part: ss, φφ, zz, sz; sin part: sφ, φz):
#   ε_ss = ∂s U_s,  ε_φφ = (U_s + m U_φ)/s,  ε_zz = ∂z U_z,  2ε_sz = ∂z U_s + ∂s U_z,
#   2ε_sφ = ∂s U_φ − (m U_s + U_φ)/s,       2ε_φz = ∂z U_φ − m U_z / s.
# Momentum, multiplied by s (weak form with the measure s ds dz, symmetric):
#   s ρ ∂t²U_s = ∂s(s σ_ss) + ∂z(s σ_sz) + m σ_sφ − σ_φφ + s f_s
#   s ρ ∂t²U_φ = ∂s(s σ_sφ) + ∂z(s σ_φz) − m σ_φφ + σ_sφ + s f_φ
#   s ρ ∂t²U_z = ∂s(s σ_sz) + ∂z(s σ_zz) + m σ_φz + s f_z
# Recipe coefficients must be affine in each material field, so the isotropic moduli enter as SEVEN fields:
#   ρs = s ρ,  λs = s λ,  μs = s μ,  λ1 = λ,  μ1 = μ,  λi = λ / s,  μi = μ / s
# (frequency domain: ms = −ω² s ρ replaces ρs, as m = −ρω² in the 2-D entries). Then
#   s σ_ss = (λs + 2μs) ∂s U_s + λs ∂z U_z + λ1 (U_s + m U_φ)
#   s σ_zz = λs ∂s U_s + (λs + 2μs) ∂z U_z + λ1 (U_s + m U_φ)
#   s σ_sz = μs (∂z U_s + ∂s U_z)
#   s σ_sφ = μs ∂s U_φ − μ1 (m U_s + U_φ)
#   s σ_φz = μs ∂z U_φ − μ1 m U_z
#     σ_φφ = λ1 (∂s U_s + ∂z U_z) + (λi + 2μi)(U_s + m U_φ)
#     σ_sφ = μ1 ∂s U_φ − μi (m U_s + U_φ)
#     σ_φz = μ1 ∂z U_φ − μi m U_z
#
# Conditions on the axis s = 0 (regularity of the Cartesian field), by order:
#   m = 0:  U_s = 0, U_φ = 0          (∂s U_z = 0 is natural: the weight s vanishes)
#   m = 1:  U_z = 0, U_s + U_φ = 0    (u_x = U_s cos²φ − U_φ sin²φ independent of φ)
#   m ≥ 2:  U_s = U_φ = U_z = 0
# Sources on the axis at depth z_s:
#   single force:  F_z → m = 0 (U_z);  F_x (horizontal) → m = 1
#   moment tensor: M_zz, M_xx + M_yy → m = 0;  M_xz, M_yz → m = 1;  M_xx − M_yy, M_xy → m = 2
#   (weak form: the source term is M : ε(w)* at the source point, i.e. the same strain operator as the stiffness,
#    so the moment-tensor entries carry the six cylindrical components of M as external fields).
# Boundaries: free surface and CMB / ICB cut on their exact circles of the half-plane with src/cutCells
# ghostBoundaries (σ·n = 0; u–χ in the outer core: the χ equation is the 2.5-D acoustic one below, coupling
# −ρ_f ∮ w χ̈ n and −c_f² ∮ q u·n with the extra weight s in the line integrals).
#
# Entries (Nobu's rule: one physics per entry, chosen freely):
#   2p5DsphericalElasticTimeSingleForce_m{0,1}      2p5DsphericalElasticTimeMomentTensor_m{0,1,2}
#   2p5DsphericalElasticFreqSingleForce_m{0,1}      2p5DsphericalElasticFreqMomentTensor_m{0,1,2}
#   2p5DsphericalAnelasticFreq…  (same operator, complex moduli λ(ω), μ(ω) from Q(r): its own entry)
#   2p5DsphericalViscoelasticTime…  (memory variables, standard linear solids; DRAFT, untested)
#   2p5DsphericalAcousticTime_m{m}  (χ of the outer core)
# Couplings, selectable (famousCouplingSets in src): solid alone | solid + fluid | solid + fluid + air.

using Symbolics
using flexOPT: x, y, t, ∇₂, ∂t², usefulPartials
const ∂t1 = flexOPT.Differential(flexOPT.t)          # first time derivative (memory variables)

"strain-like combinations of one order m (U = (Us, Uφ, Uz), moduli fields as in the header)"
function _sigma25D(m, U, λs, μs, λ1, μ1, λi, μi)
    Us, Uφ, Uz = U
    ∂s, ∂z = ∇₂[1], ∇₂[2]
    hoop = Us + m * Uφ
    sσss = (λs + 2μs) * ∂s(Us) + λs * ∂z(Uz) + λ1 * hoop
    sσzz = λs * ∂s(Us) + (λs + 2μs) * ∂z(Uz) + λ1 * hoop
    sσsz = μs * (∂z(Us) + ∂s(Uz))
    sσsφ = μs * ∂s(Uφ) - μ1 * (m * Us + Uφ)
    sσφz = μs * ∂z(Uφ) - μ1 * m * Uz
    σφφ = λ1 * (∂s(Us) + ∂z(Uz)) + (λi + 2μi) * hoop
    σsφ = μ1 * ∂s(Uφ) - μi * (m * Us + Uφ)
    σφz = μ1 * ∂z(Uφ) - μi * m * Uz
    return (; sσss, sσzz, sσsz, sσsφ, sσφz, σφφ, σsφ, σφz)
end

"−(divergence part) of the s-weighted momentum equation (the operator applied to U, positive definite part)"
function _divergence25D(m, σ)
    ∂s, ∂z = ∇₂[1], ∇₂[2]
    return (-(∂s(σ.sσss) + ∂z(σ.sσsz) + m * σ.σsφ - σ.σφφ),
            -(∂s(σ.sσsφ) + ∂z(σ.sσφz) - m * σ.σφφ + σ.σsφ),
            -(∂s(σ.sσsz) + ∂z(σ.sσzz) + m * σ.σφz))
end

"""
    spherical25DEntry(m; domain = :time | :freq, source = :singleForce | :momentTensor,
                      rheology = :elastic | :anelastic | :viscoelastic) -> famousEquation tuple

`m` is the azimuthal order (integer constant in the coefficients). :anelastic (frequency only) has the same
operator with complex moduli fields; :viscoelastic (time only) is the draft with memory variables (see below).
"""
function spherical25DEntry(m::Integer; domain::Symbol = :time, source::Symbol = :singleForce,
                           rheology::Symbol = :elastic)
    rheology === :anelastic && domain !== :freq && error("anelastic (complex Q moduli) is a frequency-domain entry")
    rheology === :viscoelastic && domain !== :time && error("viscoelastic (memory variables) is a time-domain entry")

    @variables λs(x,y) μs(x,y) λ1(x,y) μ1(x,y) λi(x,y) μi(x,y)
    if domain === :time
        @variables ρs(x,y) Us(x,y,t) Uφ(x,y,t) Uz(x,y,t)
        inertia = ρs; U = (Us, Uφ, Uz)
        coordinates = (x, y, t)
    else
        @variables ms(x,y) Us(x,y) Uφ(x,y) Uz(x,y)            # ms = −ω² s ρ
        inertia = ms; U = (Us, Uφ, Uz)
        coordinates = (x, y)
    end
    acc = domain === :time ? (u -> ∂t²(u)) : identity
    σ = _sigma25D(m, U, λs, μs, λ1, μ1, λi, μi)
    div = _divergence25D(m, σ)
    exprs = Tuple(inertia * acc(U[c]) + div[c] for c in 1:3)
    vars = (inertia, λs, μs, λ1, μ1, λi, μi)
    if rheology === :viscoelastic
        # Standard linear solids at the OPERATOR level (validated 20 Dec 2026, visco_vs_1D.jl: 2.5-D time vs 2.5-D
        # frequency 0.005 at T ≈ 30 s). With KQ = the stiffness operator of the 1/Q-weighted moduli (tipsv split:
        # κ-parts with Qκ, μ-parts with Qμ) and the SLS fit g(ω) = c1 + Σ_l y_l iωτ_l/(1 + iωτ_l) of the constant-Q
        # law a(ω) = (2/π) ln(ω/2π) + i:
        #     ρ ü + (K + (c1 + Σ y_l) KQ) u − Σ_l y_l q_l = f,      τ_l q̇_l + q_l = KQ u,
        # i.e. K(ω) = K + g(ω) KQ in the frequency domain (the anelastic entry). Fields here: λs … μi = UNRELAXED
        # moduli (K + (c1 + Σ y) KQ), λQs … μQi = the 1/Q-weighted moduli, one mechanism (Qs, Qφ, Qz) with its
        # weight yl and time τl (L mechanisms: L copies of the memory unknowns, same KQ; the march of
        # visco_vs_1D.jl shares KQ u between them and uses Crank–Nicolson for q_l).
        @variables λQs(x,y) μQs(x,y) λQ1(x,y) μQ1(x,y) λQi(x,y) μQi(x,y) τl yl Qs(x,y,t) Qφ(x,y,t) Qz(x,y,t)
        Qm = (Qs, Qφ, Qz)
        dQ = _divergence25D(m, _sigma25D(m, U, λQs, μQs, λQ1, μQ1, λQi, μQi))        # KQ u (positive operator)
        exprs = (Tuple(exprs[c] - yl * Qm[c] for c in 1:3)...,                         # momentum
                 Tuple(τl * ∂t1(Qm[c]) + Qm[c] - dQ[c] for c in 1:3)...)                 # memory evolution
        U = (U..., Qm...)
        vars = (vars..., λQs, μQs, λQ1, μQ1, λQi, μQi, τl, yl)
    end
    if source === :singleForce
        if domain === :time
            @variables fs(x,y,t) fφ(x,y,t) fz(x,y,t)           # s-weighted force density (s f)
        else
            @variables fs(x,y) fφ(x,y) fz(x,y)
        end
        extexprs = (fs, fφ, fz); extfields = extexprs; extvars = extexprs
    elseif source === :momentTensor
        # moment-density fields (s-weighted, cylindrical components of one order); the source term is the same
        # strain operator as the stiffness: −div(M) with M in place of σ
        if domain === :time
            @variables Mss(x,y,t) Mzz(x,y,t) Msz(x,y,t) Msφ(x,y,t) Mφz(x,y,t) Mφφ(x,y,t) Ms1(x,y,t) Mφz1(x,y,t)
        else
            @variables Mss(x,y) Mzz(x,y) Msz(x,y) Msφ(x,y) Mφz(x,y) Mφφ(x,y) Ms1(x,y) Mφz1(x,y)
        end
        Mσ = (; sσss = Mss, sσzz = Mzz, sσsz = Msz, sσsφ = Msφ, sσφz = Mφz, σφφ = Mφφ, σsφ = Ms1, σφz = Mφz1)
        extexprs = Tuple(-d for d in _divergence25D(m, Mσ))
        extfields = (Mss, Mzz, Msz, Msφ, Mφz, Mφφ, Ms1, Mφz1); extvars = extfields
    else
        error("source = :singleForce or :momentTensor")
    end
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, U, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

"2.5-D acoustic (displacement potential χ of the outer core), s-weighted:  s ρ/κ ∂t²χ − [∂s(s ρ ∂sχ) + ∂z(s ρ ∂zχ) − m² ρ/s χ]"
function spherical25DAcousticEntry(m::Integer)

    @variables as(x,y) bs(x,y) bi(x,y) χ(x,y,t) f(x,y,t)        # as = s ρ/κ, bs = s ρ, bi = ρ/s
    ∂s, ∂z = ∇₂[1], ∇₂[2]
    exprs = as * ∂t²(χ) - (∂s(bs * ∂s(χ)) + ∂z(bs * ∂z(χ))) + m^2 * bi * χ
    coordinates = (x, y, t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, χ, (as, bs, bi), f, f, f, coordinates, ∂, ∂²
end

"axis conditions of order m: list of (component, condition) for the nodes at s = 0"
axisConditions25D(m::Integer) = m == 0 ? [(:Us, "= 0"), (:Uφ, "= 0")] :
                               m == 1 ? [(:Uz, "= 0"), (:Us_plus_Uφ, "= 0")] :
                                        [(:Us, "= 0"), (:Uφ, "= 0"), (:Uz, "= 0")]

"orders excited by each source on the axis"
sourceOrders25D(source::Symbol) = source === :singleForce ? (0, 1) : (0, 1, 2)

# Registration into flexOPT's famousEquation dispatch from dev (no src change), names as in the header.
for m in 0:2, (dom, D) in ((:time, "Time"), (:freq, "Freq")), (src, S) in ((:singleForce, "SingleForce"), (:momentTensor, "MomentTensor"))
    # m = 2 single-force entries kept: no point force excites m = 2, but the operator (built from this entry with the
    # right-hand side assembled apart, e.g. momentRHS25D) is the one of order 2
    for (rh, R) in ((:elastic, "Elastic"), (:anelastic, "Anelastic"), (:viscoelastic, "Viscoelastic"))
        (rh === :anelastic && dom !== :freq) && continue
        (rh === :viscoelastic && dom !== :time) && continue
        name = Symbol("eq_2p5Dspherical$(R)$(D)$(S)_m$(m)")
        @eval flexOPT.famousEquation(::Val{$(QuoteNode(name))}) = spherical25DEntry($m; domain = $(QuoteNode(dom)),
            source = $(QuoteNode(src)), rheology = $(QuoteNode(rh)))
    end
end
for m in 0:2
    name = Symbol("eq_2p5DsphericalAcousticTime_m$(m)")
    @eval flexOPT.famousEquation(::Val{$(QuoteNode(name))}) = spherical25DAcousticEntry($m)
end

# ---------------------------------------------------------------------------------------------------------------
# Anisotropic entry: any elastic tensor with the meridian plane as a mirror (monoclinic, 13 constants in the
# (s, z, φ) frame). Radial transverse isotropy (PREM: A, C, F, L, N about r̂) is of this kind once rotated by the
# colatitude θ in the (s, z) plane: ss, zz, φφ, sz couple among themselves (10 constants), sφ, φz among
# themselves (3); nothing couples the two groups. Voigt-like indices: 1 = ss, 2 = zz, 3 = φφ, 4 = sz (engineering
# strain γ_sz), 5 = sφ, 6 = φz. With e1 = ∂sU_s, e2 = ∂zU_z, e4 = ∂zU_s + ∂sU_z, hoop = U_s + m U_φ (= s ε_φφ),
#   γ5 = ∂sU_φ − (m U_s + U_φ)/s,  γ6 = ∂zU_φ − m U_z/s:
#   s σ_I = Σ_{K=1,2,4} (s C_IK) e_K + C_I3 hoop                          (I = 1, 2, 4)
#     σ_φφ = Σ_{K=1,2,4} C_3K e_K + (C_33/s) hoop
#   s σ_5 = sC55 ∂sU_φ + sC56 ∂zU_φ − C55 (m U_s + U_φ) − C56 m U_z       (and 5 ↔ 6)
#     σ_5 = C55 ∂sU_φ + C56 ∂zU_φ − (C55/s)(m U_s + U_φ) − (C56/s) m U_z (and 5 ↔ 6)
# so the recipe sees 19 affine stiffness fields (+ the inertia field):
#   sC11 sC12 sC14 sC22 sC24 sC44 | C13 C23 C43 | Ci33 | sC55 sC56 sC66 | C55 C56 C66 | Ci55 Ci56 Ci66
# Isotropic check: C11 = C22 = C33 = λ+2μ, C12 = C13 = C23 = λ, C44 = C55 = C66 = μ, the others 0 → _sigma25D.

const ANISO25D_FIELDS = (:sC11, :sC12, :sC14, :sC22, :sC24, :sC44, :C13, :C23, :C43, :Ci33,
                         :sC55, :sC56, :sC66, :C55, :C56, :C66, :Ci55, :Ci56, :Ci66)

function _sigma25DAniso(m, U, c)
    Us, Uφ, Uz = U
    ∂s, ∂z = ∇₂[1], ∇₂[2]
    e1, e2, e4 = ∂s(Us), ∂z(Uz), ∂z(Us) + ∂s(Uz)
    hoop = Us + m * Uφ
    h5, h6 = m * Us + Uφ, m * Uz
    sσss = c.sC11 * e1 + c.sC12 * e2 + c.sC14 * e4 + c.C13 * hoop
    sσzz = c.sC12 * e1 + c.sC22 * e2 + c.sC24 * e4 + c.C23 * hoop
    sσsz = c.sC14 * e1 + c.sC24 * e2 + c.sC44 * e4 + c.C43 * hoop
    σφφ = c.C13 * e1 + c.C23 * e2 + c.C43 * e4 + c.Ci33 * hoop
    sσsφ = c.sC55 * ∂s(Uφ) + c.sC56 * ∂z(Uφ) - c.C55 * h5 - c.C56 * h6
    sσφz = c.sC56 * ∂s(Uφ) + c.sC66 * ∂z(Uφ) - c.C56 * h5 - c.C66 * h6
    σsφ = c.C55 * ∂s(Uφ) + c.C56 * ∂z(Uφ) - c.Ci55 * h5 - c.Ci56 * h6
    σφz = c.C56 * ∂s(Uφ) + c.C66 * ∂z(Uφ) - c.Ci56 * h5 - c.Ci66 * h6
    return (; sσss, sσzz, sσsz, sσsφ, sσφz, σφφ, σsφ, σφz)
end

"2.5-D anisotropic (meridian-mirror tensor, e.g. radial TI) single-force entry of order m, :time or :freq"
function spherical25DAnisoEntry(m::Integer; domain::Symbol = :freq)
    cs = [only(@variables $n(x, y)) for n in ANISO25D_FIELDS]
    c = NamedTuple{ANISO25D_FIELDS}(Tuple(cs))
    if domain === :time
        @variables ρs(x,y) Us(x,y,t) Uφ(x,y,t) Uz(x,y,t) fs(x,y,t) fφ(x,y,t) fz(x,y,t)
        inertia = ρs; coordinates = (x, y, t); acc = u -> ∂t²(u)
    else
        @variables ms(x,y) Us(x,y) Uφ(x,y) Uz(x,y) fs(x,y) fφ(x,y) fz(x,y)
        inertia = ms; coordinates = (x, y); acc = identity
    end
    U = (Us, Uφ, Uz)
    div = _divergence25D(m, _sigma25DAniso(m, U, c))
    exprs = Tuple(inertia * acc(U[k]) + div[k] for k in 1:3)
    ext = (fs, fφ, fz)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, U, (inertia, cs...), ext, ext, ext, coordinates, ∂, ∂²
end
for m in 0:2, (dom, D) in ((:time, "Time"), (:freq, "Freq"))
    name = Symbol("eq_2p5DsphericalAnisoElastic$(D)SingleForce_m$(m)")
    @eval flexOPT.famousEquation(::Val{$(QuoteNode(name))}) = spherical25DAnisoEntry($m; domain = $(QuoteNode(dom)))
end

"""
    tiTensor25D(A, C, F, L, N, θ) -> NamedTuple (C11 C12 C13 C14 C22 C23 C24 C33 C34 C44 C55 C56 C66)

Radial-TI tensor (Love's A, C, F, L, N about r̂ = (sin θ, cos θ) in the (s, z) plane) in the (s, z, φ) frame,
Voigt-like indices 1 = ss, 2 = zz, 3 = φφ, 4 = sz, 5 = sφ, 6 = φz.
"""
function tiTensor25D(A, C, F, L, N, θ)
    # local basis: 1 = r̂, 2 = θ̂, 3 = φ̂ ; TI about 1
    Cl = zeros(3, 3, 3, 3)
    setsym!(i, j, k, l, v) = for (a, b) in ((i, j), (j, i)), (c, d) in ((k, l), (l, k))
        Cl[a, b, c, d] = v; Cl[c, d, a, b] = v
    end
    setsym!(1, 1, 1, 1, C); setsym!(2, 2, 2, 2, A); setsym!(3, 3, 3, 3, A)
    setsym!(2, 2, 3, 3, A - 2N); setsym!(1, 1, 2, 2, F); setsym!(1, 1, 3, 3, F)
    setsym!(1, 2, 1, 2, L); setsym!(1, 3, 1, 3, L); setsym!(2, 3, 2, 3, N)
    # Q[i, a] = (frame axis i) · (local axis a); frame: 1 = s, 2 = z, 3 = φ
    Q = [sin(θ) cos(θ) 0.0; cos(θ) -sin(θ) 0.0; 0.0 0.0 1.0]
    Cg(i, j, k, l) = sum(Q[i, a] * Q[j, b] * Q[k, c] * Q[l, d] * Cl[a, b, c, d] for a in 1:3, b in 1:3, c in 1:3, d in 1:3)
    v = Dict(1 => (1, 1), 2 => (2, 2), 3 => (3, 3), 4 => (1, 2), 5 => (1, 3), 6 => (2, 3))
    V(I, K) = Cg(v[I]..., v[K]...)
    return (C11 = V(1, 1), C12 = V(1, 2), C13 = V(1, 3), C14 = V(1, 4), C22 = V(2, 2), C23 = V(2, 3), C24 = V(2, 4),
            C33 = V(3, 3), C34 = V(3, 4), C44 = V(4, 4), C55 = V(5, 5), C56 = V(5, 6), C66 = V(6, 6),
            C15 = V(1, 5), C45 = V(4, 5))                              # last two must vanish (check)
end
