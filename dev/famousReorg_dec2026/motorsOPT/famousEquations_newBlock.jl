
# ===============================================================================================================
# Reorganisation of the gallery (DRAFT in dev/famousReorg_dec2026, 28 Dec 2026, N. Fuji's decisions of the day;
# appended by tools/makeMirror.jl to a copy of src/motorsOPT/famousEquations.jl -- not in src until his OK).
#
# Rules of the gallery:
#   R1 frequency domain: never ω (nor l, m, k) as a symbolic variable. The whole −ω² term (with iω damping, Q, ...)
#      is ONE complex material field, named <property>ω² (ρω², εω², ω²κ⁻¹) or m… / …ω²r² for geometric fields,
#      filled numerically for each ω; recipes stay affine in every field and independent of ω. Integers fixed by
#      the entry (2.5-D order m) are Julia constants; l and k are folded into fields (Nₗ, Mₗ, k²σ).
#   R2 sign: m u − ∇·(flux) + (zeroth-order terms) = F, in time (ρ ∂t²u − ∇·σ = F) and frequency (m = −ρω² + iωργ);
#      static problems are positive (−∇·(σ∇φ) = f).
#   R3 what depends on ω outside the mass term (interface coefficients, Q = P/ω coupling, water-column load) belongs
#      to the problem (famousProblems), as numerically filled interface fields, not to the entry.
#   R4 time domain: ρ, ∂t², ∂t; never ω.
# Names: <dim>[spherical|cartesian]<physics>[SH|PSV|TM]<Time|Freq|Static>[Iso|TI|VTI|Aniso][L<n>][SelfGravity]
#        <Homo|Hetero>[Force|SingleForce|MomentTensor|Explicit|Src][_m<m>]; every Hetero has a Homo (constant
#        materials: cheaper recipe, educational). Old names: aliases when the content is unchanged; FROZEN legacy
#        entries (unchanged content, old name) when the content changed (sign, ω): CMAME snapshots rely on them.
# ===============================================================================================================

# ---------------------------------------------------------------- generic Homo from a Hetero entry
"""
    homogenizedEntry(entry::Tuple) -> entry tuple

Replaces every material field of `vars` that depends on the coordinates (ρ(x,y), μ(x,y), ...) by a constant
symbol of the same name, as in the hand-written Homo entries (1DsismoTimeHomo: `@variables ρ μ`). Fields,
sources and coordinates are unchanged.
"""
function homogenizedEntry(entry::Tuple)
    exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂² = entry
    vs = vars isa Tuple ? vars : (vars,)
    sub = Dict{Any,Any}()
    newv = map(vs) do v
        v isa Num || return v
        u = Symbolics.unwrap(v)
        Symbolics.iscall(u) || return v
        op = Symbolics.operation(u)
        op isa Symbolics.BasicSymbolic || return v               # not a dependent variable (e.g. a product)
        c = Symbolics.variable(nameof(op))
        sub[v] = c
        return c
    end
    isempty(sub) && return entry
    S(e) = e isa Num ? Symbolics.substitute(e, sub) : e
    S(e::Tuple) = map(S, e)
    S(e::AbstractArray) = map(S, e)
    newvars = vars isa Tuple ? Tuple(newv) : newv[1]
    return (S(exprs), fields, newvars, extexprs, extfields, extvars, coordinates, ∂, ∂²)
end

# ---------------------------------------------------------------- Poisson, static, R2 sign
function famousEquation(::Val{:eq_1DpoissonStaticHetero})
    # PDE:  −∂x(κ ∂xT) = f
    @variables κ(x) T(x) f(x)
    exprs = -∂x(κ*∂x(T))
    coordinates = (x,)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, T, (κ,), f, f, f, coordinates, ∂, ∂²
end
function famousEquation(::Val{:eq_2DpoissonStaticHetero})
    # PDE:  −∇·(κ ∇T) = f
    @variables κ(x,y) T(x,y) f(x,y)
    exprs = -(∂x(κ*∂x(T)) + ∂y(κ*∂y(T)))
    coordinates = (x, y)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, T, (κ,), f, f, f, coordinates, ∂, ∂²
end
function famousEquation(::Val{:eq_3DpoissonStaticHetero})
    # PDE:  −∇·(κ ∇T) = f
    @variables κ(x,y,z) T(x,y,z) f(x,y,z)
    exprs = -(∂x(κ*∂x(T)) + ∂y(κ*∂y(T)) + ∂z(κ*∂z(T)))
    coordinates = (x, y, z)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, T, (κ,), f, f, f, coordinates, ∂, ∂²
end

# ---------------------------------------------------------------- acoustics (3-D, missing so far)
function famousEquation(::Val{:eq_3DacousticTimeHetero})
    # PDE:  κ⁻¹ ∂t²u − ∇·(ρ⁻¹ ∇u) = f
    @variables κ⁻¹(x,y,z) ρ⁻¹(x,y,z) u(x,y,z,t) f(x,y,z,t)
    exprs = κ⁻¹ * ∂t²(u) - (∇₃[1](ρ⁻¹ * ∇₃[1](u)) + ∇₃[2](ρ⁻¹ * ∇₃[2](u)) + ∇₃[3](ρ⁻¹ * ∇₃[3](u)))
    coordinates = (x, y, z, t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, u, (κ⁻¹, ρ⁻¹), f, f, f, coordinates, ∂, ∂²
end
function famousEquation(::Val{:eq_3DacousticFreqHetero})
    # PDE:  ω²κ⁻¹ p − ∇·(ρ⁻¹ ∇p) = f   (ω²κ⁻¹ stands for −ω²/κ, e^{iωt}; ρ⁻¹ may be complex, (1 + iη)/ρ)
    @variables ω²κ⁻¹(x,y,z) ρ⁻¹(x,y,z) p(x,y,z) f(x,y,z)
    exprs = ω²κ⁻¹ * p - (∇₃[1](ρ⁻¹ * ∇₃[1](p)) + ∇₃[2](ρ⁻¹ * ∇₃[2](p)) + ∇₃[3](ρ⁻¹ * ∇₃[3](p)))
    coordinates = (x, y, z)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, p, (ω²κ⁻¹, ρ⁻¹), f, f, f, coordinates, ∂, ∂²
end

# ---------------------------------------------------------------- SH, frequency, R1 + R2
function famousEquation(::Val{:eq_1DelasticSHFreqHetero})
    # PDE:  ρω² u − ∂x(μ ∂xu) = f   (ρω² stands for −ρω² + iωργ; = −(legacy 1DsismoFreqHetero) with ρω² = −ρω²)
    @variables ρω²(x) μ(x) u(x) f(x)
    exprs = ρω² * u - ∂x(μ * ∂x(u))
    coordinates = (x,)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, u, (ρω², μ), f, f, 1, coordinates, ∂, ∂²
end
function famousEquation(::Val{:eq_1DelasticSHFreqHomo})
    # PDE:  ρω² u − μ ∂x²u = f   (constant ρω², μ; = −(legacy 1DsismoFreqHomo) with ρω² = −ρω²)
    @variables ρω² μ u(x) f(x)
    exprs = ρω² * u - μ * ∂x²(u)
    coordinates = (x,)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, u, (ρω², μ), f, f, f, coordinates, ∂, ∂²
end
function famousEquation(::Val{:eq_2DelasticSHFreqHetero})
    # PDE:  ρω² u − ∇·(μ ∇u) = f   (divergence form; legacy 2DsismoSHFreq was ρω²u + μΔu)
    @variables ρω²(x,y) μ(x,y) u(x,y) f(x,y)
    exprs = ρω² * u - (∂x(μ * ∂x(u)) + ∂y(μ * ∂y(u)))
    coordinates = (x, y)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, u, (ρω², μ), f, f, 1, coordinates, ∂, ∂²
end

# ---------------------------------------------------------------- resistivity, static, R2 sign (decision 2)
function famousEquation(::Val{:eq_3DresistivityStaticHetero})
    # PDE:  −∇·(σ ∇φ) = f    (= −(legacy 3DresistivityERT): pass f = +I δ where the legacy entry took −I δ)
    @variables σ(x,y,z) φ(x,y,z) f(x,y,z)
    exprs = -(∂x(σ*∂x(φ)) + ∂y(σ*∂y(φ)) + ∂z(σ*∂z(φ)))
    coordinates = (x, y, z)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, φ, σ, f, f, f, coordinates, ∂, ∂²
end
function famousEquation(::Val{:eq_2p5DresistivityStaticHetero})
    # PDE:  −∇·(σ ∇φ̃) + k²σ φ̃ = f   (one strike wavenumber k, k²σ one field; = −(legacy 2p5DresistivityERT))
    @variables σ(x,z) φ(x,z) f(x,z) k²σ(x,z)
    exprs = -(∂x(σ*∂x(φ)) + ∂z(σ*∂z(φ))) + k²σ*φ
    coordinates = (x, z)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, φ, (σ, k²σ), f, f, f, coordinates, ∂, ∂²
end

# ---------------------------------------------------------------- 1-D spherical (from dev/spherical1Delastic), R1 + R2
# Fields absorb r and l (see dev/spherical1Delastic/lib/sphericalTI_SH.jl): one recipe for every l and every ω.
# Each entry is −(the dev entry) with ω²ρr² → ρω²r² (stands for −ω²ρr²); the source term keeps its name, so the
# right-hand-side recipe is the same and the physical source is passed with the opposite sign.
function famousEquation(::Val{:eq_1DsphericalElasticSHFreqTIHetero})
    # PDE:  ρω²r² W − ∂x(Lr² ∂xW) + ∂x(Lr W) − Lr ∂xW + Nₗ W = fr²     (x = r, Nₗ = L + (Λ−2)N)
    @variables W(x) ρω²r²(x) Lr²(x) Lr(x) Nₗ(x) fr²(x)
    exprs = -∂x(Lr² * ∂x(W)) + ∂x(Lr * W) - Lr * ∂x(W) + ρω²r² * W + Nₗ * W
    coordinates = (x,)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, W, (ρω²r², Lr², Lr, Nₗ), fr², fr², fr², coordinates, ∂, ∂²
end
function famousEquation(::Val{:eq_1DsphericalElasticSHFreqTIHeteroSrc})
    # same operator, source  fr² − ∂x(gr²)  (point force + moment-like flux; only the rhs recipe Γ is used)
    @variables W(x) ρω²r²(x) Lr²(x) Lr(x) Nₗ(x) fr²(x) gr²(x)
    exprs = -∂x(Lr² * ∂x(W)) + ∂x(Lr * W) - Lr * ∂x(W) + ρω²r² * W + Nₗ * W
    coordinates = (x,)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, W, (ρω²r², Lr², Lr, Nₗ), fr² - ∂x(gr²), (fr², gr²), fr², coordinates, ∂, ∂²
end
function famousEquation(::Val{:eq_1DsphericalElasticPSVFreqTIHetero})
    # PDE: −(dev 1DsphericalPSV_TI_Freq), ω²ρr² → ρω²r²
    @variables U(x) V(x) ρω²r²(x) Cr²(x) Fr(x) Lr²(x) Lr(x) kFr(x) kLr(x)
    @variables mUU(x) mVV(x) mUV(x) fUr²(x) fVr²(x)
    eqU = ∂x(Cr² * ∂x(U)) + ∂x(2 * Fr * U) - ∂x(kFr * V) - 2 * Fr * ∂x(U) -
          kLr * ∂x(V) - ρω²r² * U + mUU * U + mUV * V
    eqV = ∂x(Lr² * ∂x(V)) - ∂x(Lr * V) + ∂x(kLr * U) + kFr * ∂x(U) + Lr * ∂x(V) -
          ρω²r² * V + mVV * V + mUV * U
    exprs = (-eqU, -eqV)
    ext = (fUr², fVr²)
    coordinates = (x,)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, (U, V), (ρω²r², Cr², Fr, Lr², Lr, kFr, kLr, mUU, mVV, mUV), ext, ext, ext, coordinates, ∂, ∂²
end
function famousEquation(::Val{:eq_1DsphericalAcousticFreqHetero})
    # PDE:  −∂x(Pr² ∂x q) + κω²r² q + Mₗ q = g    (q = P/ω of Geller & Ohminato 1994; κω²r² stands for −ω²r²/λ,
    #       Pr² = r²/ρ, Mₗ = Λ/ρ; the ω of the solid-fluid coupling goes to the interface, R3)
    @variables qf(x) Pr²(x) κω²r²(x) Mₗ(x) gr²(x)
    exprs = -∂x(Pr² * ∂x(qf)) + κω²r² * qf + Mₗ * qf
    coordinates = (x,)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, qf, (Pr², κω²r², Mₗ), gr², gr², gr², coordinates, ∂, ∂²
end

# ---------------------------------------------------------------- 2.5-D acoustic frequency (from dev spherical25DSystem.jl)
"2.5-D acoustic frequency entry (Komatitsch potential): as χ − ∂s(bs ∂s χ) − ∂z(bs ∂z χ) + m² bi χ = f, as = −ω² s/κ"
function spherical25DAcousticFreqEntry(m::Integer)
    @variables as(x,y) bs(x,y) bi(x,y) χ(x,y) f(x,y)
    ∂s, ∂z = ∇₂[1], ∇₂[2]
    exprs = as * χ - (∂s(bs * ∂s(χ)) + ∂z(bs * ∂z(χ))) + m^2 * bi * χ
    coordinates = (x, y)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, χ, (as, bs, bi), f, f, f, coordinates, ∂, ∂²
end

# ---------------------------------------------------------------- registration of the 2.5-D entries (from dev), new names
for m in 0:2, (dom, D) in ((:time, "Time"), (:freq, "Freq")),
        (src, S) in ((:singleForce, "SingleForce"), (:momentTensor, "MomentTensor")),
        (rh, R) in ((:elastic, "Elastic"), (:anelastic, "Anelastic"), (:viscoelastic, "Viscoelastic"))
    (rh === :anelastic && dom !== :freq) && continue
    (rh === :viscoelastic && dom !== :time) && continue
    name = Symbol("eq_2p5Dspherical$(R)$(D)IsoHetero$(S)_m$(m)")
    @eval famousEquation(::Val{$(QuoteNode(name))}) = spherical25DEntry($m; domain = $(QuoteNode(dom)),
        source = $(QuoteNode(src)), rheology = $(QuoteNode(rh)))
end
for m in 0:2
    @eval famousEquation(::Val{$(QuoteNode(Symbol("eq_2p5DsphericalAcousticTimeHetero_m$(m)")))}) = spherical25DAcousticEntry($m)
    @eval famousEquation(::Val{$(QuoteNode(Symbol("eq_2p5DsphericalAcousticFreqHetero_m$(m)")))}) = spherical25DAcousticFreqEntry($m)
    for (dom, D) in ((:time, "Time"), (:freq, "Freq"))
        @eval famousEquation(::Val{$(QuoteNode(Symbol("eq_2p5DsphericalElastic$(D)TIHeteroSingleForce_m$(m)")))}) =
            spherical25DAnisoEntry($m; domain = $(QuoteNode(dom)))
    end
end
for (dom, D) in ((:time, "Time"), (:freq, "Freq")),
        (src, S) in ((:singleForce, "SingleForce"), (:momentTensor, "MomentTensor")),
        (rh, R) in ((:elastic, "Elastic"), (:anelastic, "Anelastic"), (:viscoelastic, "Viscoelastic"))
    (rh === :anelastic && dom !== :freq) && continue
    (rh === :viscoelastic && dom !== :time) && continue
    @eval famousEquation(::Val{$(QuoteNode(Symbol("eq_2p5Dcartesian$(R)$(D)IsoHetero$(S)")))}) =
        cartesian25DEntry(domain = $(QuoteNode(dom)), source = $(QuoteNode(src)), rheology = $(QuoteNode(rh)))
end
for (dom, D) in ((:time, "Time"), (:freq, "Freq"))
    @eval famousEquation(::Val{$(QuoteNode(Symbol("eq_2p5DcartesianAcoustic$(D)Hetero")))}) =
        cartesian25DAcousticEntry(domain = $(QuoteNode(dom)))
end

# ---------------------------------------------------------------- Homo for every Hetero (decision 1)
# Built by homogenizedEntry; the hand-written Homo entries above (renamed) are kept where they exist.
const _homoFromHetero = [
    "1DpoissonStaticHetero", "2DpoissonStaticHetero", "3DpoissonStaticHetero",
    "2DgroundwaterTimeHetero",
    "2DacousticTimeHetero", "3DacousticTimeVpHetero", "3DacousticTimeHetero", "2DacousticFreqHetero", "3DacousticFreqHetero",
    "2DelasticSHFreqHetero",
    "2DelasticPSVTimeIsoHetero", "2DelasticPSVTimeIsoHeteroSingleForce", "3DelasticTimeIsoHeteroMomentTensor",
    "3DelasticTimeIsoHetero",   # 3DelasticTimeAnisoHomo: from the anisotropic block (f596d7d)
    "2DelasticPSVFreqIsoHetero", "3DelasticFreqIsoHetero", "3DelasticStaticIsoHetero", "2DelasticPSVFreqIsoSelfGravityHetero",
    "3DresistivityStaticHetero", "2p5DresistivityStaticHetero", "2DradarTMTimeHetero", "2DradarTMFreqHetero",
    "2p5DcartesianElasticTimeIsoHeteroSingleForce", "2p5DcartesianElasticFreqIsoHeteroSingleForce",
    "2p5DcartesianAcousticTimeHetero", "2p5DcartesianAcousticFreqHetero"]
for h in _homoFromHetero
    homo = replace(h, r"Hetero" => "Homo"; count = 1)
    @eval famousEquation(::Val{$(QuoteNode(Symbol("eq_" * homo)))}) =
        homogenizedEntry(famousEquation(Val($(QuoteNode(Symbol("eq_" * h))))))
end
# No spherical Homo (N. Fuji's answer relayed 28 Dec 2026): the r², r weights stay fields, the recipe would not be cheaper.

# ---------------------------------------------------------------- aliases: old name → new name (content unchanged)
const famousEquationAliases = Dict(
    "2Dgoundwater" => "2DgroundwaterTimeHetero",
    "2DacousticHomoTime" => "2DacousticTimeVpHomo",
    "2DacousticTime" => "2DacousticTimeVpHetero",
    "2DacousticVarDensityTime" => "2DacousticTimeHetero",
    "3DacousticTime" => "3DacousticTimeVpHetero",
    "2DacousticFreq" => "2DacousticFreqHetero",
    "1DsismoTimeHomo" => "1DelasticSHTimeHomo",
    "1DsismoTime" => "1DelasticSHTimeHetero",
    "2DsismoTimeIsoHomo" => "2DelasticPSVTimeIsoHomoMomentTensor",
    "2DsismoTimeIsoHetero" => "2DelasticPSVTimeIsoHeteroMomentTensor",
    "2DsismoTimeIsoHeteroForce" => "2DelasticPSVTimeIsoHetero",
    "2DsismoTimeIsoHeteroSingleForce" => "2DelasticPSVTimeIsoHeteroSingleForce",
    "2DsismoTimeIsoHeteroSingleForceExplicit" => "2DelasticPSVTimeIsoHeteroSingleForceExplicit",
    "3DsismoTimeIso" => "3DelasticTimeIsoHeteroMomentTensor",
    "3DsismoTimeIsoHeteroForce" => "3DelasticTimeIsoHetero",
    "3DsismoTimeAnisoHetero" => "3DelasticTimeAnisoHetero",
    "2DsismoFreqIsoHetero" => "2DelasticPSVFreqIsoHetero",
    "3DsismoFreqIsoHetero" => "3DelasticFreqIsoHetero",
    "3DelastostaticIsoHetero" => "3DelasticStaticIsoHetero",
    "2DsismoFreqSelfGravity" => "2DelasticPSVFreqIsoSelfGravityHetero",
    "2DrayleighBenardLinear" => "2DrayleighBenardTimeLinearHomo",
    "2DradarTMTime" => "2DradarTMTimeHetero",
    "2DradarTMFreq" => "2DradarTMFreqHetero")
# dev names of the 2.5-D entries (registered from dev/spherical25D_dec2026 until now)
for m in 0:2
    for D in ("Time", "Freq"), S in ("SingleForce", "MomentTensor"), R in ("Elastic", "Anelastic", "Viscoelastic")
        (R == "Anelastic" && D != "Freq") && continue
        (R == "Viscoelastic" && D != "Time") && continue
        famousEquationAliases["2p5Dspherical$(R)$(D)$(S)_m$(m)"] = "2p5Dspherical$(R)$(D)IsoHetero$(S)_m$(m)"
    end
    famousEquationAliases["2p5DsphericalAcousticTime_m$(m)"] = "2p5DsphericalAcousticTimeHetero_m$(m)"
    famousEquationAliases["2p5DsphericalAcousticFreq_m$(m)"] = "2p5DsphericalAcousticFreqHetero_m$(m)"
    for D in ("Time", "Freq")
        famousEquationAliases["2p5DsphericalAnisoElastic$(D)SingleForce_m$(m)"] = "2p5DsphericalElastic$(D)TIHeteroSingleForce_m$(m)"
    end
end
for D in ("Time", "Freq"), S in ("SingleForce", "MomentTensor"), R in ("Elastic", "Anelastic", "Viscoelastic")
    (R == "Anelastic" && D != "Freq") && continue
    (R == "Viscoelastic" && D != "Time") && continue
    famousEquationAliases["2p5Dcartesian$(R)$(D)$(S)"] = "2p5Dcartesian$(R)$(D)IsoHetero$(S)"
end
for D in ("Time", "Freq")
    famousEquationAliases["2p5DcartesianAcoustic$(D)"] = "2p5DcartesianAcoustic$(D)Hetero"
end
# both spellings dispatch: famousEquations("old") and famousEquation(Val(:eq_old)) give the new entry
for (old, new) in famousEquationAliases
    hasmethod(famousEquation, Tuple{Val{Symbol("eq_" * old)}}) && continue    # a frozen legacy entry wins
    @eval famousEquation(::Val{$(QuoteNode(Symbol("eq_" * old)))}) = famousEquation(Val($(QuoteNode(Symbol("eq_" * new)))))
end

# Frozen legacy entries (content changed in the new name; kept for CMAME and existing scripts, do not edit):
#   1DpoissonHomo, 1DpoissonHetero, 2DpoissonHomo, 2DpoissonHetero      → …poissonStatic… (R2 sign)
#   1DsismoFreqHomo, 1DsismoFreqHetero, 2DsismoSHFreq                    → …elasticSHFreq… (R1 + R2)
#   3DresistivityERT, 2p5DresistivityERT                                 → …resistivityStatic… (R2 sign)
const famousEquationsFrozenLegacy = Dict(
    "1DpoissonHomo" => "1DpoissonStaticHomo", "1DpoissonHetero" => "1DpoissonStaticHetero",
    "2DpoissonHomo" => "2DpoissonStaticHomo", "2DpoissonHetero" => "2DpoissonStaticHetero",
    "1DsismoFreqHomo" => "1DelasticSHFreqHomo", "1DsismoFreqHetero" => "1DelasticSHFreqHetero",
    "2DsismoSHFreq" => "2DelasticSHFreqHetero",
    "3DresistivityERT" => "3DresistivityStaticHetero", "2p5DresistivityERT" => "2p5DresistivityStaticHetero")

# ---------------------------------------------------------------- 1-D spherical P-SV with self-gravitation (step A5)
# From dev/pegs_dec2026/lib/selfGravSphere.jl (SNREI, per degree l; its weak form K = ω²T + H + G + C + P):
#   old-sign rows (as dev 1DsphericalPSV_TI_Freq, "= −f"):
#     U: [P-SV U row] + gUU U + kgr V − ρr² ∂xP,     gUU = −ρ(4πGρ r² − 4 g r),  kgr = −k ρ g r
#     V: [P-SV V row] + kgr U − kρr P,               kρr = k ρ r
#     P: ∂x(Gr² ∂xP) − GΛ P + ∂x(ρr² U) − kρr V,     Gr² = r²/(4πG), GΛ = Λ/(4πG)
#   the entry is −(these rows) with ω²ρr² → ρω²r² (R1, R2). The exterior condition P ∝ r^−(l+1) is the surface
#   term −(l+1) a P(a)/(4πG) (with the natural flux): a boundary of the problem (1DsphereSelfGravity), not the entry.
function famousEquation(::Val{:eq_1DsphericalElasticPSVFreqIsoSelfGravityHetero})
    @variables U(x) V(x) P(x) ρω²r²(x) Cr²(x) Fr(x) Lr²(x) Lr(x) kFr(x) kLr(x)
    @variables mUU(x) mVV(x) mUV(x) gUU(x) kgr(x) ρr²(x) kρr(x) Gr²(x) GΛ(x) fUr²(x) fVr²(x) fPr²(x)
    eqU = ∂x(Cr² * ∂x(U)) + ∂x(2 * Fr * U) - ∂x(kFr * V) - 2 * Fr * ∂x(U) -
          kLr * ∂x(V) - ρω²r² * U + mUU * U + mUV * V + gUU * U + kgr * V - ρr² * ∂x(P)
    eqV = ∂x(Lr² * ∂x(V)) - ∂x(Lr * V) + ∂x(kLr * U) + kFr * ∂x(U) + Lr * ∂x(V) -
          ρω²r² * V + mVV * V + mUV * U + kgr * U - kρr * P
    eqP = ∂x(Gr² * ∂x(P)) - GΛ * P + ∂x(ρr² * U) - kρr * V
    exprs = (-eqU, -eqV, -eqP)
    ext = (fUr², fVr², fPr²)
    coordinates = (x,)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, (U, V, P), (ρω²r², Cr², Fr, Lr², Lr, kFr, kLr, mUU, mVV, mUV, gUU, kgr, ρr², kρr, Gr², GΛ),
        ext, ext, ext, coordinates, ∂, ∂²
end
