# 




using Symbolics, LinearAlgebra, Tullio


# famousEquation: we should also need to think how to treat equations with variable division


@doc raw"""
    famousEquations(name)

This is just a gallery of well-known PDEs and model construction methods to test.

you can call your coordinates (locally cartesian) as much as you want but time should be called t not T not τ!!!
# this is important because timeMarching scheme mode should be detected by that!

# Examples
```julia-repl
julia>  famousEquations("1Dacceleration")
```
"""

function famousEquations(name::AbstractString) 
    exprs,fields,vars,extexprs,extfields,extvars,coordinates,∂,∂²=famousEquation(Val(Symbol("eq_"*name)))
    # `(x)` is just `x` in Julia, whereas `(x,)` is a one-element tuple.
    # Several historical 1-D gallery entries use the former spelling.  Keep
    # their public definitions working, but present one uniform coordinate
    # container to the operator-construction code.
    coordinates = coordinates isa Tuple ? coordinates : (coordinates,)
    equationCharacteristics=(exprs=exprs, fields=fields, vars=vars, coordinates=coordinates, ∂=∂, ∂²=∂²)
    equationCharacteristicsForce=(exprs=extexprs, fields=extfields, vars=extvars, coordinates=coordinates, ∂=∂, ∂²=∂²)

    return equationCharacteristics,equationCharacteristicsForce
end


# Conventions of the gallery (ménage of 20 Dec 2026, with N. Fuji's OK): material fields in Greek or by their
# physical name (ρ, λ, μ, κ, σ, ε, ν, Vp, κ⁻¹, ρ⁻¹; frequency-domain mass terms ρω², εω², ω²κ⁻¹ stand for the whole
# −ω² term, written once per entry), sources f (single force), F (body force) or M (moment tensor); time is t.
# Material fields are matched by POSITION in `vars`, so names do not change any recipe.


# ---------------------------------------------------------------------------
# Elementary tests
# ---------------------------------------------------------------------------

function famousEquation(::Val{:eq_1Dacceleration})
    # PDE:  ü = 0
     @variables u(t) ω
    exprs =∂t²(u)
    vars = ω
    fields = u
    extexprs=0
    extfields=0
    extvars=nothing
    coordinates =(t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_1Dlaplacian})
    # PDE:  ∂x²u = 0
    @variables u(x)
    expr = ∂x²(u)
    exprs = expr
    fields = u
    vars = 1
    extexprs=0
    extfields=0
    extvars=nothing
    coordinates =(x)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_highSchoolProblem})
    # PDE:  m Ẍ₂ = m g,  Ẋ₁ = v_h  (projectile)
    @variables (X(t))[1:2] g m vh
    
    exprs= m*∂t²(X[2]) - m*g , ∂t(X[1])-vh
    fields = X[1], X[2]
    vars = g, m, vh

    extexprs = 0
    extfields = 0
    extvars = extfields

    coordinates =(t)

    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end


# ---------------------------------------------------------------------------
# Potential / diffusion (Poisson, heat, groundwater)
# ---------------------------------------------------------------------------

function famousEquation(::Val{:eq_1DpoissonHetero})
    # PDE:  ∂x(κ ∂xT) = f
     # 1D Poisson hetero
    @variables κ(x) T(x) f(x)
    expr = ∂x(κ*∂x(T))

    exprs = mySimplify(expr)
    vars = κ
    fields = T

    extexprs=f
    extfields=f
    extvars=f
    coordinates =(x)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_1DpoissonHomo})
    # PDE:  κ ∂x²T = f  (κ constant)
     # 1D Poisson hetero
    @variables κ T(x) f(x)
    expr = ∂x(κ*∂x(T))

    exprs = mySimplify(expr)
    vars = κ
    fields = T

    extexprs=f
    extfields=f
    extvars=f
    coordinates =(x)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_2DpoissonHomo})
    # PDE:  κ ΔT = f  (κ constant)
    # 2D Poisson homo

    @variables κ T(x,y) f(x,y)
    expr = ∂x²(κ*T)+∂y²(κ*T)

    exprs = expr
    vars = κ

    fields = T

    extexprs=f
    extfields=f
    extvars=nothing
    coordinates =(x,y)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_2DpoissonHetero})
    # PDE:  c ∇·(κ ∇T) = f
    # 2D Poisson hetero

    @variables κ(x,y) T(x,y)  f(x,y) c
    expr = c*(∂x(κ*∂x(T))+∂y(κ*∂y(T)))
    exprs = mySimplify(expr)
    vars = κ, c
    exts=0
    fields = T

    extexprs=f
    extfields=f
    extvars=f

    coordinates =(x,y)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_2DgroundwaterTimeHetero})
    # PDE:  Richards equation, Picard-linearised: c_s ∂t h_p − ∇·(λ(h_p^k) (∇h_p + e_z)) = f
    @variables hₚ(x,z,t) hₚᵏ(x,z) f(x,z,t)
    @variables cₛ Λ c₁ γ

    λh = ifelse(
        hₚᵏ <= 0,
        0,
        ifelse(hₚᵏ < 1 / c₁, (c₁ * hₚᵏ)^γ, 1),
    )

    # ∇hₚ + e_z = (∂x(hₚ), ∂z(hₚ) + 1)
    flux_x = λh * Λ * ∂x(hₚ)
    flux_z = λh * Λ * (∂z(hₚ) + 1)

    exprs = cₛ * ∂t(hₚ) - (
        ∂x(flux_x) +
        ∂z(flux_z)
    )

    fields = hₚ
    # hₚᵏ is the spatial state from the preceding Picard iteration.  The
    # numerical operator freezes λ(hₚᵏ), while hₚ remains the solved field.
    vars = (cₛ, Λ, c₁, γ, hₚᵏ)

    # Keep a space-time forcing field for the OPT recipe.
    # Give it a zero-valued numerical array for the source-free case.
    extexprs = f
    extfields = f
    extvars = f

    coordinates = (x, z, t)
    ∂, ∂² = usefulPartials(coordinates)

    return exprs, fields, vars,
           extexprs, extfields, extvars,
           coordinates, ∂, ∂²
end


# ---------------------------------------------------------------------------
# Acoustic waves
# ---------------------------------------------------------------------------

function famousEquation(::Val{:eq_2DacousticTimeVpHetero})
    # PDE:  ∂t²u − Vp² Δu = f
    # 2D wave equation with single force source
    @variables Vp(x,y)  u(x,y,t) f(x,y,t)
    
    exprs =  ∂t²(u)- Vp^2 *(∂x²(u) + ∂y²(u))
    fields= u
    vars = Vp

    extexprs = f
    extfields = f
    extvars = f
    coordinates =(x,y,t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_2DacousticTimeVpHomo})
    # PDE:  ∂t²u − Vp² Δu = f  (Vp constant)
    # 2D wave equation with double couple source
    @variables Vp  u(x,y,t) f(x,y,t)
    
    exprs =  ∂t²(u)- Vp^2 *(∂x²(u) + ∂y²(u))
    fields=u
    vars = Vp

    extexprs = f
    extfields = f
    extvars = f
    coordinates =(x,y,t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_2DacousticTimeHetero})
    # PDE:  κ⁻¹ ∂t²u − ∇·(ρ⁻¹ ∇u) = f
    # 2-D acoustic waves with variable density, time domain (added 2026-12-20 with Nobuaki Fuji's OK):
    #     κ⁻¹ ∂t²u − ∇·(ρ⁻¹ ∇u) = f
    # pressure form: u = p, κ⁻¹ = 1/κ, ρ⁻¹ = 1/ρ; displacement-potential form (u_f = ∇χ, p = −ρ ∂t²χ, as in
    # the fluid core of dev/new_Paul_models surface = :ghost): u = χ, κ⁻¹ = ρ/κ, ρ⁻¹ = ρ — the weak form is then
    # symmetric and its boundary flux ρ⁻¹ ∂χ/∂n = ρ u·n pairs with the solid traction (famousBoundaryConditions
    # "fluidSolidUChi2D"). Unlike 2DacousticTime (∂t²u − v² Δu) the operator is in divergence form.
    @variables κ⁻¹(x,y) ρ⁻¹(x,y) u(x,y,t) f(x,y,t)
    exprs = κ⁻¹ * ∂t²(u) - (∇₂[1](ρ⁻¹ * ∇₂[1](u)) + ∇₂[2](ρ⁻¹ * ∇₂[2](u)))
    fields = u
    vars = (κ⁻¹, ρ⁻¹)
    extexprs = f
    extfields = f
    extvars = f
    coordinates = (x, y, t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_3DacousticTimeVpHetero})
    # PDE:  ∂t²u − Vp² Δu = f
    # 3D wave equation with single force source
    @variables Vp(x,y,z)  u(x,y,z,t) f(x,y,z,t)
    
    exprs =  ∂t²(u)- Vp^2 *(∂x²(u) + ∂y²(u)+∂z²(u))
    fields= u
    vars = Vp

    extexprs = f
    extfields = f
    extvars = f
    coordinates =(x,y,z,t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_2DacousticFreqHetero})
    # PDE:  ω²κ⁻¹ p − ∇·(ρ⁻¹ ∇p) = f   (ω²κ⁻¹ stands for −ω²/κ, e^{iωt})
    # 2-D acoustic Helmholtz equation with variable density (e^{iωt}; added 2026-12-20 with Nobuaki Fuji'f OK),
    # the air of the flute (dev/geodynamica_dec2026):
    #     ω²κ⁻¹ p − ∇·(ρ⁻¹ ∇p) = f,   ω²κ⁻¹ = −ω²/(ρ c²),  ρ⁻¹ = (1 + iη)/ρ  (η: loss factor)
    # ω²κ⁻¹ and ρ⁻¹ are single (complex) material fields: recipe coefficients must be affine in each field.
    @variables ω²κ⁻¹(x,y) ρ⁻¹(x,y) p(x,y) f(x,y)
    exprs = ω²κ⁻¹ * p - (∇₂[1](ρ⁻¹ * ∇₂[1](p)) + ∇₂[2](ρ⁻¹ * ∇₂[2](p)))
    fields = p
    vars = (ω²κ⁻¹, ρ⁻¹)
    extexprs = f
    extfields = f
    extvars = f
    coordinates = (x, y)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end


# ---------------------------------------------------------------------------
# Elastic waves, time domain
# ---------------------------------------------------------------------------

function famousEquation(::Val{:eq_1DelasticSHTimeHetero})
    # PDE:  ρ ∂t²u − ∂x(μ ∂xu) = f  (SH)
    # 1D SH in time problem
        
    @variables ρ(x) μ(x) u(x,t) f(x,t) 
    expr = ρ*∂t²(u)- ∂x(μ*∂x(u)) # scalar PDE(s) to be solved


    exprs = expr
    vars = ρ, μ
    fields = u # for the moment we need to put like ux uy uz to distinguish different components

    extexprs=f
    extfields=f
    extvars=f

    coordinates =(x,t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_1DelasticSHTimeHomo})
    # PDE:  ρ ∂t²u − μ ∂x²u = f  (SH, constant ρ, μ)
    # 1D SH in time problem
        
    @variables ρ μ u(x,t) f(x,t) 
    expr = ρ*∂t²(u)- ∂x(μ*∂x(u)) # scalar PDE(s) to be solved


    exprs = expr
    vars = ρ, μ
    fields = u # for the moment we need to put like ux uy uz to distinguish different components

    extexprs=f
    extfields=f
    extvars=f

    coordinates =(x,t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_2DelasticPSVTimeIsoHomoMomentTensor})
    # PDE:  ρ ∂t²u − ∇·(C:∇u) = ∇·M  (P-SV, constant ρ, λ, μ)
    # 2D wave equation with double couple source
    @variables ρ (C)[1:2,1:2,1:2,1:2] u(x,y,t)[1:2] (M(x,y,t))[1:2,1:2]
    @variables λ μ
    δ=Matrix(I, 2, 2) # Kronecker's delta
    @tullio C[i,j,k,l] := λ * δ[i,j]*δ[k,l]+μ*(δ[i,k]*δ[j,l]+δ[i,l]*δ[j,k])
    @tullio traction[i] := ∇₂[j](C[i,j,k,l]*∇₂[l](u[k]))
    @tullio derivMoment[i] := ∇₂[j](M[i,j])

    exprs = ρ* ∂t²(u[1]) - traction[1], ρ* ∂t²(u[2]) - traction[2]
    fields=u[1], u[2]
    vars = ρ, λ, μ

    extexprs = derivMoment[1], derivMoment[2]
    extfields = M[1,1], M[1,2], M[2,1], M[2,2]
    extvars = M[1,1], M[1,2], M[2,1], M[2,2]
    coordinates =(x,y,t)

    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_2DelasticPSVTimeIsoHeteroMomentTensor})
    # PDE:  ρ ∂t²u − ∇·(C:∇u) = ∇·M  (P-SV)
    # 2D wave equation with double couple source
    @variables ρ(x,y) (C(x,y))[1:2,1:2,1:2,1:2] u(x,y,t)[1:2] (M(x,y,t))[1:2,1:2]
    @variables λ(x,y) μ(x,y)
    δ=Matrix(I, 2, 2) # Kronecker's delta
    @tullio C[i,j,k,l] := λ * δ[i,j]*δ[k,l]+μ*(δ[i,k]*δ[j,l]+δ[i,l]*δ[j,k])
    @tullio traction[i] := ∇₂[j](C[i,j,k,l]*∇₂[l](u[k]))
    @tullio derivMoment[i] := ∇₂[j](M[i,j])

    exprs = ρ* ∂t²(u[1]) - traction[1], ρ* ∂t²(u[2]) - traction[2]

    fields=u[1], u[2]
    vars = ρ, λ, μ

    extexprs = derivMoment[1], derivMoment[2]
    extfields = M[1,1], M[1,2], M[2,1], M[2,2]
    extvars = M[1,1], M[1,2], M[2,1], M[2,2]
    coordinates =(x,y,t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_2DelasticPSVTimeIsoHetero})
    # PDE:  ρ ∂t²u − ∇·(C:∇u) = F  (P-SV, isotropic C(λ, μ))
    @variables ρ(x,y) (C(x,y))[1:2,1:2,1:2,1:2] u(x,y,t)[1:2] F(x,y,t)[1:2]
    @variables λ(x,y) μ(x,y)

    δ = Matrix(I, 2, 2)
    @tullio C[i,j,k,l] := λ * δ[i,j]*δ[k,l] + μ*(δ[i,k]*δ[j,l] + δ[i,l]*δ[j,k])
    @tullio traction[i] := ∇₂[j](C[i,j,k,l] * ∇₂[l](u[k]))

    exprs = ρ * ∂t²(u[1]) - traction[1],
            ρ * ∂t²(u[2]) - traction[2]

    fields = u[1], u[2]
    vars = ρ, λ, μ

    extexprs = F[1], F[2]
    extfields = F[1], F[2]
    extvars = F[1], F[2]

    coordinates = (x,y,t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_2DelasticPSVTimeIsoHeteroSingleForce})
    # PDE:  ρ ∂t²u − ∇·(C:∇u) = f  (P-SV)
    # 2D heterogeneous elastic wave equation with a Cartesian body force.
    @variables ρ(x,y) (C(x,y))[1:2,1:2,1:2,1:2] u(x,y,t)[1:2] (f(x,y,t))[1:2]
    @variables λ(x,y) μ(x,y)
    δ=Matrix(I, 2, 2) # Kronecker's delta
    @tullio C[i,j,k,l] := λ * δ[i,j]*δ[k,l]+μ*(δ[i,k]*δ[j,l]+δ[i,l]*δ[j,k])
    @tullio traction[i] := ∇₂[j](C[i,j,k,l]*∇₂[l](u[k]))
    exprs = ρ* ∂t²(u[1]) - traction[1], ρ* ∂t²(u[2]) - traction[2]

    fields=u[1], u[2]
    vars = ρ, λ, μ

    extexprs = f[1], f[2]
    extfields = f[1], f[2]
    extvars = f[1], f[2]
    coordinates =(x,y,t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

"""
Explicit component form of the heterogeneous 2-D isotropic elastic equation.

This is mathematically identical to `eq_2DsismoTimeIsoHeteroSingleForce`, but
deliberately avoids the fourth-order elasticity tensor and `@tullio`.  It is
useful for auditing the semi-symbolic OPT recipe because every λ and μ term is
visible before `bigαFinder` constructs equation (54)'s material/field coupling.
The coordinate named `y` is the notebook's vertical `z` coordinate.
"""
function famousEquation(::Val{:eq_2DelasticPSVTimeIsoHeteroSingleForceExplicit})
    # PDE:  ρ ∂t²u − ∇·σ = f  (P-SV, σ written out)
    @variables ρ(x,y) λ(x,y) μ(x,y)
    @variables u(x,y,t)[1:2] f(x,y,t)[1:2]

    ux, uz = u[1], u[2]

    # ∇·σ in plane strain, written without implicit tensor contraction:
    # σxx = (λ+2μ)∂x ux + λ∂y uz
    # σxy = μ(∂y ux + ∂x uz)
    # σyy = λ∂x ux + (λ+2μ)∂y uz
    traction_x =
        ∂x((λ + 2μ) * ∂x(ux) + λ * ∂y(uz)) +
        ∂y(μ * (∂y(ux) + ∂x(uz)))
    traction_z =
        ∂x(μ * (∂y(ux) + ∂x(uz))) +
        ∂y(λ * ∂x(ux) + (λ + 2μ) * ∂y(uz))

    exprs = (
        ρ * ∂t²(ux) - traction_x,
        ρ * ∂t²(uz) - traction_z,
    )
    fields = (ux, uz)
    vars = (ρ, λ, μ)
    extexprs = (f[1], f[2])
    extfields = (f[1], f[2])
    extvars = (f[1], f[2])
    coordinates = (x, y, t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars,
        coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_3DelasticTimeIsoHeteroMomentTensor})
    # PDE:  ρ ∂t²u − ∇·(C:∇u) = ∇·M
    # 3D isotropic elastic wave equation with a time-dependent moment tensor.
    # M must depend on t: otherwise a three-point temporal recipe receives a
    # one-point force axis and cannot construct its temporal B-spline family.
    @variables ρ(x,y,z) (C(x,y,z))[1:3,1:3,1:3,1:3] u(x,y,z,t)[1:3] (M(x,y,z,t))[1:3,1:3]
    @variables λ(x,y,z) μ(x,y,z)
    δ=Matrix(I, 3, 3) # Kronecker's delta
    @tullio C[i,j,k,l] := λ * δ[i,j]*δ[k,l]+μ*(δ[i,k]*δ[j,l]+δ[i,l]*δ[j,k])
    
    @tullio traction[i] := ∇₃[j](C[i,j,k,l]*∇₃[l](u[k]))
    @tullio derivMoment[i] := ∇₃[j](M[i,j])

    exprs = ρ* ∂t²(u[1]) - traction[1], ρ* ∂t²(u[2]) - traction[2], ρ* ∂t²(u[3]) - traction[3]
    fields=u[1], u[2], u[3]
    vars = ρ, λ, μ

    extexprs = derivMoment[1], derivMoment[2], derivMoment[3]
    extfields = M[1,1], M[1,2], M[1,3], M[2,2], M[2,3],M[3,3]
    extvars = M[1,1], M[1,2], M[1,3], M[2,2], M[2,3],M[3,3]
    coordinates =(x,y,z,t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_3DelasticTimeIsoHetero})
    # PDE:  ρ ∂t²u − ∇·(C:∇u) = F
    # Body-force form used by periodic manufactured-solution benchmarks.  The
    # production moment-tensor form above remains unchanged.
    @variables ρ(x,y,z) (C(x,y,z))[1:3,1:3,1:3,1:3]
    @variables u(x,y,z,t)[1:3] F(x,y,z,t)[1:3]
    @variables λ(x,y,z) μ(x,y,z)
    δ = Matrix(I, 3, 3)
    @tullio C[i,j,k,l] := λ * δ[i,j]*δ[k,l] +
        μ*(δ[i,k]*δ[j,l] + δ[i,l]*δ[j,k])
    @tullio traction[i] := ∇₃[j](C[i,j,k,l] * ∇₃[l](u[k]))

    exprs = ntuple(i -> ρ * ∂t²(u[i]) - traction[i], 3)
    fields = ntuple(i -> u[i], 3)
    vars = (ρ, λ, μ)
    extexprs = ntuple(i -> F[i], 3)
    extfields = extexprs
    extvars = extexprs
    coordinates = (x, y, z, t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars,
        coordinates, ∂, ∂²
end

"""
3-D general anisotropic elastic waves, time domain, body force (Geodynamica gallery, 2026-12-17):
21 independent stiffnesses c_IJ (Voigt, I ≤ J), all spatial fields.

    ρ ∂t²u_i − ∂_j(C_ijkl ∂_l u_k) = F_i,      C_ijkl = c_{V(ij) V(kl)}

V(11)=1, V(22)=2, V(33)=3, V(23)=4, V(13)=5, V(12)=6. vars = (ρ, c11, c12, …, c66).
"""
function famousEquation(::Val{:eq_3DelasticTimeAnisoHetero})
    # PDE:  ρ ∂t²u − ∇·(C:∇u) = F  (21 c_IJ)
    @variables ρ(x,y,z) u(x,y,z,t)[1:3] F(x,y,z,t)[1:3]
    @variables c11(x,y,z) c12(x,y,z) c13(x,y,z) c14(x,y,z) c15(x,y,z) c16(x,y,z)
    @variables c22(x,y,z) c23(x,y,z) c24(x,y,z) c25(x,y,z) c26(x,y,z)
    @variables c33(x,y,z) c34(x,y,z) c35(x,y,z) c36(x,y,z)
    @variables c44(x,y,z) c45(x,y,z) c46(x,y,z) c55(x,y,z) c56(x,y,z) c66(x,y,z)
    c = [c11 c12 c13 c14 c15 c16; c12 c22 c23 c24 c25 c26; c13 c23 c33 c34 c35 c36;
         c14 c24 c34 c44 c45 c46; c15 c25 c35 c45 c55 c56; c16 c26 c36 c46 c56 c66]
    V = [1 6 5; 6 2 4; 5 4 3]                         # Voigt index of (i, j)
    ∇ = (∂x, ∂y, ∂z)
    traction = [sum(∇[j](c[V[i,j], V[k,l]] * ∇[l](u[k])) for j in 1:3, k in 1:3, l in 1:3) for i in 1:3]

    exprs = ntuple(i -> ρ * ∂t²(u[i]) - traction[i], 3)
    fields = ntuple(i -> u[i], 3)
    vars = (ρ, c11, c12, c13, c14, c15, c16, c22, c23, c24, c25, c26,
            c33, c34, c35, c36, c44, c45, c46, c55, c56, c66)
    extexprs = ntuple(i -> F[i], 3)
    coordinates = (x, y, z, t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extexprs, extexprs, coordinates, ∂, ∂²
end


# ---------------------------------------------------------------------------
# Elastic waves, frequency domain, and statics
# ---------------------------------------------------------------------------

function famousEquation(::Val{:eq_1DsismoFreqHomo})
    # PDE:  ρ ω² u + μ ∂x²u = f  (SH)
    @variables ρ μ ω u(x) f(x)
    expr = ρ*ω^2*u + μ*∂x²(u) 


    exprs = expr

    vars = ρ, μ, ω
    fields = u # for the moment we need to put like ux uy uz to distinguish different components

    extexprs=f
    extfields=f
    extvars=f
    coordinates =(x)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_1DsismoFreqHetero})
    # PDE:  ρ ω² u + ∂x(μ ∂xu) = f  (SH)
    # 1D SH in freq. problem
    @variables ρ(x) μ(x) ω u(x) f(x)
    expr = ρ*ω^2*u + ∂x(μ*∂x(u)) 


    exprs = expr

    vars = ρ, μ, ω
    fields = u # for the moment we need to put like ux uy uz to distinguish different components

    extexprs=f
    extfields=f
    extvars=1
    coordinates =(x)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_2DsismoSHFreq})
    # PDE:  ρ ω² u + μ Δu = f  (SH)
    # 1D SH in freq. problem
    @variables ρ(x,y) μ(x,y) ω u(x,y) f(x,y)
    expr = ρ*ω^2*u + μ*∂x²(u) + μ*∂y²(u)


    exprs = expr

    vars = ρ, μ, ω, f 
    fields = u # for the moment we need to put like ux uy uz to distinguish different components

    extexprs=f
    extfields=f
    extvars=1
    coordinates =(x,y)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_2DelasticPSVFreqIsoHetero})
    # PDE:  ρω² u − ∇·(C:∇u) = F   (ρω² stands for −ρω² + iωργ, e^{iωt})
    # 2D (P-SV, plane strain) isotropic elastic equation in the frequency domain
    # (added 2026-12-18, dev/geodynamica_dec2026 flute), the 2-D version of
    # 3DsismoFreqIsoHetero, Fourier convention e^{iωt}:
    #     ρω² u - ∇·(C:∇u) = F,   ρω² stands for −ρω² + iωργ
    # coordinates (x, y): y is the second (vertical) axis. ρω², λ and μ are spatial
    # fields, so the operator is LINEAR in (ρω², λ, μ): A(ω) = -ω² M[ρ] + iω M[ργ] + K[λ, μ]
    # without re-assembling per frequency. μ = 0 gives an inviscid fluid in the
    # displacement formulation (λ = ρc²).
    @variables ρω²(x,y) (C(x,y))[1:2,1:2,1:2,1:2]
    @variables u(x,y)[1:2] F(x,y)[1:2]
    @variables λ(x,y) μ(x,y)
    δ = Matrix(I, 2, 2)
    @tullio C[i,j,k,l] := λ * δ[i,j]*δ[k,l] +
        μ*(δ[i,k]*δ[j,l] + δ[i,l]*δ[j,k])
    @tullio traction[i] := ∇₂[j](C[i,j,k,l] * ∇₂[l](u[k]))

    exprs = ntuple(i -> ρω² * u[i] - traction[i], 2)
    fields = ntuple(i -> u[i], 2)
    vars = (ρω², λ, μ)
    extexprs = ntuple(i -> F[i], 2)
    extfields = extexprs
    extvars = extexprs
    coordinates = (x, y)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars,
        coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_3DelasticFreqIsoHetero})
    # PDE:  ρω² u − ∇·(C:∇u) = F   (ρω² stands for −ρω² + iωργ, e^{iωt})
    # 3D isotropic elastic equation in the frequency domain (added 2026-12-01,
    # dev/japanTrench_nov2026), Fourier convention e^{iωt}:
    #     ρω² u - ∇·(C:∇u) = F,   ρω² stands for −ρω² + iωργ  (ρ ∂t²u + ργ ∂tu - ∇·σ = F)
    # ρω², λ and μ are all spatial fields, so the assembled operator is LINEAR in
    # (ρω², λ, μ): one assembly with (ρ, 0, 0) gives the mass matrix, one with
    # (0, λ, μ) the stiffness, and A(ω) = -ω² M[ρ] + iω M[ργ] + K[λ, μ]
    # + c(ω) K[λ/Q..., μ/Qμ] for every (complex) frequency and constant-Q
    # complex moduli, without re-assembling per frequency.
    @variables ρω²(x,y,z) (C(x,y,z))[1:3,1:3,1:3,1:3]
    @variables u(x,y,z)[1:3] F(x,y,z)[1:3]
    @variables λ(x,y,z) μ(x,y,z)
    δ = Matrix(I, 3, 3)
    @tullio C[i,j,k,l] := λ * δ[i,j]*δ[k,l] +
        μ*(δ[i,k]*δ[j,l] + δ[i,l]*δ[j,k])
    @tullio traction[i] := ∇₃[j](C[i,j,k,l] * ∇₃[l](u[k]))

    exprs = ntuple(i -> ρω² * u[i] - traction[i], 3)
    fields = ntuple(i -> u[i], 3)
    vars = (ρω², λ, μ)
    extexprs = ntuple(i -> F[i], 3)
    extfields = extexprs
    extvars = extexprs
    coordinates = (x, y, z)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars,
        coordinates, ∂, ∂²
end

"""
3-D isotropic static elasticity (InSAR / GNSS deformation):

    -∇·(C:∇u) = F

λ, μ spatial fields. F is a body-force equivalent of the source
(Mogi point inflation: isotropic moment tensor; Okada fault: double couple),
free surface on top. The InSAR observable is the line-of-sight projection
u·ŝ of u at the surface (post-processing, not part of the PDE).
Identical to `3DsismoFreqIsoHetero` with ρω² = 0.
"""
function famousEquation(::Val{:eq_3DelasticStaticIsoHetero})
    # PDE:  −∇·(C:∇u) = F
    @variables (C(x,y,z))[1:3,1:3,1:3,1:3]
    @variables u(x,y,z)[1:3] F(x,y,z)[1:3]
    @variables λ(x,y,z) μ(x,y,z)
    δ = Matrix(I, 3, 3)
    @tullio C[i,j,k,l] := λ * δ[i,j]*δ[k,l] +
        μ*(δ[i,k]*δ[j,l] + δ[i,l]*δ[j,k])
    @tullio traction[i] := ∇₃[j](C[i,j,k,l] * ∇₃[l](u[k]))

    exprs = ntuple(i -> -traction[i], 3)
    fields = ntuple(i -> u[i], 3)
    vars = (λ, μ)
    extexprs = ntuple(i -> F[i], 3)
    extfields = extexprs
    extvars = extexprs
    coordinates = (x, y, z)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars,
        coordinates, ∂, ∂²
end


# ---------------------------------------------------------------------------
# Coupled physics (self-gravitation)
# ---------------------------------------------------------------------------

"""
Linearised Rayleigh–Bénard convection in 2-D (added 2026-12-02).

Infinite-Prandtl Boussinesq fluid (mantle-like), non-dimensionalised with the
layer depth d and the thermal diffusion time d²/κ, perturbed around the
conductive profile T₀ = 1 - z (heated from below):

    ∂t θ + ∂x ψ - ∇²θ = fθ        (heat: advection of T₀ by w = -∂x ψ)
    ∇²ψ + ω            = fψ        (ω = -∇²ψ, vorticity)
    ∇²ω + Ra ∂x θ      = fω        (Stokes, curl of the momentum equation)

with u = ∂z ψ, w = -∂x ψ.  Only θ is marched in time; ψ and ω are
instantaneous (Stokes) constraints, so the time stepping must be implicit
in those two fields.  This system is LINEAR in (θ, ψ, ω): the nonlinear term
u·∇θ is dropped, which is exactly the linear-stability (onset) problem.

Exact benchmark, free-slip & isothermal walls (θ = ψ = ω = 0 at z = 0, 1),
periodic in x: θ ∝ cos(kx) sin(πz) e^{σt} with
    σ(k, Ra) = Ra k² / (k² + π²)² - (k² + π²),
so cells grow when Ra > (k² + π²)³ / k², minimum Ra_c = 27π⁴/4 ≈ 657.51
at k = π/√2 (aspect ratio 2√2).  See helpers/rayleighBenardLinear.jl.
"""
function famousEquation(::Val{:eq_2DelasticPSVFreqIsoSelfGravityHetero})
    # PDE:  ρω² u − ∇·(C:∇u) + κ∇ψ = F,  Δψ + ∇·(r u) = F₃
    # 2D (P-SV, plane strain) elastic waves WITH SELF-GRAVITATION, frequency domain, e^{iωt}
    # (added 2026-12-18 with Nobuaki Fuji's OK, dev/pegs_dec2026, prompt elasto-gravity signals):
    #     ρω² u − ∇·(C:∇u) + κ ∇ψ = F            (momentum; κ = 4πG ρ0 ρ, ρω² stands for −ρω² + iωργ)
    #     ∇²ψ + ∇·(r u) = F₃                     (Poisson for the perturbed potential, r = ρ/ρ0)
    # ψ is the perturbed gravitational potential in units of 4πGρ0: φ₁ = 4πG ρ0 ψ, δg = −∇φ₁.
    # ψ is solved EVERYWHERE (also where ρ = 0, e.g. air: r = 0 there), so the gravity change is
    # computed ahead of the P front and outside the medium. Background-gravity terms (g₀) are not
    # included in this entry (infinite or g₀-free media); κ = 0 switches the feedback of φ₁ on the
    # motion off (Cowling-like, as in Harms et al. 2015). y is the second (vertical) axis.
    # ASSEMBLY TRAP: ∇²ψ carries no material variable, so it is part of EVERY assembly of the recipe
    # (geoAssemble with all materials 0 returns it). To split A(ω) = K − ω²M + iωM_γ by assembling with
    # only ρ non-zero, subtract the all-zero assembly from M and M_γ, or the Laplacian gets × (1 − ω² + iωγ).
    # Validated in dev/pegs_dec2026 (analytic point force in an infinite medium, half-space PEGS).
    @variables ρω²(x,y) (C(x,y))[1:2,1:2,1:2,1:2]
    @variables u(x,y)[1:2] ψ(x,y) F(x,y)[1:3]
    @variables λ(x,y) μ(x,y) κ(x,y) r(x,y)
    δ = Matrix(I, 2, 2)
    @tullio C[i,j,k,l] := λ * δ[i,j]*δ[k,l] +
        μ*(δ[i,k]*δ[j,l] + δ[i,l]*δ[j,k])
    @tullio traction[i] := ∇₂[j](C[i,j,k,l] * ∇₂[l](u[k]))

    exprs = (ρω² * u[1] - traction[1] + κ * ∇₂[1](ψ),
             ρω² * u[2] - traction[2] + κ * ∇₂[2](ψ),
             ∇₂[1](∇₂[1](ψ)) + ∇₂[2](∇₂[2](ψ)) + ∇₂[1](r * u[1]) + ∇₂[2](r * u[2]))
    fields = (u[1], u[2], ψ)
    vars = (ρω², λ, μ, κ, r)
    extexprs = (F[1], F[2], F[3])
    extfields = extexprs
    extvars = extexprs
    coordinates = (x, y)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars,
        coordinates, ∂, ∂²
end


# ---------------------------------------------------------------------------
# Fluid dynamics
# ---------------------------------------------------------------------------

function famousEquation(::Val{:eq_2DrayleighBenardTimeLinearHomo})
    # PDE:  linear Rayleigh–Bénard (Boussinesq), Ra the Rayleigh number
    @variables θ(x,z,t) ψ(x,z,t) ω(x,z,t)
    @variables f(x,z,t)[1:3]
    @variables Ra

    lap(u) = ∂x²(u) + ∂z²(u)

    exprs = (
        ∂t(θ) + ∂x(ψ) - lap(θ),
        lap(ψ) + ω,
        lap(ω) + Ra * ∂x(θ),
    )
    fields = (θ, ψ, ω)
    vars = Ra

    extexprs = (f[1], f[2], f[3])
    extfields = extexprs
    extvars = extexprs

    coordinates = (x, z, t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars,
        coordinates, ∂, ∂²
end


# ---------------------------------------------------------------------------
# Electromagnetism (ERT, ground-penetrating radar)
# ---------------------------------------------------------------------------

"""
3-D DC resistivity (ERT), potential φ for a current injection I:

    ∇·(σ ∇φ) = -I δ(x - xₛ)      (f = -I δ, given numerically)

σ(x,y,z) is the electrical conductivity (S/m). Same operator as a
heterogeneous 3-D Poisson problem; apparent resistivities come from
differences of φ between potential electrodes.
"""
function famousEquation(::Val{:eq_3DresistivityERT})
    # PDE:  ∇·(σ ∇φ) = f
    @variables σ(x,y,z) φ(x,y,z) f(x,y,z)
    exprs = ∂x(σ*∂x(φ)) + ∂y(σ*∂y(φ)) + ∂z(σ*∂z(φ))
    fields = φ
    vars = σ
    extexprs = f
    extfields = f
    extvars = f
    coordinates = (x, y, z)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

"""
2.5-D DC resistivity (ERT): σ(x,z) invariant along the strike y, point
source. After a cosine transform in y (wavenumber k):

    ∂x(σ ∂x φ̃) + ∂z(σ ∂z φ̃) - k² σ φ̃ = -(I/2) δ(x - xₛ) δ(z - zₛ)

φ(x,0,z) is recovered by an inverse transform over a few k
(e.g. Gauss–Legendre / Xu et al. 2000 weights). The recipe coefficients
must be affine in the material fields, so the product k²σ is one field:
vars = (σ, k²σ) with s = k² σ filled numerically, one assembly per k.
"""
function famousEquation(::Val{:eq_2p5DresistivityERT})
    # PDE:  ∇·(σ ∇φ) − k²σ φ = f   (one strike wavenumber k)
    @variables σ(x,z) φ(x,z) f(x,z) k²σ(x,z)
    exprs = ∂x(σ*∂x(φ)) + ∂z(σ*∂z(φ)) - k²σ*φ       # k²σ: one field (k the wavenumber along the strike)
    fields = φ
    vars = (σ, k²σ)
    extexprs = f
    extfields = f
    extvars = f
    coordinates = (x, z)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

"""
2-D ground-penetrating radar, TM mode (E = E_y out of plane), time domain:

    ε ∂t²E + σ ∂tE - ∂x(ν ∂x E) - ∂z(ν ∂z E) = f,   ν = 1/μ,  f = -∂t J_y

ε(x,z) permittivity, σ(x,z) conductivity, μ(x,z) permeability (ν given
numerically). Formally the SH / acoustic wave equation with an attenuation
term σ ∂t E: same recipes, same time marching.
"""
function famousEquation(::Val{:eq_2DradarTMTimeHetero})
    # PDE:  ε ∂t²E + σ ∂tE − ∇·(ν ∇E) = f
    @variables ε(x,z) σ(x,z) ν(x,z) E(x,z,t) f(x,z,t)
    exprs = ε*∂t²(E) + σ*∂t(E) - ∂x(ν*∂x(E)) - ∂z(ν*∂z(E))
    fields = E
    vars = (ε, σ, ν)
    extexprs = f
    extfields = f
    extvars = f
    coordinates = (x, z, t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

"""
2-D radar TM mode in the frequency domain (e^{iωt}):

    εω² E - ∂x(ν ∂x E) - ∂z(ν ∂z E) = f,   εω² = -ω² ε + iωσ

As for `3DsismoFreqIsoHetero`, the operator is linear in (εω², ν): assemble
M (εω² = 1) and K (ν) once and form A(ω) = -ω² M[ε] + iω M[σ] + K[ν].
"""
function famousEquation(::Val{:eq_2DradarTMFreqHetero})
    # PDE:  εω² E − ∇·(ν ∇E) = f   (εω² stands for −ω²ε + iωσ)
    @variables εω²(x,z) ν(x,z) E(x,z) f(x,z)
    exprs = εω²*E - ∂x(ν*∂x(E)) - ∂z(ν*∂z(E))
    fields = E
    vars = (εω², ν)
    extexprs = f
    extfields = f
    extvars = f
    coordinates = (x, z)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

# ---------------------------------------------------------------------------
# 2.5-D (axisymmetric spherical, azimuthal orders m; Cartesian, one wavenumber k_y)
# ---------------------------------------------------------------------------

# 2.5-D SPHERICAL (moved from dev/spherical25D_dec2026/lib/spherical25DEquations.jl on 20 Dec 2026, N. Fuji's OK):
# entries for 2.5-D elastic waves in a spherical Earth, AxiSEM-like.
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
    # PDE:  s ρ ∂t²U − [∂s(s σ) + ∂z(s σ) + m-terms] = s f  (or −∇·M), order m; ms = −ω² s ρ in frequency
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
                 Tuple(τl * ∂t(Qm[c]) + Qm[c] - dQ[c] for c in 1:3)...)                 # memory evolution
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
    # PDE:  s ρ/κ ∂t²χ − ∂s(s ρ ∂sχ) − ∂z(s ρ ∂zχ) + m² ρ/s χ = f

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
        @eval famousEquation(::Val{$(QuoteNode(name))}) = spherical25DEntry($m; domain = $(QuoteNode(dom)),
            source = $(QuoteNode(src)), rheology = $(QuoteNode(rh)))
    end
end
for m in 0:2
    name = Symbol("eq_2p5DsphericalAcousticTime_m$(m)")
    @eval famousEquation(::Val{$(QuoteNode(name))}) = spherical25DAcousticEntry($m)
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
    # PDE:  s ρ ∂t²U − [divergence of s σ(C), meridian-mirror C (radial TI)], order m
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
    @eval famousEquation(::Val{$(QuoteNode(name))}) = spherical25DAnisoEntry($m; domain = $(QuoteNode(dom)))
end

# 2.5-D Cartesian entries (medium invariant along y, point source): one wavenumber k = k_y at a time,
# (moved from dev/spherical25D_dec2026/lib/cartesian25DEquations.jl on 20 Dec 2026, N. Fuji's OK).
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
    # PDE:  ρ ∂t²U − [∂x S_x· ± k S_·y + ∂z S_·z] = f  (or −∇·M), one wavenumber k; ρω² = −ω²ρ in frequency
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
                 Tuple(τl * ∂t(Qm[c]) + Qm[c] - dQ[c] for c in 1:3)...)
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

"2.5-D Cartesian acoustic, p = P cos ky:  κ⁻¹ ∂t²P − [∂x(ρ⁻¹ ∂xP) + ∂z(ρ⁻¹ ∂zP) − k² ρ⁻¹ P] = f"
function cartesian25DAcousticEntry(; domain::Symbol = :time)
    # PDE:  κ⁻¹ ∂t²P − ∂x(ρ⁻¹ ∂xP) − ∂z(ρ⁻¹ ∂zP) + k² ρ⁻¹ P = f
    @variables ρ⁻¹(x,y) k
    ∂x_, ∂z_ = ∇₂[1], ∇₂[2]
    if domain === :time
        @variables κ⁻¹(x,y) P(x,y,t) f(x,y,t)
        exprs = κ⁻¹ * ∂t²(P) - (∂x_(ρ⁻¹ * ∂x_(P)) + ∂z_(ρ⁻¹ * ∂z_(P))) + k^2 * ρ⁻¹ * P
        coordinates = (x, y, t)
    else
        @variables κ⁻¹(x,y) P(x,y) f(x,y)                        # here κ⁻¹ stands for −ω²/κ (frequency)
        exprs = κ⁻¹ * P - (∂x_(ρ⁻¹ * ∂x_(P)) + ∂z_(ρ⁻¹ * ∂z_(P))) + k^2 * ρ⁻¹ * P
        coordinates = (x, y)
    end
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, P, (κ⁻¹, ρ⁻¹, k), f, f, f, coordinates, ∂, ∂²
end

for (dom, D) in ((:time, "Time"), (:freq, "Freq")), (src, S) in ((:singleForce, "SingleForce"), (:momentTensor, "MomentTensor"))
    for (rh, R) in ((:elastic, "Elastic"), (:anelastic, "Anelastic"), (:viscoelastic, "Viscoelastic"))
        (rh === :anelastic && dom !== :freq) && continue
        (rh === :viscoelastic && dom !== :time) && continue
        name = Symbol("eq_2p5Dcartesian$(R)$(D)$(S)")
        @eval famousEquation(::Val{$(QuoteNode(name))}) = cartesian25DEntry(domain = $(QuoteNode(dom)),
            source = $(QuoteNode(src)), rheology = $(QuoteNode(rh)))
    end
end
for (dom, D) in ((:time, "Time"), (:freq, "Freq"))
    name = Symbol("eq_2p5DcartesianAcoustic$(D)")
    @eval famousEquation(::Val{$(QuoteNode(name))}) = cartesian25DAcousticEntry(domain = $(QuoteNode(dom)))
end

"names of the 2.5-D Cartesian entries"
cartesian25DNames() = vcat(["2p5DcartesianAcousticTime", "2p5DcartesianAcousticFreq"],
    ["2p5Dcartesian$(R)$(D)$(S)" for (R, D) in (("Elastic", "Time"), ("Elastic", "Freq"), ("Anelastic", "Freq"),
     ("Viscoelastic", "Time")) for S in ("SingleForce", "MomentTensor")])

# ---- from f596d7d (3-D Stokes/induction/heat and anisotropic entries), its alias line dropped (renamed entry above)
# ---------------------------------------------------------------------------
# 3-D equations for the joint interpretation under the Caroline plate (added 2026-12-23):
# Stokes flow, electromagnetic induction and heat with advection. The 3-D Poisson equation of
# gravity and the geoid needs no new entry: it is "3DresistivityERT" with σ = 1, f = 4πG δρ.
# Same conventions as above: material fields are spatial, sources are `ext`.
# ---------------------------------------------------------------------------

"""
3-D Stokes flow with variable viscosity (mantle flow, dynamic topography):

    -∇·(η(∇v + ∇vᵀ)) + ∇p = F                (F = δρ g)
    -∇·v - s p + ∇·(τ ∇p) = F₄                (F₄ = 0)

η(x,y,z) is the viscosity. s is a compressibility (s = 0: incompressible). τ stabilises the
pressure, which lives on the same nodes as v and would otherwise show a checkerboard
(Brezzi & Pitkäranta 1984): take τ = h²/(c η), h the grid spacing and c ≈ 10, so that the added
term vanishes as h². With s = 0, p is known up to a constant: fix it at one node.
Dynamic topography is post-processing: (2η ∂z v_z - p)/(Δρ g) at the surface.
The terms ∇p and ∇·v carry no material: they are in EVERY per-variable assembly
(see dev/pegs_dec2026/README.md).
"""
function famousEquation(::Val{:eq_3DstokesIsoHetero})
    @variables η(x,y,z) s(x,y,z) τ(x,y,z) v(x,y,z)[1:3] p(x,y,z) F(x,y,z)[1:4]
    ∇ = (∂x, ∂y, ∂z)
    traction = [sum(∇[j](η * (∇[j](v[i]) + ∇[i](v[j]))) for j in 1:3) for i in 1:3]

    exprs = (-traction[1] + ∂x(p),
             -traction[2] + ∂y(p),
             -traction[3] + ∂z(p),
             -(∂x(v[1]) + ∂y(v[2]) + ∂z(v[3])) - s*p + ∂x(τ*∂x(p)) + ∂y(τ*∂y(p)) + ∂z(τ*∂z(p)))
    fields = (v[1], v[2], v[3], p)
    vars = (η, s, τ)
    extexprs = ntuple(i -> F[i], 4)
    extfields = extexprs
    extvars = extexprs
    coordinates = (x, y, z)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars,
        coordinates, ∂, ∂²
end

"""
3-D electromagnetic induction in the diffusive (quasi-static) regime, frequency domain (e^{iωt}),
for magnetotellurics, geomagnetic depth sounding and tidal magnetic signals. Potentials (A, Ψ)
with E = -iω(A + ∇Ψ), B = ∇×A, Coulomb gauge, uniform magnetic permeability μ₀:

    -∇·(ν ∇A_i) + m (A_i + ∂_i Ψ) = J_i         (Ampère)
    -∇·(m (A + ∇Ψ)) = J₄                          (∇·(total current) = 0; J₄ = -∇·J)

ν = 1/μ₀ (uniform, kept as a field for scaling) and m = iωσ, σ(x,y,z) the electrical conductivity.
J is the imposed current (ionosphere, magnetosphere, or σ u×B for the ocean tides).
All unknowns are continuous, also across a jump of σ (∇Ψ carries the jump of E), which a
nodal E would not be. The operator is linear in (ν, m): A(ω) = K[ν] + iω M[σ], two real
assemblies for all frequencies. In the air use a small σ > 0 (10⁻⁸ S/m), never 0: Ψ would be
undetermined there.
"""
function famousEquation(::Val{:eq_3DinductionAPsiFreq})
    @variables ν(x,y,z) m(x,y,z) A(x,y,z)[1:3] Ψ(x,y,z) J(x,y,z)[1:4]
    ∇ = (∂x, ∂y, ∂z)
    diffusion = [sum(∇[j](ν * ∇[j](A[i])) for j in 1:3) for i in 1:3]
    current = [m * (A[i] + ∇[i](Ψ)) for i in 1:3]

    exprs = (-diffusion[1] + current[1],
             -diffusion[2] + current[2],
             -diffusion[3] + current[3],
             -(∂x(current[1]) + ∂y(current[2]) + ∂z(current[3])))
    fields = (A[1], A[2], A[3], Ψ)
    vars = (ν, m)
    extexprs = ntuple(i -> J[i], 4)
    extfields = extexprs
    extvars = extexprs
    coordinates = (x, y, z)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars,
        coordinates, ∂, ∂²
end

"""
3-D heat equation with advection by a known flow (plume temperature, surface heat flow):

    m T + q·∇T - ∇·(k ∇T) = H

k conductivity, q = ρc v (v from "3DstokesIsoHetero"), H heat production. One entry for three uses:
steady state (m = 0), frequency domain (m = iωρc), or one implicit time step
(m = ρc/Δt and H + ρc T_old/Δt on the right). Upwinding is not included: keep the cell Péclet
number |q| h/k below 2. Never self-adjoint when q ≠ 0: the adjoint needs its own assembly.
"""
function famousEquation(::Val{:eq_3DheatAdvectionFreq})
    @variables m(x,y,z) k(x,y,z) qx(x,y,z) qy(x,y,z) qz(x,y,z) T(x,y,z) H(x,y,z)
    exprs = m*T + qx*∂x(T) + qy*∂y(T) + qz*∂z(T) -
        ∂x(k*∂x(T)) - ∂y(k*∂y(T)) - ∂z(k*∂z(T))
    fields = T
    vars = (m, k, qx, qy, qz)
    extexprs = H
    extfields = H
    extvars = H
    coordinates = (x, y, z)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end


"""
Same as "3DinductionAPsiFreq" with two conductivities, vertical (z) and horizontal (x, y):

    -∇·(ν ∇A_i) + m_i (A_i + ∂_i Ψ) = J_i        m_x = m_y = mh = iωσh,  m_z = mv = iωσv
    -∇·(m (A + ∇Ψ)) = J₄                          (J₄ = -∇·J)

Two uses: a truly anisotropic medium, and a horizontal conductivity jump (sea water over rock).
At a jump, give the nodes next to it effective values that keep, over the cells, the integral of σ
for σh (horizontal current) and the integral of 1/σ for σv (vertical current), as in Backus
averaging. With σh = σv it is "3DinductionAPsiFreq".
Limit: for the vertical current the gain fades when ωμ₀σL² of the resistive side is not small
(a spurious A_z appears at the jump). A sharp or tilted interface then needs Nitsche-OPT.
The assembled matrix is not symmetric when σ varies strongly: use its transpose for the adjoint.
"""
function famousEquation(::Val{:eq_3DinductionAPsiVTIFreq})
    @variables ν(x,y,z) mh(x,y,z) mv(x,y,z) A(x,y,z)[1:3] Ψ(x,y,z) J(x,y,z)[1:4]
    ∇ = (∂x, ∂y, ∂z)
    m = (mh, mh, mv)
    diffusion = [sum(∇[j](ν * ∇[j](A[i])) for j in 1:3) for i in 1:3]
    current = [m[i] * (A[i] + ∇[i](Ψ)) for i in 1:3]

    exprs = (-diffusion[1] + current[1],
             -diffusion[2] + current[2],
             -diffusion[3] + current[3],
             -(∂x(current[1]) + ∂y(current[2]) + ∂z(current[3])))
    fields = (A[1], A[2], A[3], Ψ)
    vars = (ν, mh, mv)
    extexprs = ntuple(i -> J[i], 4)
    extfields = extexprs
    extvars = extexprs
    coordinates = (x, y, z)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars,
        coordinates, ∂, ∂²
end

# ---------------------------------------------------------------------------
# Anisotropic elastic and viscoelastic waves in 2-D, 2.5-D and 3-D (added 2026-12-25).
# Transverse isotropy (VTI, or tilted along any unit vector n) is given through the Voigt
# constants c_IJ(A, C, F, L, N, n): C_ijkl contains products such as (L-N) n_j n_l, which are not
# affine in the materials, whereas the c_IJ are. One recipe then serves every symmetry vector,
# constant or varying in space (names in "Hetero"); the "Homo" versions take the same constants
# without dependence on position: cheaper recipes. helpers/transverseIsotropy.jl fills the c_IJ arrays.
#
# Names: elastic / viscoelastic, PSV in 2-D, Time / Freq, L<n> mechanisms, Homo / Hetero (N. Fuji, 28 Dec 2026).
# The elastic 3-D time-domain Hetero case is "3DsismoTimeAnisoHetero" above, also reachable under the new name.
# ---------------------------------------------------------------------------

const _VOIGT = [1 6 5; 6 2 4; 5 4 3]                      # Voigt index of (i, j)

"Symbolic material `name`: a field of the coordinates, or a constant if `coords` is empty."
_materialField(name, coords) = isempty(coords) ? Symbolics.variable(Symbol(name)) :
    only(@variables $(Symbol(name))(coords...))

"""
    _anisotropicSystem(dim; domain, L=0, copies=1, homogeneous=false)

Common construction of the anisotropic gallery entries.

dim    "2D" (x,z; P-SV), "2p5D" (x,z and e^{iky}) or "3D" (x,y,z)
domain :time    ρ ∂t²u - ∇·σ = F
       :freq    m u - ∇·(C:∇u) = F, m = -ρω² (e^{iωt}); complex c_IJ(ω) make it viscoelastic
L      number of relaxation mechanisms (time domain only), rates ω_l uniform in space:
           σ = C:ε(u) - Σ_l D^l:ε(w^l),    ∂t w^l + ω_l (w^l - u) = 0
       C is the unrelaxed stiffness, D^l the relaxation of mechanism l, so that
           C(ω) = C - Σ_l D^l ω_l/(iω + ω_l).
       w^l is a low-passed displacement. It is continuous where u is and carries no spatial
       derivative of its own, and L×(components of u) unknowns are added instead of L×6 stresses.
       The memory equation is used in the form ∂t(∂t w + ω_l (w - u)) = 0: on three time levels
       this is exactly the trapezoidal rule, while the first-order form is unstable
       (parasitic root close to -1).
copies 2.5-D only. Unknowns (u_x, u_y/i, u_z): the system is real when the plane y = 0 is a mirror
       plane of the medium (symmetry vector in the x-z plane or along y), copies = 1.
       Otherwise real and imaginary parts are coupled, copies = 2.

2.5-D: a product k c_IJ is not affine, so it is a field of its own, as in "2p5DresistivityERT":
cIJ, qIJ = k c_IJ and sIJ = k² c_IJ, filled numerically for each wavenumber.
"""
function _anisotropicSystem(dim::String; domain::Symbol=:time, L::Int=0, copies::Int=1,
        homogeneous::Bool=false)
    space = dim == "3D" ? (x, y, z) : (x, z)
    coordinates = domain === :time ? (space..., t) : space
    components = dim == "2D" ? (1, 3) : (1, 2, 3)
    ncomp = length(components)
    phase = (0, 1, 0)                                    # 2.5-D: u_y = i × (real unknown)
    letters = ("c", "q", "s")

    materialNames = String[]
    materials = Dict{String,Any}()
    material(name) = get!(materials, name) do
        push!(materialNames, name)
        _materialField(name, homogeneous ? () : space)
    end
    derivative(j) = j == 1 ? ∂x : j == 3 ? ∂z : (dim == "3D" ? ∂y : nothing)

    inertia = material(domain === :time ? "ρ" : "m")
    unknown(name) = [only(@variables $(Symbol(name, "_", c, "_", a))(coordinates...))
                     for c in components, a in 1:copies]
    u = unknown("u")
    w = [unknown("w$(l)") for l in 1:L]
    F = unknown("F")

    # ∇·(C:∇v) of equation (component e, copy a); suffix distinguishes C from D^l
    function divergence(e, a, v, suffix)
        i = components[e]
        flux = Dict{Int,Any}(1 => Num(0), 2 => Num(0), 3 => Num(0))
        body = Num(0)
        for j in 1:3, (kk, k) in enumerate(components), l in 1:3
            dim == "2D" && (j == 2 || l == 2) && continue
            I, J = minmax(_VOIGT[i, j], _VOIGT[k, l])
            order = dim == "2p5D" ? (j == 2) + (l == 2) : 0
            power = dim == "2p5D" ? mod(order + phase[k] - phase[i], 4) : 0
            if isodd(power) && copies == 1
                continue                                 # zero with the mirror plane y = 0
            end
            # i^power (v₁ + i v₂): which copy feeds copy a, and with which sign
            sign, b = if iseven(power)
                (power == 0 ? 1 : -1), a
            else
                ((power == 1) == (a == 2) ? 1 : -1), 3 - a
            end
            c = material(string(letters[order+1], I, J, suffix))
            Dl = derivative(l)
            strain = isnothing(Dl) ? v[kk, b] : Dl(v[kk, b])
            term = sign * c * strain
            isnothing(derivative(j)) ? (body += term) : (flux[j] += term)
        end
        total = body
        for j in 1:3
            Dj = derivative(j)
            isnothing(Dj) || (dim == "2D" && j == 2) || (total += Dj(flux[j]))
        end
        return total
    end

    exprs = Num[]
    for a in 1:copies, e in 1:ncomp
        acceleration = domain === :time ? inertia * ∂t²(u[e, a]) : inertia * u[e, a]
        stress = divergence(e, a, u, "")
        for l in 1:L
            stress -= divergence(e, a, w[l], "_$(l)")
        end
        push!(exprs, acceleration - stress)
    end
    for l in 1:L
        rate = material("ω$(l)")
        for a in 1:copies, e in 1:ncomp
            push!(exprs, ∂t²(w[l][e, a]) + rate * ∂t(w[l][e, a]) - rate * ∂t(u[e, a]))
        end
    end

    fields = Tuple(vcat(vec(u), (vec(wl) for wl in w)...))
    vars = Tuple(materials[name] for name in materialNames)
    # no force in the memory equations: F has its components first, then zeros
    extfields = Tuple(vec(F))
    extexprs = Tuple(vcat(collect(extfields), fill(Num(0), length(exprs) - length(extfields))))
    ∂, ∂² = usefulPartials(coordinates)
    return Tuple(exprs), fields, vars, extexprs, extfields, extfields, coordinates, ∂, ∂²
end

# Frequency domain: m u - ∇·(C:∇u) = F, m = -ρω² filled for each frequency; complex c_IJ(ω) make it viscoelastic.
# 2-D: vars = (ρ, c11, c15, c13, c55, c35, c33), symmetry vector in the x-z plane. A vector out of that plane
#      couples P-SV and SH: take the 2.5-D "General" entry with k = 0.
# 2.5-D: components (u_x, u_y/i, u_z), symmetry vector in the x-z plane or along y (real system);
#      "General": any vector, real and imaginary parts coupled, twice as many unknowns.
for (suffix, homogeneous) in (("Hetero", false), ("Homo", true))
    entry(name, dim; kw...) = @eval famousEquation(::Val{$(QuoteNode(Symbol("eq_", name, suffix)))}) =
        _anisotropicSystem($dim; homogeneous=$homogeneous, $((Expr(:kw, k, v) for (k, v) in kw)...))
    for (tag, domain) in (("Time", :time), ("Freq", :freq))
        domain = QuoteNode(domain)
        entry("2DelasticPSV$(tag)Aniso", "2D"; domain)
        entry("2p5Delastic$(tag)Aniso", "2p5D"; domain)
        entry("2p5Delastic$(tag)AnisoGeneral", "2p5D"; domain, copies=2)
    end
    entry("3DelasticFreqAniso", "3D"; domain=QuoteNode(:freq))
    for L in 1:3
        entry("2DviscoelasticPSVTimeAnisoL$(L)", "2D"; L)
        entry("2p5DviscoelasticTimeAnisoL$(L)", "2p5D"; L)
        entry("2p5DviscoelasticTimeAnisoGeneralL$(L)", "2p5D"; L, copies=2)
        entry("3DviscoelasticTimeAnisoL$(L)", "3D"; L)
    end
end
"3-D, time domain, 21 constants."
famousEquation(::Val{:eq_3DelasticTimeAnisoHomo}) = _anisotropicSystem("3D"; homogeneous=true)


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
