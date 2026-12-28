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

function famousEquation(::Val{:eq_1Dacceleration})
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

function famousEquation(::Val{:eq_1DsismoFreqHomo})
    @variables ρ μ ω u(x) f(x)
    expr = ρ*ω^2*u + μ*∂x²(u) 

    # declaration of physics
    exprs = expr
    #exts = f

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
    # 1D SH in freq. problem
    @variables ρ(x) μ(x) ω u(x) f(x)
    expr = ρ*ω^2*u + ∂x(μ*∂x(u)) 

    # declaration of physics
    exprs = expr
    #exts = f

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
    # 1D SH in freq. problem
    @variables ρ(x,y) μ(x,y) ω u(x,y) f(x,y)
    expr = ρ*ω^2*u + μ*∂x²(u) + μ*∂y²(u)

    # declaration of physics
    exprs = expr
    #exts = f

    vars = ρ, μ, ω, f 
    fields = u # for the moment we need to put like ux uy uz to distinguish different components

    extexprs=f
    extfields=f
    extvars=1
    coordinates =(x,y)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_1DsismoTime})
    # 1D SH in time problem
        
    @variables ρ(x) μ(x) u(x,t) f(x,t) 
    expr = ρ*∂t²(u)- ∂x(μ*∂x(u)) # scalar PDE(s) to be solved

    # declaration of physics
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


function famousEquation(::Val{:eq_1DsismoTimeHomo})
    # 1D SH in time problem
        
    @variables ρ μ u(x,t) f(x,t) 
    expr = ρ*∂t²(u)- ∂x(μ*∂x(u)) # scalar PDE(s) to be solved

    # declaration of physics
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

function famousEquation(::Val{:eq_1DpoissonHetero})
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
    # 2D Poisson homo

    @variables κ T(x,y) source(x,y)
    expr = ∂x²(κ*T)+∂y²(κ*T)

    exprs = expr
    vars = κ

    fields = T

    extexprs=source
    extfields=source
    extvars=nothing
    coordinates =(x,y)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end


function famousEquation(::Val{:eq_2DpoissonHetero})
    # 2D Poisson hetero

    @variables κ(x,y) T(x,y)  f(x,y) c
    #expr = ∂x²(κ*T)+∂y²(κ*T)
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

function famousEquation(::Val{:eq_2DsismoTimeIsoHeteroForce})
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


function famousEquation(::Val{:eq_2DsismoTimeIsoHomo})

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

function famousEquation(::Val{:eq_2DsismoTimeIsoHetero})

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


function famousEquation(::Val{:eq_2DsismoTimeIsoHeteroSingleForce})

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
function famousEquation(::Val{:eq_2DsismoTimeIsoHeteroSingleForceExplicit})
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

function famousEquation(::Val{:eq_2DacousticTime})
    # 2D wave equation with single force source
    @variables v(x,y)  u(x,y,t) f(x,y,t)
    
    exprs =  ∂t²(u)- v^2 *(∂x²(u) + ∂y²(u))
    fields= u
    vars = v

    extexprs = f
    extfields = f
    extvars = f
    coordinates =(x,y,t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end


function famousEquation(::Val{:eq_3DacousticTime})
    # 3D wave equation with single force source
    @variables v(x,y,z)  u(x,y,z,t) f(x,y,z,t)
    
    exprs =  ∂t²(u)- v^2 *(∂x²(u) + ∂y²(u)+∂z²(u))
    fields= u
    vars = v

    extexprs = f
    extfields = f
    extvars = f
    coordinates =(x,y,z,t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_2DacousticHomoTime})
    # 2D wave equation with double couple source
    @variables v  u(x,y,t) f(x,y,t)
    
    exprs =  ∂t²(u)- v^2 *(∂x²(u) + ∂y²(u))
    fields=u
    vars = v

    extexprs = f
    extfields = f
    extvars = f
    coordinates =(x,y,t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_3DsismoTimeIso})
    # 3D isotropic elastic wave equation with a time-dependent moment tensor.
    # M must depend on t: otherwise a three-point temporal recipe receives a
    # one-point force axis and cannot construct its temporal B-spline family.
    @variables ρ(x,y,z) (C(x,y,z))[1:3,1:3,1:3,1:3] u(x,y,z,t)[1:3] (M(x,y,z,t))[1:3,1:3]
    @variables λ(x,y,z) μ(x,y,z)
    #@variables ρ C[1:3,1:3,1:3,1:3] u(x,y,z,t)[1:3] f1,f2,f3 #(M(x,y,z))[1:3,1:3]
    #@variables λ μ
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
    #extexprs = f1,f2,f3
    #extfields = f1,f2,f3
    #extvars = f1,f2,f3
    coordinates =(x,y,z,t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

function famousEquation(::Val{:eq_3DsismoTimeIsoHeteroForce})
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


function famousEquation(::Val{:eq_3DsismoFreqIsoHetero})
    # 3D isotropic elastic equation in the frequency domain (added 2026-12-01,
    # dev/japanTrench_nov2026), Fourier convention e^{iωt}:
    #     m u - ∇·(C:∇u) = F,   e.g. m = -ρω² + iωργ  (ρ ∂t²u + ργ ∂tu - ∇·σ = F)
    # m, λ and μ are all spatial fields, so the assembled operator is LINEAR in
    # (m, λ, μ): one assembly with (ρ, 0, 0) gives the mass matrix, one with
    # (0, λ, μ) the stiffness, and A(ω) = -ω² M[ρ] + iω M[ργ] + K[λ, μ]
    # + c(ω) K[λ/Q..., μ/Qμ] for every (complex) frequency and constant-Q
    # complex moduli, without re-assembling per frequency.
    @variables m(x,y,z) (C(x,y,z))[1:3,1:3,1:3,1:3]
    @variables u(x,y,z)[1:3] F(x,y,z)[1:3]
    @variables λ(x,y,z) μ(x,y,z)
    δ = Matrix(I, 3, 3)
    @tullio C[i,j,k,l] := λ * δ[i,j]*δ[k,l] +
        μ*(δ[i,k]*δ[j,l] + δ[i,l]*δ[j,k])
    @tullio traction[i] := ∇₃[j](C[i,j,k,l] * ∇₃[l](u[k]))

    exprs = ntuple(i -> m * u[i] - traction[i], 3)
    fields = ntuple(i -> u[i], 3)
    vars = (m, λ, μ)
    extexprs = ntuple(i -> F[i], 3)
    extfields = extexprs
    extvars = extexprs
    coordinates = (x, y, z)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars,
        coordinates, ∂, ∂²
end


function famousEquation(::Val{:eq_2DsismoFreqIsoHetero})
    # 2D (P-SV, plane strain) isotropic elastic equation in the frequency domain
    # (added 2026-12-18, dev/geodynamica_dec2026 flute), the 2-D version of
    # 3DsismoFreqIsoHetero, Fourier convention e^{iωt}:
    #     m u - ∇·(C:∇u) = F,   e.g. m = -ρω² + iωργ
    # coordinates (x, y): y is the second (vertical) axis. m, λ and μ are spatial
    # fields, so the operator is LINEAR in (m, λ, μ): A(ω) = -ω² M[ρ] + iω M[ργ] + K[λ, μ]
    # without re-assembling per frequency. μ = 0 gives an inviscid fluid in the
    # displacement formulation (λ = ρc²).
    @variables m(x,y) (C(x,y))[1:2,1:2,1:2,1:2]
    @variables u(x,y)[1:2] F(x,y)[1:2]
    @variables λ(x,y) μ(x,y)
    δ = Matrix(I, 2, 2)
    @tullio C[i,j,k,l] := λ * δ[i,j]*δ[k,l] +
        μ*(δ[i,k]*δ[j,l] + δ[i,l]*δ[j,k])
    @tullio traction[i] := ∇₂[j](C[i,j,k,l] * ∇₂[l](u[k]))

    exprs = ntuple(i -> m * u[i] - traction[i], 2)
    fields = ntuple(i -> u[i], 2)
    vars = (m, λ, μ)
    extexprs = ntuple(i -> F[i], 2)
    extfields = extexprs
    extvars = extexprs
    coordinates = (x, y)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars,
        coordinates, ∂, ∂²
end


function famousEquation(::Val{:eq_2Dgoundwater})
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
function famousEquation(::Val{:eq_2DrayleighBenardLinear})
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

function famousEquation(::Val{:eq_highSchoolProblem})
    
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
# Geophysical gallery for the Geodynamica flexOPT.jl paper (added 2026-12-17):
# ERT (DC resistivity), ground-penetrating radar and InSAR (static elasticity).
# Same conventions as above: material fields are spatial, sources are `ext`.
# ---------------------------------------------------------------------------

"""
3-D DC resistivity (ERT), potential φ for a current injection I:

    ∇·(σ ∇φ) = -I δ(x - xₛ)      (f = -I δ, given numerically)

σ(x,y,z) is the electrical conductivity (S/m). Same operator as a
heterogeneous 3-D Poisson problem; apparent resistivities come from
differences of φ between potential electrodes.
"""
function famousEquation(::Val{:eq_3DresistivityERT})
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
vars = (σ, s) with s = k² σ filled numerically, one assembly per k.
"""
function famousEquation(::Val{:eq_2p5DresistivityERT})
    @variables σ(x,z) φ(x,z) f(x,z) s(x,z)
    exprs = ∂x(σ*∂x(φ)) + ∂z(σ*∂z(φ)) - s*φ        # s = k² σ
    fields = φ
    vars = (σ, s)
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
function famousEquation(::Val{:eq_2DradarTMTime})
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

    m E - ∂x(ν ∂x E) - ∂z(ν ∂z E) = f,   m = -ω² ε + iωσ

As for `3DsismoFreqIsoHetero`, the operator is linear in (m, ν): assemble
M (m = 1) and K (ν) once and form A(ω) = -ω² M[ε] + iω M[σ] + K[ν].
"""
function famousEquation(::Val{:eq_2DradarTMFreq})
    @variables m(x,z) ν(x,z) E(x,z) f(x,z)
    exprs = m*E - ∂x(ν*∂x(E)) - ∂z(ν*∂z(E))
    fields = E
    vars = (m, ν)
    extexprs = f
    extfields = f
    extvars = f
    coordinates = (x, z)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars, coordinates, ∂, ∂²
end

"""
3-D isotropic static elasticity (InSAR / GNSS deformation):

    -∇·(C:∇u) = F

λ, μ spatial fields. F is a body-force equivalent of the source
(Mogi point inflation: isotropic moment tensor; Okada fault: double couple),
free surface on top. The InSAR observable is the line-of-sight projection
u·ŝ of u at the surface (post-processing, not part of the PDE).
Identical to `3DsismoFreqIsoHetero` with m = 0.
"""
function famousEquation(::Val{:eq_3DelastostaticIsoHetero})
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


"""
3-D general anisotropic elastic waves, time domain, body force (Geodynamica gallery, 2026-12-17):
21 independent stiffnesses c_IJ (Voigt, I ≤ J), all spatial fields.

    ρ ∂t²u_i − ∂_j(C_ijkl ∂_l u_k) = F_i,      C_ijkl = c_{V(ij) V(kl)}

V(11)=1, V(22)=2, V(33)=3, V(23)=4, V(13)=5, V(12)=6. vars = (ρ, c11, c12, …, c66).
"""
function famousEquation(::Val{:eq_3DsismoTimeAnisoHetero})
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
# constant or varying in space. helpers/transverseIsotropy.jl fills the c_IJ arrays.
#
# The elastic 3-D time-domain case is "3DsismoTimeAnisoHetero" above.
# ---------------------------------------------------------------------------

const _VOIGT = [1 6 5; 6 2 4; 5 4 3]                      # Voigt index of (i, j)

"Symbolic material field `name` depending on the spatial coordinates."
_materialField(name, coords) =
    only(@variables $(Symbol(name))(coords...))

"""
    _anisotropicSystem(dim; domain, L=0, copies=1)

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
function _anisotropicSystem(dim::String; domain::Symbol=:time, L::Int=0, copies::Int=1)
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
        _materialField(name, space)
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

"""
2-D (x,z) P-SV waves, anisotropic, time domain. vars = (ρ, c11, c15, c13, c55, c35, c33)
(order as in `famousEquations(...)[1].vars`). Symmetry vector in the x-z plane; an out-of-plane
vector couples P-SV and SH: use the 2.5-D entry with two copies and k = 0.
"""
famousEquation(::Val{:eq_2DsismoTimeAnisoHetero}) = _anisotropicSystem("2D")
"2-D P-SV, frequency domain: m u - ∇·(C:∇u) = F. Complex c_IJ(ω): viscoelastic."
famousEquation(::Val{:eq_2DsismoFreqAnisoHetero}) = _anisotropicSystem("2D"; domain=:freq)

"""
2.5-D (x,z medium, e^{iky}) anisotropic waves, time domain, three components (u_x, u_y/i, u_z).
Symmetry vector in the x-z plane or along y (the system is then real).
"""
famousEquation(::Val{:eq_2p5DsismoTimeAnisoHetero}) = _anisotropicSystem("2p5D")
"Same with any symmetry vector: real and imaginary parts are coupled, twice as many unknowns."
famousEquation(::Val{:eq_2p5DsismoTimeAnisoGeneralHetero}) = _anisotropicSystem("2p5D"; copies=2)
"2.5-D, frequency domain, symmetry vector in the x-z plane or along y."
famousEquation(::Val{:eq_2p5DsismoFreqAnisoHetero}) = _anisotropicSystem("2p5D"; domain=:freq)
"2.5-D, frequency domain, any symmetry vector."
famousEquation(::Val{:eq_2p5DsismoFreqAnisoGeneralHetero}) =
    _anisotropicSystem("2p5D"; domain=:freq, copies=2)

"3-D, frequency domain, 21 constants. Complex c_IJ(ω): viscoelastic."
famousEquation(::Val{:eq_3DsismoFreqAnisoHetero}) = _anisotropicSystem("3D"; domain=:freq)

# Viscoelastic, time domain, L = 1, 2, 3 relaxation mechanisms: "2DsismoTimeAnisoViscoL2Hetero", ...
for L in 1:3
    @eval famousEquation(::Val{$(QuoteNode(Symbol("eq_2DsismoTimeAnisoViscoL$(L)Hetero")))}) =
        _anisotropicSystem("2D"; L=$L)
    @eval famousEquation(::Val{$(QuoteNode(Symbol("eq_2p5DsismoTimeAnisoViscoL$(L)Hetero")))}) =
        _anisotropicSystem("2p5D"; L=$L)
    @eval famousEquation(::Val{$(QuoteNode(Symbol("eq_2p5DsismoTimeAnisoGeneralViscoL$(L)Hetero")))}) =
        _anisotropicSystem("2p5D"; L=$L, copies=2)
    @eval famousEquation(::Val{$(QuoteNode(Symbol("eq_3DsismoTimeAnisoViscoL$(L)Hetero")))}) =
        _anisotropicSystem("3D"; L=$L)
end
