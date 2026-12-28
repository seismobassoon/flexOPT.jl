using Symbolics
using StaticArrays
using LinearAlgebra

export FreeSurfacePointSet, CerjanBoundarySpec, BoundaryConditionSet
export famousBoundaryConditions, free_surface_points
export cerjan_padding, boundary_geometry
export velocitySponge, applyVelocitySponge!, operator_cerjan_damping

"""
    FreeSurfacePointSet(points, normals)

Material-grid points where the traction-free condition is applied. Normals are
stored separately from `GeoPoint`, in the same order as `points`, so geographic
coordinates remain immutable and reusable.
"""
struct FreeSurfacePointSet{N,T<:Real}
    points::Vector{CartesianIndex{N}}
    normals::Vector{SVector{N,T}}
    function FreeSurfacePointSet(points::Vector{CartesianIndex{N}},
                                 normals::Vector{SVector{N,T}}) where {N,T<:Real}
        length(points) == length(normals) ||
            throw(DimensionMismatch("free-surface points and normals differ"))
        all(normal -> isapprox(norm(normal), 1; atol=1e-6), normals) ||
            throw(ArgumentError("free-surface normals must be unit vectors"))
        new{N,T}(points, normals)
    end
end

"""
    CerjanBoundarySpec(lower, upper; damping=0.0053, kind=:velocity)

Number of grid points appended on the lower and upper side of every spatial
axis. For example, a 2D x-z model with no absorbing layer above the physical
free surface can use `lower=(12, 12), upper=(12, 0)`.

`kind` says what the absorbing layer damps, with the per-step factor
G = exp(-damping * dist²) (dist = distance in cells to the physical box):

* `:velocity` (default since 9 Dec 2026): the operator is built WITHOUT weights,
  and the time marcher damps only the increment on the padding nodes after every
  step, u ← u_prev + G (u − u_prev) (`velocitySponge`, `applyVelocitySponge!`).
  A static field is left untouched (as Stacey in SPECFEM3D).
* `:displacement` (the previous behaviour): the weights multiply the past
  displacements inside the operator. At long periods (wavelength longer than the
  layer) this pulls the field back to zero like a spring and the box rings after
  the direct wave (dev/rawil_dec2026 and dev/asama_dec2026, 9 Dec 2026).
"""
struct CerjanBoundarySpec{N,T<:Real}
    lower::NTuple{N,Int}
    upper::NTuple{N,Int}
    damping::T
    kind::Symbol
    function CerjanBoundarySpec(
        lower::NTuple{N,Int},
        upper::NTuple{N,Int};
        damping::T=0.0053,
        kind::Symbol=:velocity,
    ) where {N,T<:Real}
        all(>=(0), lower) && all(>=(0), upper) ||
            throw(ArgumentError("Cerjan widths must be non-negative"))
        damping >= 0 || throw(ArgumentError("Cerjan damping must be non-negative"))
        kind in (:velocity, :displacement) ||
            throw(ArgumentError("Cerjan kind must be :velocity or :displacement"))
        new{N,T}(lower, upper, damping, kind)
    end
end

"damping put inside the operator: 0 for the velocity sponge (it acts in the time marcher)"
operator_cerjan_damping(spec::CerjanBoundarySpec) =
    spec.kind === :displacement ? spec.damping : zero(spec.damping)

"""
    velocitySponge(spec, wholeShape) -> (idx, G) or nothing

Padding nodes of the whole grid (linear indices, physical box + `spec` padding)
and their per-step factor G = exp(-damping * dist²). `nothing` for
`kind = :displacement` (the weights are then inside the operator).
"""
function velocitySponge(spec::CerjanBoundarySpec{N}, wholeShape::NTuple{N,Int}) where {N}
    spec.kind === :velocity || return nothing
    inner = ntuple(d -> wholeShape[d] - spec.lower[d] - spec.upper[d], N)
    all(>(0), inner) || throw(DimensionMismatch("grid $wholeShape is smaller than the Cerjan padding"))
    LI = LinearIndices(wholeShape)
    idx = Int[]
    G = Float64[]
    for I in CartesianIndices(wholeShape)
        d2 = 0
        for d in 1:N
            p = I[d] - spec.lower[d]                       # 1..inner[d] inside the box
            d2 += max(0, 1 - p, p - inner[d])^2
        end
        d2 > 0 || continue
        push!(idx, LI[I])
        push!(G, exp(-Float64(spec.damping) * d2))
    end
    (idx=idx, G=G)
end

"""
    applyVelocitySponge!(u, uPrevious, sponge, NpointsSpace, NField)

u ← u_prev + G (u − u_prev) on the padding nodes; `u` and `uPrevious` are laid
out field by field (point + NpointsSpace (field − 1)). No-op for `nothing`.
"""
function applyVelocitySponge!(u::AbstractVector, uPrevious::AbstractVector, sponge,
                              NpointsSpace::Integer, NField::Integer)
    sponge === nothing && return u
    @inbounds for c in 1:NField
        offset = (c - 1) * NpointsSpace
        for (k, i) in enumerate(sponge.idx)
            j = i + offset
            u[j] = uPrevious[j] + sponge.G[k] * (u[j] - uPrevious[j])
        end
    end
    u
end

Base.@kwdef struct BoundaryConditionSet{F,C,M}
    free_surface::F = nothing
    cerjan::C = nothing
    material_mask::M = nothing
    free_surface_mode::Symbol = :zero_traction_flux
end

cerjan_padding(spec::CerjanBoundarySpec{N}) where {N} =
    permutedims(hcat(collect(spec.lower), collect(spec.upper)))

"""
    famousBoundaryConditions("elasticTractionFree2D")
    famousBoundaryConditions("elasticTractionFree3D")

Return symbolic boundary residuals, fields, material/normal variables and local
coordinates, following the same gallery pattern as `famousEquations`.
"""
function famousBoundaryConditions(name::AbstractString)
    return famousBoundaryCondition(Val(Symbol("bc_" * name)))
end

function famousBoundaryCondition(::Val{:bc_elasticTractionFree2D})
    @variables x z t
    @variables λ(x,z) μ(x,z) ux(x,z,t) uz(x,z,t) nx(x,z) nz(x,z)
    divergence = Differential(x)(ux) + Differential(z)(uz)
    σxx = λ * divergence + 2μ * Differential(x)(ux)
    σzz = λ * divergence + 2μ * Differential(z)(uz)
    σxz = μ * (Differential(z)(ux) + Differential(x)(uz))
    residuals = (
        σxx * nx + σxz * nz,
        σxz * nx + σzz * nz,
    )
    return (
        residuals=residuals,
        fields=(ux, uz),
        vars=(λ, μ, nx, nz),
        normals=(nx, nz),
        coordinates=(x, z, t),
        name=:elasticTractionFree2D,
    )
end

# Standard famousEquations interface, so the boundary receives its own OPT
# recipe through makeOPTsemiSymbolic just like a volume PDE.
function famousEquation(::Val{:eq_elasticTractionFree2D})
    @variables x z t
    @variables λ(x,z) μ(x,z) ux(x,z,t) uz(x,z,t)
    @variables nx(x,z) nz(x,z) gx(x,z,t) gz(x,z,t)
    divergence = Differential(x)(ux) + Differential(z)(uz)
    σxx = λ * divergence + 2μ * Differential(x)(ux)
    σzz = λ * divergence + 2μ * Differential(z)(uz)
    σxz = μ * (Differential(z)(ux) + Differential(x)(uz))
    exprs = (
        σxx * nx + σxz * nz,
        σxz * nx + σzz * nz,
    )
    fields = (ux, uz)
    vars = (λ, μ, nx, nz)
    extexprs = (gx, gz)
    extfields = (gx, gz)
    extvars = (gx, gz)
    coordinates = (x, z, t)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars,
           coordinates, ∂, ∂²
end

function famousBoundaryCondition(::Val{:bc_elasticTractionFree3D})
    @variables x y z t
    @variables λ(x,y,z) μ(x,y,z) u(x,y,z,t)[1:3]
    @variables n(x,y,z)[1:3]
    coordinates = (x, y, z)
    divergence = sum(Differential(coordinates[k])(u[k]) for k in 1:3)
    σ = Matrix{Any}(undef, 3, 3)
    for i in 1:3, j in 1:3
        σ[i,j] = (i == j ? λ * divergence : 0) +
                 μ * (Differential(coordinates[j])(u[i]) +
                      Differential(coordinates[i])(u[j]))
    end
    residuals = ntuple(i -> sum(σ[i,j] * n[j] for j in 1:3), 3)
    return (
        residuals=residuals,
        fields=Tuple(u),
        vars=(λ, μ, Tuple(n)...),
        normals=Tuple(n),
        coordinates=(x, y, z, t),
        name=:elasticTractionFree3D,
    )
end

# ------------------------------------------------------------------------------------------------
# Interface and boundary conditions of the gallery (added 2026-12-20 with Nobuaki Fuji's OK). Same
# NamedTuple pattern as above: `residuals` vanish ON Γ; `normals` is the unit normal n (its direction is
# stated per entry); `sides` names the side of each field when Γ separates two media; `implementation`
# says where flexOPT imposes the condition. Every condition is written with the exact normal: on a
# curved or tilted Γ nothing is assumed about the grid axes.

"2-D local stress of an isotropic medium (helper of the entries below)"
function _stress2D(λ, μ, ux, uz, x, z)
    d = Differential(x)(ux) + Differential(z)(uz)
    return (λ * d + 2μ * Differential(x)(ux), λ * d + 2μ * Differential(z)(uz),
            μ * (Differential(z)(ux) + Differential(x)(uz)))          # σxx, σzz, σxz
end

function famousBoundaryCondition(::Val{:bc_fluidSolidUChi2D})
    # solid u (side s) | fluid displacement potential χ (side f), u_f = ∇χ, p = −ρ_f ∂t²χ; n points from the
    # solid into the fluid. Dynamic: σ·n = −p n; kinematic: u_f·n = u·n.
    @variables x z t
    @variables λ(x,z) μ(x,z) ρf(x,z) ux(x,z,t) uz(x,z,t) χ(x,z,t) nx(x,z) nz(x,z)
    σxx, σzz, σxz = _stress2D(λ, μ, ux, uz, x, z)
    χtt = Differential(t)(Differential(t)(χ))
    residuals = (
        σxx * nx + σxz * nz - ρf * χtt * nx,
        σxz * nx + σzz * nz - ρf * χtt * nz,
        Differential(x)(χ) * nx + Differential(z)(χ) * nz - (ux * nx + uz * nz),
    )
    return (residuals=residuals, fields=(ux, uz, χ), sides=(:solid, :solid, :fluid),
        vars=(λ, μ, ρf, nx, nz), normals=(nx, nz), coordinates=(x, z, t),
        name=:fluidSolidUChi2D,
        implementation="src/cutCells/ghostBoundaries.jl (ghosts, uChiSystem)")
end

function famousBoundaryCondition(::Val{:bc_fluidSolidUPFreq2D})
    # solid u | fluid pressure p, frequency domain (e^{iωt}); n from the solid into the fluid.
    # σ·n = −p n;  ∂p/∂n = ρ_f ω² u·n  (Euler equation: ∇p = ρ_f ω² u_f)
    @variables x z
    @variables λ(x,z) μ(x,z) ρf(x,z) ω ux(x,z) uz(x,z) p(x,z) nx(x,z) nz(x,z)
    σxx, σzz, σxz = _stress2D(λ, μ, ux, uz, x, z)
    residuals = (
        σxx * nx + σxz * nz + p * nx,
        σxz * nx + σzz * nz + p * nz,
        Differential(x)(p) * nx + Differential(z)(p) * nz - ρf * ω^2 * (ux * nx + uz * nz),
    )
    return (residuals=residuals, fields=(ux, uz, p), sides=(:solid, :solid, :fluid),
        vars=(λ, μ, ρf, ω, nx, nz), normals=(nx, nz), coordinates=(x, z),
        name=:fluidSolidUPFreq2D,
        implementation="src/fluidSolid (fluidSolidUP.jl, fluidSolidCut.jl)")
end

function famousBoundaryCondition(::Val{:bc_solidSolidWelded2D})
    # welded contact between solid A and solid B (each with its own λ, μ): [u] = 0, [σ·n] = 0
    @variables x z t
    @variables λA(x,z) μA(x,z) λB(x,z) μB(x,z) nx(x,z) nz(x,z)
    @variables uAx(x,z,t) uAz(x,z,t) uBx(x,z,t) uBz(x,z,t)
    aXX, aZZ, aXZ = _stress2D(λA, μA, uAx, uAz, x, z)
    bXX, bZZ, bXZ = _stress2D(λB, μB, uBx, uBz, x, z)
    residuals = (uAx - uBx, uAz - uBz,
        (aXX - bXX) * nx + (aXZ - bXZ) * nz, (aXZ - bXZ) * nx + (aZZ - bZZ) * nz)
    return (residuals=residuals, fields=(uAx, uAz, uBx, uBz), sides=(:A, :A, :B, :B),
        vars=(λA, μA, λB, μB, nx, nz), normals=(nx, nz), coordinates=(x, z, t),
        name=:solidSolidWelded2D,
        implementation="prototype (dev/cutCells/interfaceEigen.jl)")
end

function famousBoundaryCondition(::Val{:bc_oceanMassLoadFreq2D})
    # sea floor with the ocean replaced by its mass (rigid water column of height h, e^{iωt}), n upward
    # out of the rock: σ·n = ω² ρ_w h (u·n) n  (no shear traction)
    @variables x z
    @variables λ(x,z) μ(x,z) ρw h ω ux(x,z) uz(x,z) nx(x,z) nz(x,z)
    σxx, σzz, σxz = _stress2D(λ, μ, ux, uz, x, z)
    un = ux * nx + uz * nz
    residuals = (σxx * nx + σxz * nz + ω^2 * ρw * h * un * nx,
                 σxz * nx + σzz * nz + ω^2 * ρw * h * un * nz)
    return (residuals=residuals, fields=(ux, uz), vars=(λ, μ, ρw, h, ω, nx, nz),
        normals=(nx, nz),
        coordinates=(x, z), name=:oceanMassLoadFreq2D,
        implementation="explicit sea-floor rows (dev/geodynamica_dec2026)")
end

function famousBoundaryCondition(::Val{:bc_symmetryElastic2D})
    # mirror plane (normal n, tangent t = (−nz, nx)): u·n = 0, t·(σ·n) = 0
    @variables x z t
    @variables λ(x,z) μ(x,z) ux(x,z,t) uz(x,z,t) nx(x,z) nz(x,z)
    σxx, σzz, σxz = _stress2D(λ, μ, ux, uz, x, z)
    tx, tz = -nz, nx
    residuals = (ux * nx + uz * nz, tx * (σxx * nx + σxz * nz) + tz * (σxz * nx + σzz * nz))
    return (residuals=residuals, fields=(ux, uz), vars=(λ, μ, nx, nz), normals=(nx, nz),
        coordinates=(x, z, t), name=:symmetryElastic2D,
        implementation="mirror (even/odd) node rows")
end

function famousBoundaryCondition(::Val{:bc_acousticRigid2D})
    # rigid wall, symmetry axis or cork for a scalar field (pressure, potential): ∂p/∂n = 0
    @variables x z p(x,z) nx(x,z) nz(x,z)
    return (residuals=(Differential(x)(p) * nx + Differential(z)(p) * nz,),
        fields=(p,), vars=(nx, nz),
        normals=(nx, nz), coordinates=(x, z), name=:acousticRigid2D,
        implementation="ghostMapScalar (src/cutCells) or mirror rows")
end

function famousBoundaryCondition(::Val{:bc_pressureRelease2D})
    # open end (flute foot, embouchure hole) or water surface: p = 0
    @variables x z p(x,z)
    return (residuals=(p,), fields=(p,), vars=(), normals=(), coordinates=(x, z),
        name=:pressureRelease2D,
        implementation="pinned rows (pinRows)")
end

function famousBoundaryCondition(::Val{:bc_selfGravityInterface2D})
    # perturbed potential ψ (units 4πGρ0) of eq_2DsismoFreqSelfGravity across a density jump r⁻ | r⁺, n from − to +:
    # [ψ] = 0 and [∂ψ/∂n + r u·n] = 0 — the natural flux of ∇²ψ + ∇·(r u) = 0, so a grid running through
    # the jump with node-value r satisfies it weakly; ψ continues outside the medium (r = 0)
    @variables x z
    @variables rm(x,z) rp(x,z) ψm(x,z) ψp(x,z) ux(x,z) uz(x,z) nx(x,z) nz(x,z)
    un = ux * nx + uz * nz
    residuals = (ψm - ψp,
        (Differential(x)(ψp) - Differential(x)(ψm)) * nx +
        (Differential(z)(ψp) - Differential(z)(ψm)) * nz + (rp - rm) * un)
    return (residuals=residuals, fields=(ψm, ψp, ux, uz), sides=(:minus, :plus, :both, :both),
        vars=(rm, rp, nx, nz), normals=(nx, nz), coordinates=(x, z),
        name=:selfGravityInterface2D,
        implementation="natural (weak form, ψ solved everywhere)")
end

function famousBoundaryCondition(::Val{:bc_insulatingSurface3D})
    # DC resistivity: no current through the ground surface, σ ∂φ/∂n = 0 (n out of the ground);
    # flexOPT uses the image of the domain above the surface (even extension) for a flat surface
    @variables x y z σ(x,y,z) φ(x,y,z) n(x,y,z)[1:3]
    flux = σ * (Differential(x)(φ) * n[1] + Differential(y)(φ) * n[2] +
                Differential(z)(φ) * n[3])
    return (residuals=(flux,), fields=(φ,), vars=(σ, Tuple(n)...), normals=Tuple(n),
        coordinates=(x, y, z),
        name=:insulatingSurface3D, implementation="image (even) extension, flat surface")
end

"""
    famousCouplingSets() -> Dict

Separate, selectable media combinations (one physics per choice, Nobuaki Fuji's rule): each set lists the media
that are meshed and the boundary / interface conditions that close them. A user who wants no infrasound takes
"solidFree" or "solidFluid" and neither meshes nor computes the air. Time / frequency variants are named apart.
"""
famousCouplingSets() = Dict(
    "solidFree" => (media = (:solid,), conditions = ["elasticTractionFree2D"]),
    "solidFluidTime" => (media = (:solid, :fluid), conditions = ["elasticTractionFree2D", "fluidSolidUChi2D"]),
    "solidFluidFreq" => (media = (:solid, :fluid), conditions = ["elasticTractionFree2D", "fluidSolidUPFreq2D"]),
    "solidFluidAirTime" => (media = (:solid, :fluid, :air),
        conditions = ["fluidSolidUChi2D (solid | ocean, solid | core)", "fluidSolidUChi2D (solid | air)",
                      "acoustic welded ocean | air (continuity of p and u·n)", "absorbing top of the atmosphere"]),
    "solidFluidAirFreq" => (media = (:solid, :fluid, :air),
        conditions = ["fluidSolidUPFreq2D (solid | ocean, solid | core)", "fluidSolidUPFreq2D (solid | air)",
                      "acoustic welded ocean | air", "absorbing top of the atmosphere"]),
)

"Names of the gallery boundary / interface conditions (for listings)."
famousBoundaryConditionNames() = ["elasticTractionFree2D", "elasticTractionFree3D", "fluidSolidUChi2D",
    "fluidSolidUPFreq2D", "solidSolidWelded2D", "oceanMassLoadFreq2D", "symmetryElastic2D", "acousticRigid2D",
    "pressureRelease2D", "selfGravityInterface2D", "insulatingSurface3D"]

function _surface_height_indices(material::AbstractArray{Bool,2})
    nx, nz = size(material)
    indices = Vector{CartesianIndex{2}}(undef, nx)
    for i in 1:nx
        k = findlast(@view material[i, :])
        isnothing(k) && throw(ArgumentError("no material in column $i"))
        indices[i] = CartesianIndex(i, k)
    end
    return indices
end

function _surface_height_indices(material::AbstractArray{Bool,3})
    nx, ny, nz = size(material)
    indices = Matrix{CartesianIndex{3}}(undef, nx, ny)
    for j in 1:ny, i in 1:nx
        k = findlast(@view material[i, j, :])
        isnothing(k) && throw(ArgumentError("no material in column $((i,j))"))
        indices[i,j] = CartesianIndex(i, j, k)
    end
    return indices
end

@inline _difference(values, i, spacing) =
    i == firstindex(values) ? (values[i+1] - values[i]) / spacing :
    i == lastindex(values) ? (values[i] - values[i-1]) / spacing :
    (values[i+1] - values[i-1]) / (2spacing)

function free_surface_points(
    material::AbstractArray{Bool,2},
    spacing::NTuple{2,<:Real},
)
    dx, dz = spacing
    surface = _surface_height_indices(material)
    height = [index[2] * dz for index in surface]
    points = vec(surface)
    normals = SVector{2,Float64}[]
    for i in eachindex(height)
        dhdx = _difference(height, i, dx)
        push!(normals, normalize(SVector(-dhdx, 1.0)))
    end
    return FreeSurfacePointSet(points, normals)
end

function free_surface_points(
    material::AbstractArray{Bool,3},
    spacing::NTuple{3,<:Real},
)
    dx, dy, dz = spacing
    surface = _surface_height_indices(material)
    nx, ny = size(surface)
    height = [surface[i,j][3] * dz for i in 1:nx, j in 1:ny]
    points = vec(surface)
    normals = Vector{SVector{3,Float64}}(undef, length(points))
    linear = LinearIndices(surface)
    for j in 1:ny, i in 1:nx
        dhdx = _difference(@view(height[:,j]), i, dx)
        dhdy = _difference(@view(height[i,:]), j, dy)
        normals[linear[i,j]] = normalize(SVector(-dhdx, -dhdy, 1.0))
    end
    return FreeSurfacePointSet(points, normals)
end

"""
    boundary_geometry(material, spacing; cerjan=nothing)

Build the complete geometry object passed to `numericalOperatorConstruction`.
"""
function boundary_geometry(material::AbstractArray{Bool,N},
                           spacing::NTuple{N,<:Real};
                           cerjan=nothing,
                           free_surface_mode::Symbol=:zero_traction_flux) where {N}
    free = free_surface_points(material, spacing)
    if !isnothing(cerjan)
        cerjan isa CerjanBoundarySpec{N} ||
            throw(DimensionMismatch("Cerjan specification dimension differs"))
    end
    free_surface_mode in (
        :zero_traction_flux, :traction, :dietrich, :pinned_void,
    ) ||
        throw(ArgumentError(
            "free_surface_mode must be :zero_traction_flux, :traction, " *
            ":dietrich or :pinned_void",
        ))
    return BoundaryConditionSet(
        free_surface=free,
        cerjan=cerjan,
        material_mask=BitArray(material),
        free_surface_mode=free_surface_mode,
    )
end


# ===============================================================================================================
# Reorganisation (DRAFT in dev/famousReorg_dec2026, 28 Dec 2026): boundary conditions with R1/R3 mass fields.
# No ω in @variables: the ω-dependent coefficient is one interface field filled numerically for each ω by the
# problem (famousProblems), with the same −ω² convention as the entries. The ω versions above are kept unchanged.
# ===============================================================================================================

function famousBoundaryCondition(::Val{:bc_fluidSolidUPFreq2D_m})
    # solid u | fluid pressure p, frequency domain (e^{iωt}); n from the solid into the fluid.
    # σ·n = −p n;  ∂p/∂n + ρfω² u·n = 0  with the field ρfω² = −ρ_f ω²  (Euler: ∇p = ρ_f ω² u_f)
    @variables x z
    @variables λ(x,z) μ(x,z) ρfω²(x,z) ux(x,z) uz(x,z) p(x,z) nx(x,z) nz(x,z)
    σxx, σzz, σxz = _stress2D(λ, μ, ux, uz, x, z)
    residuals = (
        σxx * nx + σxz * nz + p * nx,
        σxz * nx + σzz * nz + p * nz,
        Differential(x)(p) * nx + Differential(z)(p) * nz + ρfω² * (ux * nx + uz * nz),
    )
    return (residuals=residuals, fields=(ux, uz, p), sides=(:solid, :solid, :fluid),
        vars=(λ, μ, ρfω², nx, nz), normals=(nx, nz), coordinates=(x, z),
        name=:fluidSolidUPFreq2D_m,
        implementation="src/fluidSolid (fluidSolidUP.jl, fluidSolidCut.jl)")
end

function famousBoundaryCondition(::Val{:bc_oceanMassLoadFreq2D_m})
    # sea floor with the ocean replaced by its mass (rigid water column of height h, e^{iωt}), n upward out of
    # the rock: σ·n − mwh (u·n) n = 0 with the field mwh = −ω² ρ_w h  (no shear traction)
    @variables x z
    @variables λ(x,z) μ(x,z) mwh(x,z) ux(x,z) uz(x,z) nx(x,z) nz(x,z)
    σxx, σzz, σxz = _stress2D(λ, μ, ux, uz, x, z)
    un = ux * nx + uz * nz
    residuals = (σxx * nx + σxz * nz - mwh * un * nx,
                 σxz * nx + σzz * nz - mwh * un * nz)
    return (residuals=residuals, fields=(ux, uz), vars=(λ, μ, mwh, nx, nz), normals=(nx, nz),
        coordinates=(x, z), name=:oceanMassLoadFreq2D_m,
        implementation="explicit sea-floor rows (dev/geodynamica_dec2026)")
end

function famousBoundaryCondition(::Val{:bc_solidSolidWelded1D})
    # welded contact of two 1-D layers A | B (each with its own μ), n = +1 from A to B: [u] = 0, [μ u'] = 0
    @variables x
    @variables μA(x) μB(x) uA(x) uB(x)
    residuals = (uA - uB, μA * Differential(x)(uA) - μB * Differential(x)(uB))
    return (residuals=residuals, fields=(uA, uB), sides=(:A, :B), vars=(μA, μB), normals=(), coordinates=(x,),
        name=:solidSolidWelded1D, implementation="Nitsche-OPT (src/cutCells/nitscheInterfaces.jl, nitscheWeldedBlocks)")
end

function famousBoundaryCondition(::Val{:bc_fluidSolidQ1D})
    # 1-D spherical solid (U, V) | fluid q = P/ω (Geller & Ohminato 1994), at radius r_b, n from the solid into the
    # fluid: σ_rr = −P = −ω q (r²-weighted: r²σ_rr + ω r² q = 0), σ_rθ = 0, and the fluid's natural flux
    # r² q'/ρ = ω r² U. The ω of both terms is an interface coefficient filled by the problem (R3).
    @variables x
    @variables U(x) q(x) Cr²(x) Fr(x) kFr(x) V(x) Pr²(x) ωr²(x)
    residuals = (Cr² * Differential(x)(U) + 2 * Fr * U - kFr * V + ωr² * q,
                 Pr² * Differential(x)(q) - ωr² * U)
    return (residuals=residuals, fields=(U, V, q), sides=(:solid, :solid, :fluid), vars=(Cr², Fr, kFr, Pr², ωr²),
        normals=(), coordinates=(x,), name=:fluidSolidQ1D,
        implementation="shared node, natural terms (dev/spherical1Delastic/lib/elastic1D.jl)")
end

function famousBoundaryCondition(::Val{:bc_fluidSolidUPFreq3D_m})
    # 3-D solid u | fluid pressure p, frequency domain; n from the solid into the fluid:
    # σ·n = −p n,  ∂p/∂n + ρfω² u·n = 0 with ρfω² = −ρ_f ω²
    @variables x y z
    @variables λ(x,y,z) μ(x,y,z) ρfω²(x,y,z) u(x,y,z)[1:3] p(x,y,z) n(x,y,z)[1:3]
    X = (x, y, z)
    dv = sum(Differential(X[k])(u[k]) for k in 1:3)
    σ = [(i == j ? λ * dv : 0) + μ * (Differential(X[j])(u[i]) + Differential(X[i])(u[j])) for i in 1:3, j in 1:3]
    residuals = (ntuple(i -> sum(σ[i, j] * n[j] for j in 1:3) + p * n[i], 3)...,
        sum(Differential(X[k])(p) * n[k] for k in 1:3) + ρfω² * sum(u[k] * n[k] for k in 1:3))
    return (residuals=residuals, fields=(Tuple(u)..., p), sides=(:solid, :solid, :solid, :fluid),
        vars=(λ, μ, ρfω², Tuple(n)...), normals=Tuple(n), coordinates=X, name=:fluidSolidUPFreq3D_m,
        implementation="to write (3-D cut u–p, after src/fluidSolid/fluidSolidCut.jl)")
end

function famousBoundaryCondition(::Val{:bc_pressureRelease3D})
    # water surface or open end in 3-D: p = 0
    @variables x y z p(x,y,z)
    return (residuals=(p,), fields=(p,), vars=(), normals=(), coordinates=(x, y, z),
        name=:pressureRelease3D, implementation="pinned rows (pinRows) or ghostMapScalar")
end
