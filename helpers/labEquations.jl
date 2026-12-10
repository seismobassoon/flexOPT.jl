# helpers/labEquations.jl -- PDEs of the M2 "Problème inverse" lab (Jan. 2027), Claude-authored.
#
# Nothing in src/ is touched: Julia dispatches famousEquations(name) on Val(Symbol("eq_"*name)),
# so new methods of flexOPT.famousEquation added here are found by makeOPTsemiSymbolic exactly
# like the gallery entries of src/motorsOPT/famousEquations.jl.
#
# Every heterogeneous equation comes in three FORMS, so that students can see what the
# derivatives of the material variables do (the playground only uses :frozen):
#
#   :div       ∇·(μ∇u)                      outer divergence kept: with the default weak form,
#                                           it is integrated by parts onto the test function
#   :expanded  μ∇²u + ∂xμ ∂xu + ∂zμ ∂zu     the same physics written out: the material
#                                           derivatives are approximated through the Taylor
#                                           expansion of μ (no integration by parts)
#   :frozen    μ∇²u                         the playground form: ∇μ dropped. Different physics
#                                           (wrong reflection coefficients). Symmetric only for the
#                                           1/μ-weighted inner product: G(A,B)/G(B,A) = μ(B)/μ(A),
#                                           exact reciprocity only when A and B share a material
#
# Names: "lab2D_<pde>_<form>", e.g. famousEquations("lab2D_SH_div"). Coordinates (x, z, t).
#
#   SH        ρ ∂t²u − ∇·(μ∇u) = f                     acoustic / SH waves (ρ, μ)
#   GPR       ε ∂t²E + σ ∂tE − ∇·(ν∇E) = f             Maxwell TE, ν = 1/μ_magnetic (ε, σ, ν)
#   diffusion c ∂tu − ∇·(K∇u) = f                      heat, groundwater, low-frequency EM (c, K)
#   advdiff   ∂tC + vx ∂xC + vz ∂zC − ∇·(K∇C) = f      methane plume (vx, vz, K): never self-adjoint
#   helmholtz ρω²u + ∇·(μ∇u) = f                       frequency domain (ρ, μ, ω; ω may be complex)
#   static    −∇·(C:∇u) = F, plane strain              InSAR / Mogi elastostatics (λ, μ), no t
#   elastic   ρ ∂t²u − ∇·(C:∇u) = F                    P-SV waves (ρ, λ, μ)

using Symbolics, LinearAlgebra, Tullio

const LAB_FORMS = (:div, :expanded, :frozen)
const LAB_PDES = (:SH, :GPR, :diffusion, :advdiff, :helmholtz, :static, :elastic)

# ∇·(a∇u) in the three forms; a and u are Symbolics functions of (x, z, ...)
function _labDivGrad(a, u, form::Symbol)
    form === :div && return ∂x(a * ∂x(u)) + ∂z(a * ∂z(u))
    form === :expanded && return a * (∂x²(u) + ∂z²(u)) + ∂x(a) * ∂x(u) + ∂z(a) * ∂z(u)
    form === :frozen && return a * (∂x²(u) + ∂z²(u))
    throw(ArgumentError("form must be one of $(LAB_FORMS)"))
end

# ∇·(C:∇u)_i for isotropic plane strain in the three forms
function _labTraction(λ, μ, u, form::Symbol)
    ∇ = (∂x, ∂z)
    if form === :frozen
        # λ, μ pulled out of the derivatives: (λ+μ)∇(∇·u) + μ∇²u
        divu = ∂x(u[1]) + ∂z(u[2])
        return ntuple(i -> (λ + μ) * ∇[i](divu) + μ * (∂x²(u[i]) + ∂z²(u[i])), 2)
    end
    δ = Matrix(I, 2, 2)
    C(i, j, k, l) = λ * δ[i, j] * δ[k, l] + μ * (δ[i, k] * δ[j, l] + δ[i, l] * δ[j, k])
    tr = ntuple(i -> sum(∇[j](sum(C(i, j, k, l) * ∇[l](u[k]) for k in 1:2, l in 1:2)) for j in 1:2), 2)
    form === :div && return tr
    form === :expanded && return Symbolics.expand_derivatives.(tr)
    throw(ArgumentError("form must be one of $(LAB_FORMS)"))
end

function _labEquation(pde::Symbol, form::Symbol)
    if pde === :SH
        @variables ρ(x, z) μ(x, z) u(x, z, t) f(x, z, t)
        exprs = ρ * ∂t²(u) - _labDivGrad(μ, u, form); fields = u; vars = (ρ, μ)
        ext = f; coordinates = (x, z, t)
    elseif pde === :GPR
        @variables ε(x, z) σ(x, z) ν(x, z) E(x, z, t) f(x, z, t)
        exprs = ε * ∂t²(E) + σ * ∂t(E) - _labDivGrad(ν, E, form); fields = E; vars = (ε, σ, ν)
        ext = f; coordinates = (x, z, t)
    elseif pde === :diffusion
        @variables c(x, z) K(x, z) u(x, z, t) f(x, z, t)
        exprs = c * ∂t(u) - _labDivGrad(K, u, form); fields = u; vars = (c, K)
        ext = f; coordinates = (x, z, t)
    elseif pde === :advdiff
        @variables vx(x, z) vz(x, z) K(x, z) C(x, z, t) f(x, z, t)
        exprs = ∂t(C) + vx * ∂x(C) + vz * ∂z(C) - _labDivGrad(K, C, form); fields = C; vars = (vx, vz, K)
        ext = f; coordinates = (x, z, t)
    elseif pde === :helmholtz
        @variables ρ(x, z) μ(x, z) ω u(x, z) f(x, z)
        exprs = ρ * ω^2 * u + _labDivGrad(μ, u, form); fields = u; vars = (ρ, μ, ω)
        ext = f; coordinates = (x, z)
    elseif pde === :static
        @variables λ(x, z) μ(x, z) u(x, z)[1:2] F(x, z)[1:2]
        tr = _labTraction(λ, μ, u, form)
        exprs = (-tr[1], -tr[2]); fields = (u[1], u[2]); vars = (λ, μ)
        ext = (F[1], F[2]); coordinates = (x, z)
    elseif pde === :elastic
        @variables ρ(x, z) λ(x, z) μ(x, z) u(x, z, t)[1:2] F(x, z, t)[1:2]
        tr = _labTraction(λ, μ, u, form)
        exprs = (ρ * ∂t²(u[1]) - tr[1], ρ * ∂t²(u[2]) - tr[2]); fields = (u[1], u[2]); vars = (ρ, λ, μ)
        ext = (F[1], F[2]); coordinates = (x, z, t)
    else
        throw(ArgumentError("pde must be one of $(LAB_PDES)"))
    end
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, ext, ext, ext, coordinates, ∂, ∂²
end

for pde in LAB_PDES, form in LAB_FORMS
    tag = Symbol("eq_lab2D_$(pde)_$(form)")
    @eval flexOPT.famousEquation(::Val{$(QuoteNode(tag))}) = _labEquation($(QuoteNode(pde)), $(QuoteNode(form)))
end

"Names of all lab equations, for famousEquations(name)."
labEquationNames() = ["lab2D_$(p)_$(f)" for p in LAB_PDES for f in LAB_FORMS]
