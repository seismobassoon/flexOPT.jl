# dev/pegs_dec2026/selfGravityEntry.jl -- PROTOTYPE of a famousEquations entry (evaluated INSIDE module
# flexOPT by run.jl with Base.include(flexOPT, this file); src/ is not modified). Written exactly as it
# would appear in src/motorsOPT/famousEquations.jl, to be moved there once validated and approved.

function famousEquation(::Val{:eq_2DsismoFreqSelfGravity})
    # 2D (P-SV, plane strain) elastic waves WITH SELF-GRAVITATION, frequency domain, e^{iωt}
    # (added 2026-12-18, dev/pegs_dec2026, prompt elasto-gravity signals):
    #     m u − ∇·(C:∇u) + κ ∇ψ = F            (momentum; κ = 4πG ρ0 ρ, m = −ρω² + iωργ)
    #     ∇²ψ + ∇·(r u) = F₃                     (Poisson for the perturbed potential, r = ρ/ρ0)
    # ψ is the perturbed gravitational potential in units of 4πGρ0: φ₁ = 4πG ρ0 ψ, δg = −∇φ₁.
    # ψ is solved EVERYWHERE (also where ρ = 0, e.g. air: r = 0 there), so the gravity change is
    # computed ahead of the P front and outside the medium. Background-gravity terms (g₀) are not
    # included in this entry (infinite or g₀-free media); κ = 0 switches the feedback of φ₁ on the
    # motion off (Cowling-like, as in Harms et al. 2015). y is the second (vertical) axis.
    @variables m(x,y) (C(x,y))[1:2,1:2,1:2,1:2]
    @variables u(x,y)[1:2] ψ(x,y) F(x,y)[1:3]
    @variables λ(x,y) μ(x,y) κ(x,y) r(x,y)
    δ = Matrix(I, 2, 2)
    @tullio C[i,j,k,l] := λ * δ[i,j]*δ[k,l] +
        μ*(δ[i,k]*δ[j,l] + δ[i,l]*δ[j,k])
    @tullio traction[i] := ∇₂[j](C[i,j,k,l] * ∇₂[l](u[k]))

    exprs = (m * u[1] - traction[1] + κ * ∇₂[1](ψ),
             m * u[2] - traction[2] + κ * ∇₂[2](ψ),
             ∇₂[1](∇₂[1](ψ)) + ∇₂[2](∇₂[2](ψ)) + ∇₂[1](r * u[1]) + ∇₂[2](r * u[2]))
    fields = (u[1], u[2], ψ)
    vars = (m, λ, μ, κ, r)
    extexprs = (F[1], F[2], F[3])
    extfields = extexprs
    extvars = extexprs
    coordinates = (x, y)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, fields, vars, extexprs, extfields, extvars,
        coordinates, ∂, ∂²
end
