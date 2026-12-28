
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
