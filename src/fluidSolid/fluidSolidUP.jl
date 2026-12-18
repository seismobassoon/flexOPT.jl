# src/fluidSolid/fluidSolidUP.jl -- frequency-domain fluid–solid coupling with PRESSURE in the fluid and
# DISPLACEMENT in the solid ("u + P"), on one regular grid, 2-D and 3-D, from the OPT3 elastic recipes
# "2DsismoFreqIsoHetero" / "3DsismoFreqIsoHetero" only (no extra famousEquations entry).
# Installed 2026-12-18 with Nobuaki Fuji's OK (API of dev/japanTrench_dec2026/README.md); stand-alone module
# like src/sonification.jl:  include("src/fluidSolid/fluidSolidUP.jl"); using .FluidSolidUP
# Validation: dev/japanTrench_dec2026 stage `up` (closed air channel, ocean column 2-D and 3-D Bloch vs the
# exact layered solution) and dev/geodynamica_dec2026 stage `flute`.
#
# Why pressure: the displacement description of a fluid (μ = 0) has spurious slow (rotational) modes in
# 2-D/3-D -- a closed 10 cm air channel showed a dozen spurious peaks below its first mode.
#
# Scalar operator from the elastic recipe: with λ = −a, μ = a, row u1 of −∇·(C:∇u) restricted to u1 is
# −a ∇²u1, so the (u1, u1) block of the elastic operator IS the OPT3 scalar Laplacian (and the (u1, u1)
# block of the mass assembly the matching mass). Acoustics (e^{iωt}, homogeneous fluid):
#     −ω² p/(ρc²) − ∇·(∇p/ρ) = s,        ∇p = ρ ω² u  (momentum).
# Grid: D = 2 (x, z) or 3 (x, y, z); z is ALWAYS the last axis (interfaces / faces are horizontal).
# Unknowns on every node, block layout: index(node, f) = node + (f − 1) Np, f = 1 p, 2…D+1 the components
# of u. A node is fluid (Helmholtz p row), solid (elastic u rows), both (interface: explicit rows) or
# neither; unknowns without an equation get identity rows (dropped again by upSolve!).
#
# Rows (`grid.rows`, I a CartesianIndex, s = ±1 the side of the solid / of the fluid along z):
#   (:pDir, I)                p = 0
#   (:pNeu, I, d)             one-sided ∂p along the offset d (CartesianIndex pointing into the fluid) = 0
#   (:pCopy, I, I2)           p(I) = p(I2)
#   (:uPin, I)                u = 0
#   (:free, I, s, K)          solid face, solid on side s along z: σxz = σyz = 0, σzz = s K uz
#                             (K: normal spring, e.g. the hoop stiffness E h / a² of a tube wall)
#   (:iface, I, s)            fluid–solid interface, solid on side s: σxz = σyz = 0, σzz + p = 0,
#                             ∂z p − ρf ω² uz = 0 (one-sided 2nd-order differences, each from its own side)
#   (:ifaceRigid, I, s)       rigid wall, solid on side s: ∂z p = 0 from the fluid side, u = 0
module FluidSolidUP
using SparseArrays, LinearAlgebra
export UPGrid, scalarBlocks, elasticBlocks, upOperator, upIndex, UPSolver, upSolve!

"""
    UPGrid(; n, dx, fluid, solid, ρf, cf, λs, μs, ρs, ηf=0, ηs=0, rows=[])

`n` = (Nx, Nz) or (Nx, Ny, Nz); `fluid`, `solid`: BitArrays of size n; fluid (ρf, cf, hysteretic loss ηf),
solid (λs, μs, ρs, ηs) -- the solid constants are those used by the face / interface rows and by the
default solid block (pass `Au` to `upOperator` for a heterogeneous solid).
"""
Base.@kwdef mutable struct UPGrid{D}
    n::NTuple{D,Int}; dx::Float64
    fluid::BitArray{D}; solid::BitArray{D}
    ρf::Float64; cf::Float64; λs::Float64; μs::Float64; ρs::Float64
    ηf::Float64 = 0.0; ηs::Float64 = 0.0
    rows::Vector{Any} = Any[]
end
"Global index of field f (1 = p, 2… = u components) at node I."
upIndex(g::UPGrid, I, f) = LinearIndices(g.n)[I] + (f - 1) * prod(g.n)

"""
    scalarBlocks(assemble, shape, a, b) -> (K, M)

Np × Np scalar blocks from the elastic recipe: K = −∇·(a∇·), M = mass with density b. `assemble(models)`
must return `(; A)` for the models [m, λ, μ] (e.g. `m -> geoAssemble(recipe, m)`); a, b arrays or scalars.
"""
function scalarBlocks(assemble, shape, a, b)
    D = length(shape); Np = prod(shape); o = ones(shape); z = zeros(shape)
    K = assemble([z, -a .* o, a .* o]).A; M = assemble([b .* o, z, z]).A
    K[1:D:end, 1:Np], M[1:D:end, 1:Np]
end
"""
    elasticBlocks(assemble, shape, λ, μ, ρ) -> (K, M, R)

Elastic stiffness, mass and force map with rows permuted to the block layout (D Np × D Np).
"""
function elasticBlocks(assemble, shape, λ, μ, ρ)
    D = length(shape); Np = prod(shape); o = ones(shape); z = zeros(shape)
    kk = assemble([z, λ .* o, μ .* o]); M = assemble([ρ .* o, z, z]).A
    pr = [D * (p - 1) + f for f in 1:D for p in 1:Np]
    kk.A[pr, :], M[pr, :], kk.R[pr, :]
end

"""
    upOperator(g, ω, Kp, Mp, Ku, Mu; Au=nothing) -> (A, special)

(D+1)Np square operator at angular frequency ω, physical units (Kp, Ku already divided by dx²).
`Au`: the solid block given directly (D Np square, block rows), e.g. layered density or a sponge.
`special`: the rows replaced by `g.rows`; their right-hand side must be set by the caller (usually 0).
"""
function upOperator(g::UPGrid{D}, ω, Kp, Mp, Ku, Mu; Au=nothing) where {D}
    dx = g.dx; Np = prod(g.n); N = (D + 1) * Np; LI = LinearIndices(g.n)
    Ap = -(ω^2 / (g.ρf * g.cf^2)) .* Mp .+ ((1 + im * g.ηf) / g.ρf) .* Kp
    Au === nothing && (Au = -(ω^2 * g.ρs) .* Mu .+ (1 + im * g.ηs) .* Ku)
    A = blockdiag(Ap, Au)
    keep = zeros(N)
    for I in CartesianIndices(g.n)
        p = LI[I]
        g.fluid[I] && (keep[p] = 1)
        if g.solid[I]
            for f in 2:D+1
                keep[p+(f-1)*Np] = 1
            end
        end
    end
    Ir = Int[]; Jc = Int[]; V = ComplexF64[]
    add!(r, c, v) = (push!(Ir, r); push!(Jc, c); push!(V, v))
    id(I, f) = LI[I] + (f - 1) * Np
    e(a) = CartesianIndex(ntuple(q -> q == a ? 1 : 0, D))
    ez = e(D)
    special = Int[]
    # one-sided ∂z at I from side s (uses I, I+s ez, I+2s ez), times w, of field f
    dz!(r, I, f, s, w) = (add!(r, id(I, f), -1.5s * w / dx); add!(r, id(I + s * ez, f), 2.0s * w / dx); add!(r, id(I + 2s * ez, f), -0.5s * w / dx))
    # centred ∂ along horizontal axis a
    dh!(r, I, f, a, w) = (add!(r, id(I + e(a), f), 0.5w / dx); add!(r, id(I - e(a), f), -0.5w / dx))
    λ, μ = g.λs * (1 + im * g.ηs), g.μs * (1 + im * g.ηs)
    fz = D + 1                                   # field index of uz; horizontal component a ↦ field a + 1
    function tractionRows!(I, s)                 # σaz (a horizontal) and σzz rows; returns the σzz row
        for a in 1:D-1
            r = id(I, a + 1); push!(special, r)
            dz!(r, I, a + 1, s, μ); dh!(r, I, fz, a, μ)
        end
        rz = id(I, fz); push!(special, rz)
        dz!(rz, I, fz, s, λ + 2μ)
        for a in 1:D-1
            dh!(rz, I, a + 1, a, λ)
        end
        rz
    end
    for row in g.rows
        t = row[1]; I = row[2]
        if t === :pDir
            r = id(I, 1); push!(special, r); add!(r, r, 1.0)
        elseif t === :pNeu
            d = row[3]; r = id(I, 1); push!(special, r)
            add!(r, id(I, 1), -1.5); add!(r, id(I + d, 1), 2.0); add!(r, id(I + 2d, 1), -0.5)
        elseif t === :pCopy
            r = id(I, 1); push!(special, r); add!(r, r, 1.0); add!(r, id(row[3], 1), -1.0)
        elseif t === :uPin
            for f in 2:D+1
                r = id(I, f); push!(special, r); add!(r, r, 1.0)
            end
        elseif t === :free
            s, Ks = row[3], row[4]
            rz = tractionRows!(I, s)
            Ks != 0 && add!(rz, id(I, fz), -s * Ks)
        elseif t === :iface
            s = row[3]
            rz = tractionRows!(I, s); add!(rz, id(I, 1), 1.0)                 # σzz + p = 0
            rp = id(I, 1); push!(special, rp)
            dz!(rp, I, 1, -s, 1.0); add!(rp, id(I, fz), -g.ρf * ω^2)           # ∂z p − ρ ω² uz = 0
        elseif t === :ifaceRigid
            s = row[3]
            rp = id(I, 1); push!(special, rp); dz!(rp, I, 1, -s, 1.0)
            for f in 2:D+1
                r = id(I, f); push!(special, r); add!(r, r, 1.0)
            end
        else
            throw(ArgumentError("unknown row type $t"))
        end
    end
    keep[special] .= 0
    used = keep .!= 0; used[special] .= true
    for r in findall(!, used)
        add!(r, r, 1.0)
    end
    A = dropzeros!(Diagonal(keep) * A) + sparse(Ir, Jc, V, N, N)
    A, special
end

"""
    UPSolver()  /  upSolve!(S, A, b) -> x

Sparse LU for the u + P systems: drops the identity rows of unknowns that are zero (no equation, zero
right-hand side), equilibrates rows and columns, factorises with the METIS ordering (UMFPACK's default
COLAMD filled a coupled 2-D flute 13× more: 60 s per frequency against 2 s) and reuses the symbolic
analysis for later calls with the same pattern (frequency sweeps). Returns the full solution vector.
"""
mutable struct UPSolver
    act::Union{Nothing,Vector{Int}}; F::Any
end
UPSolver() = UPSolver(nothing, nothing)
function upSolve!(S::UPSolver, A::SparseMatrixCSC, b::AbstractVector)
    N = size(A, 1)
    if S.act === nothing
        nr = diff(sparse(transpose(A)).colptr)
        S.act = [r for r in 1:N if !(nr[r] == 1 && A[r, r] != 0)]
    end
    drop = setdiff(1:N, S.act)
    all(iszero, view(b, drop)) || throw(ArgumentError("upSolve!: non-zero right-hand side on a dropped identity row"))
    Ar = A[S.act, S.act]; br = Vector{ComplexF64}(b[S.act])
    dr = 1 ./ vec(maximum(abs, Ar; dims=2)); Ar = Diagonal(dr) * Ar; br .*= dr
    dc = 1 ./ vec(maximum(abs, Ar; dims=1)); Ar = Ar * Diagonal(dc)
    if S.F === nothing
        ctl = SparseArrays.UMFPACK.get_umfpack_control(ComplexF64, Int64)
        ctl[SparseArrays.LibSuiteSparse.UMFPACK_ORDERING+1] = SparseArrays.LibSuiteSparse.UMFPACK_ORDERING_METIS
        S.F = lu(Ar; control=ctl)
    else
        lu!(S.F, Ar)
    end
    x = zeros(ComplexF64, N); x[S.act] = dc .* (S.F \ br)
    x
end

end # module
