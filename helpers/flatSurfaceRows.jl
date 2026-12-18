# helpers/flatSurfaceRows.jl -- explicit boundary rows for OPT operators on a flat top face,
# and Bloch-periodic folding of lateral ghost nodes. Claude-authored (2026-12-17), validated in
# dev/geodynamica_dec2026 (insar.jl: Mogi half space within 4 % at dx = 300 m) and
# dev/japanTrench_dec2026 (column.jl: ocean column vs the exact layered solution).
# Candidate for src/ once validated (API proposal in dev/japanTrench_dec2026/README.md).
#
# Layout of flexOPT linear systems (prepareLinearSystem / geoAssemble): rows interleaved
# (field, point): row = NField (p − 1) + f; unknown columns blocked: col = p + (f − 1) Np;
# grid Δ = 1 (scaled), points in LinearIndices((Nx, Ny, Nz)) order, z = third index (up).
module FlatSurfaceRows
using SparseArrays, LinearAlgebra
export topSurfaceRows, fluidSolidInterfaceRows, replaceRows, blochFold, regionRows

"""
    topSurfaceRows(shape, kind, λ, μ; ω=0.0, mload=0.0, interior=(2:Nx-1, 2:Ny-1)) -> (S, rows)

Rows for the nodes of the top layer k = Nz (i ∈ interior[1], j ∈ interior[2]), in the units of
an operator whose stiffness part is −∇·(C∇u) with λ, μ given per node (arrays of size shape,
already scaled as in the operator):
* kind = :solid  σxz = σyz = 0 and σzz − ω² mload uz = 0 (mload: scaled mass per area of a
  surface load, e.g. ρw h /(ρ0 dx) for an ocean treated as a load; 0 = free surface);
* kind = :fluid  inviscid fluid with p = 0 on a flat surface: ux = uy = 0 (no horizontal pressure
  gradient) and λ ∇·u = 0.
∂z is one-sided of second order (3u₀ − 4u₋₁ + u₋₂)/2, ∂x, ∂y centred. Columns refer to the full
grid (ghost nodes included): fold them afterwards for periodic sides.
"""
function topSurfaceRows(shape, kind::Symbol, λ, μ; ω=0.0, mload=0.0, interior=nothing)
    Nx, Ny, Nz = shape; Np = Nx * Ny * Nz; LI = LinearIndices(shape)
    irange, jrange = interior === nothing ? (2:Nx-1, 2:Ny-1) : interior
    col(i, j, k, f) = LI[i, j, k] + (f - 1) * Np
    I = Int[]; J = Int[]; V = ComplexF64[]; rows = Int[]
    add!(r, c, v) = (push!(I, r); push!(J, c); push!(V, v))
    k = Nz
    for j in jrange, i in irange
        p = LI[i, j, k]; lt, mt = λ[i, j, k], μ[i, j, k]
        rx, ry, rz = 3(p - 1) + 1, 3(p - 1) + 2, 3(p - 1) + 3
        append!(rows, (rx, ry, rz))
        dz!(r, f, w) = (add!(r, col(i, j, k, f), 1.5w); add!(r, col(i, j, k - 1, f), -2.0w); add!(r, col(i, j, k - 2, f), 0.5w))
        divh!(r, w) = (add!(r, col(i + 1, j, k, 1), 0.5w); add!(r, col(i - 1, j, k, 1), -0.5w);
                       add!(r, col(i, j + 1, k, 2), 0.5w); add!(r, col(i, j - 1, k, 2), -0.5w))
        if kind === :fluid
            add!(rx, col(i, j, k, 1), 1.0); add!(ry, col(i, j, k, 2), 1.0)
            dz!(rz, 3, lt); divh!(rz, lt)
        elseif kind === :solid
            dz!(rx, 1, mt); add!(rx, col(i + 1, j, k, 3), 0.5mt); add!(rx, col(i - 1, j, k, 3), -0.5mt)
            dz!(ry, 2, mt); add!(ry, col(i, j + 1, k, 3), 0.5mt); add!(ry, col(i, j - 1, k, 3), -0.5mt)
            dz!(rz, 3, lt + 2mt); divh!(rz, lt)
            mload != 0 && add!(rz, col(i, j, k, 3), -ω^2 * mload)   # σzz = ω² mload uz (z up)
        else
            throw(ArgumentError("kind must be :solid or :fluid"))
        end
    end
    sparse(I, J, V, 3Np, 3Np), rows
end

"""
    fluidSolidInterfaceRows(shape, kI, λs, μs, λw; interior) -> (S, rows)

Rows for a flat, horizontal fluid–solid interface at grid level kI (solid below, k < kI; inviscid
fluid above, k > kI, displacement formulation with μ = 0). The interface node carries the solid
displacement. solidAbove = true: solid for k > kI, fluid below. Conditions: σxz = σyz = 0 (from the solid side) and σzz(solid) = −p = λw ∇·u(fluid),
each side differenced one-sidedly at second order (the fluid horizontal divergence is extrapolated
from the levels kI+1, kI+2, so the solid tangential motion does not enter the fluid pressure:
tangential slip is free). λs, μs, λw: scaled moduli at the interface (scalars).
Use with regionRows: rows k < kI from the solid operator, k > kI from the fluid operator.
"""
function fluidSolidInterfaceRows(shape, kI, λs, μs, λw; interior=nothing, solidAbove=false)
    Nx, Ny, Nz = shape; Np = Nx * Ny * Nz; LI = LinearIndices(shape)
    irange, jrange = interior === nothing ? (2:Nx-1, 2:Ny-1) : interior
    col(i, j, k, f) = LI[i, j, k] + (f - 1) * Np
    I = Int[]; J = Int[]; V = ComplexF64[]; rows = Int[]
    add!(r, c, v) = (push!(I, r); push!(J, c); push!(V, v))
    for j in jrange, i in irange
        p = LI[i, j, kI]; qx, qy, qz = 3(p - 1) + 1, 3(p - 1) + 2, 3(p - 1) + 3
        append!(rows, (qx, qy, qz))
        sb = solidAbove ? 1 : -1                          # side of the solid (+1: k > kI)
        dzm(r, f, w) = (add!(r, col(i, j, kI, f), -1.5sb * w); add!(r, col(i, j, kI + sb, f), 2.0sb * w); add!(r, col(i, j, kI + 2sb, f), -0.5sb * w))
        dzp(r, f, w) = (add!(r, col(i, j, kI, f), 1.5sb * w); add!(r, col(i, j, kI - sb, f), -2.0sb * w); add!(r, col(i, j, kI - 2sb, f), 0.5sb * w))
        divh(r, k, w) = (add!(r, col(i + 1, j, k, 1), 0.5w); add!(r, col(i - 1, j, k, 1), -0.5w);
                         add!(r, col(i, j + 1, k, 2), 0.5w); add!(r, col(i, j - 1, k, 2), -0.5w))
        dzm(qx, 1, μs); add!(qx, col(i + 1, j, kI, 3), 0.5μs); add!(qx, col(i - 1, j, kI, 3), -0.5μs)
        dzm(qy, 2, μs); add!(qy, col(i, j + 1, kI, 3), 0.5μs); add!(qy, col(i, j - 1, kI, 3), -0.5μs)
        dzm(qz, 3, λs + 2μs); divh(qz, kI, λs)
        dzp(qz, 3, -λw); divh(qz, kI - sb, -2λw); divh(qz, kI - 2sb, λw)
    end
    sparse(I, J, V, 3Np, 3Np), rows
end

"""
    regionRows(shape, below, above, kI) -> A

Rows k < kI from operator `below`, rows k > kI from `above`, rows at k = kI zero (to be filled by
fluidSolidInterfaceRows). Interleaved rows (row = 3(p − 1) + f).
"""
function regionRows(shape, below, above, kI)
    Nx, Ny, Nz = shape; LI = LinearIndices(shape); n = 3Nx * Ny * Nz
    wb = zeros(n); wa = zeros(n)
    for k in 1:Nz, j in 1:Ny, i in 1:Nx, f in 1:3
        r = 3(LI[i, j, k] - 1) + f
        k < kI && (wb[r] = 1.0); k > kI && (wa[r] = 1.0)
    end
    Diagonal(wb) * below + Diagonal(wa) * above
end

"Replace `rows` of A by those of S (S has nonzeros only on these rows)."
function replaceRows(A, S, rows)
    keep = ones(size(A, 1)); keep[rows] .= 0
    Diagonal(keep) * A + S
end

"""
    blochFold(shape, nGhost=1; phaseX=1, phaseY=1) -> (T, realIdx, Nr)

Map from all-grid unknowns (blocked by field, 3 fields) to the unknowns of the real nodes
(i, j ∈ 1+nGhost : N−nGhost), for sides periodic with u(x + Lx) = phaseX u(x), u(y + Ly) = phaseY u(y)
(phaseX = e^{−iωpLx} for a plane wave of horizontal slowness p along x, e^{iωt}). Solve
(A[rowsOfReal, :] T) u_real = b[rowsOfReal]; realIdx[i, j, k] numbers the real nodes.
"""
function blochFold(shape, nGhost=1; phaseX=1.0 + 0im, phaseY=1.0 + 0im, NField=3)
    Nx, Ny, Nz = shape; Np = Nx * Ny * Nz; LI = LinearIndices(shape)
    ri = (1+nGhost):(Nx-nGhost); rj = (1+nGhost):(Ny-nGhost)
    nx, ny = length(ri), length(rj)
    realIdx = zeros(Int, Nx, Ny, Nz); c = 0
    for k in 1:Nz, j in rj, i in ri
        c += 1; realIdx[i, j, k] = c
    end
    Nr = c
    fold(i, n, r) = i < first(r) ? (i + n, -1) : (i > last(r) ? (i - n, 1) : (i, 0))
    I = Int[]; J = Int[]; V = ComplexF64[]
    for k in 1:Nz, j in 1:Ny, i in 1:Nx
        ii, sx = fold(i, nx, ri); jj, sy = fold(j, ny, rj)
        ph = phaseX^sx * phaseY^sy               # ghost at x − L: u = u(x) / phaseX
        for f in 1:NField
            push!(I, LI[i, j, k] + (f - 1) * Np); push!(J, realIdx[ii, jj, k] + (f - 1) * Nr); push!(V, ph)
        end
    end
    sparse(I, J, V, NField * Np, NField * Nr), realIdx, Nr
end

end # module
