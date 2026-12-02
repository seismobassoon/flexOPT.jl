# application/Playground/core.jl — the tiny simulation engine of the Playground (Claude-authored)
#
# Self-contained on purpose (no flexOPT src/ needed, no packages): it must start fast and run
# in real time on a laptop. It solves two linear PDEs on a regular 2-D grid
#
#   waves      ∂²u/∂t² = c(x,z)² ∇²u + f(t) δ(x - xs)
#   diffusion  ∂u/∂t   = κ(x,z)  ∇²u
#
# with two schemes, side by side:
#
#   CONV : conventional 2nd-order finite differences (5-point Laplacian, leapfrog in time)
#   OPT  : the optimally accurate operators of Geller & Takeuchi (1995, 1998) /
#          Takeuchi & Geller (2000) on the same 3×3 stencil, written as a
#          predictor–corrector: the leading error terms of the mass (time) and stiffness
#          (space) operators are cancelled against each other, so the dispersion error
#          drops from O(h²) to O(h⁴) at the same cost per grid point (×2 roughly).
#
#   For the wave equation, with Δₕ the 5-point Laplacian and DₓₓDzz the 9-point cross term,
#      a      = c² Δₕ u                                           (predictor acceleration)
#      a_OPT  = c² [Δₕ u + h²/6 DₓₓDzz u] − (h² − c²Δt²)/12 · Δₕ a  (corrector)
#   whose plane-wave symbol matches  ω² = c²k²  up to O(h⁴, Δt⁴) (checked numerically with
#   a NumPy prototype: at 3 points per wavelength CONV rings and lags, OPT does not).
#
# Grid layout: arrays are (nx, nz), index [ix, iz], z positive downwards. The model is padded
# by `PAD` cells on each side: an absorbing sponge (Cerjan et al. 1985) on "open" sides, or a
# masked (u = 0) region on "wall" sides. Masked cells (`inside == false`) also represent
# anything outside a planet (PREM disk) or a liquid core for S waves.

module PlaygroundCore

using Base.Threads

export Sim, buildSim, step!, addHeat!, addReceiver!, clearReceivers!, setSource!,
       interiorView, ricker, PAD, SCHEMES, parseEquation, ParsedEquation, EquationError, dropBump!

const PAD = 40                   # sponge / wall padding (cells)
const SCHEMES = (:OPT, :CONV)    # left panel, right panel
const MAXSAMPLES = 60_000        # receiver trace length cap

mutable struct Field
    u::Matrix{Float64}
    uold::Matrix{Float64}
    unew::Matrix{Float64}
    acc::Matrix{Float64}
    tmp::Matrix{Float64}
    traces::Vector{Vector{Float64}}
    aux::Dict{Symbol,Matrix{Float64}}      # extra arrays: v and RK4 work (custom), vx vz σ (elastic)
end

Field(NX, NZ) = Field(zeros(NX, NZ), zeros(NX, NZ), zeros(NX, NZ), zeros(NX, NZ), zeros(NX, NZ),
                      Vector{Float64}[], Dict{Symbol,Matrix{Float64}}())

mutable struct Sim
    equation::Symbol            # :wave or :diffusion
    nx::Int; nz::Int            # visible model size
    NX::Int; NZ::Int            # padded size
    h::Float64                  # grid step (km)
    dt::Float64                 # time step (s)
    prop::Matrix{Float64}       # c (km/s) or κ, padded, 0 where masked
    inside::BitMatrix           # cells that are computed
    damp::Matrix{Float64}       # sponge factor (1 in the model)
    vmaxStable::Float64         # property used for the stability limit (painting cannot exceed it)
    f0::Float64                 # Ricker dominant frequency (Hz)
    t0::Float64                 # Ricker delay (s)
    src::Tuple{Int,Int}         # padded indices
    recs::Vector{Tuple{Int,Int}}
    t::Float64
    it::Int
    fields::Dict{Symbol,Field}
    eqn::Any                                # ParsedEquation (custom) or nothing
    coef::Dict{Symbol,Matrix{Float64}}      # custom: coefficient of each basis term
    mat::Dict{Symbol,Matrix{Float64}}       # elastic: :lam, :mu, :b (buoyancy)
    srcType::Symbol                         # elastic: :force or :explosion
    bumpSigma::Float64                      # custom 1st order: bump width (cells)
    schemes::Dict{Symbol,Symbol}            # wave: panel (:OPT left, :CONV right) => :OPT3, :CONV3, :OPT5 or :CONV5
end

ricker(t, f0, t0) = (a = (π * f0 * (t - t0))^2; (1 - 2a) * exp(-a))

"""
    buildSim(model, equation; ppw, open = (left, right, top, bottom), cfl, src, recs)

`model` is an (nx, nz) matrix of the physical property (NaN = outside the medium),
`h` the grid step in km. `ppw` = points per *shortest* wavelength (at 2.5 f0 and the
slowest velocity); it sets the Ricker frequency. `vmaxStable` ≥ maximum(model) fixes Δt.
`equation` is :wave, :diffusion, :custom (with `eqn = parseEquation(...)`) or :elastic
(model = Vp; optional `vs` matrix of the same size, else Vs = Vp/√3 and 0 where Vp ≤ 1.6 km/s;
`srcType` = :force or :explosion).
"""
function buildSim(model::AbstractMatrix{<:Real}, h::Real, equation::Symbol;
                  ppw::Real = 4.0, open = (true, true, true, true), vmaxStable::Real = NaN,
                  src = nothing, recs = Tuple{Int,Int}[], eqn = nothing, srcType = :force,
                  vs = nothing, schemes = Dict(:OPT => :OPT3, :CONV => :CONV3))
    nx, nz = size(model)
    NX, NZ = nx + 2PAD, nz + 2PAD
    prop = zeros(NX, NZ)
    inside = falses(NX, NZ)
    # copy + edge replication into the padding
    for jz in 1:NZ, ix in 1:NX
        i = clamp(ix - PAD, 1, nx); j = clamp(jz - PAD, 1, nz)
        v = Float64(model[i, j])
        inPad = (ix <= PAD || ix > PAD + nx || jz <= PAD || jz > PAD + nz)
        sideOpen = true
        if inPad
            ix <= PAD      && (sideOpen &= open[1])
            ix > PAD + nx  && (sideOpen &= open[2])
            jz <= PAD      && (sideOpen &= open[3])
            jz > PAD + nz  && (sideOpen &= open[4])
        end
        ok = isfinite(v) && v > 0 && sideOpen
        inside[ix, jz] = ok
        prop[ix, jz] = ok ? v : 0.0
    end
    # never compute the two outermost rows/columns (stencils need neighbours)
    inside[1:2, :] .= false; inside[end-1:end, :] .= false
    inside[:, 1:2] .= false; inside[:, end-1:end] .= false

    vals = filter(v -> isfinite(v) && v > 0, vec(model))
    isempty(vals) && error("the model has no valid (positive, finite) value")
    vmin = minimum(vals)
    vmaxS = isfinite(vmaxStable) ? max(Float64(vmaxStable), maximum(vals)) : maximum(vals)

    # sponge (Cerjan): G = exp(-(a d)²), d = depth into the padding.
    # a = 0.32/PAD (0.008 for 40 cells) gave ~0.5 % reflection in a test (0.2 % … 1.5 % for 0.006 … 0.015)
    a = 0.32 / PAD
    damp = ones(NX, NZ)
    for jz in 1:NZ, ix in 1:NX
        d = 0
        ix <= PAD     && (d = max(d, PAD + 1 - ix))
        ix > PAD + nx && (d = max(d, ix - PAD - nx))
        jz <= PAD     && (d = max(d, PAD + 1 - jz))
        jz > PAD + nz && (d = max(d, jz - PAD - nz))
        damp[ix, jz] = exp(-(a * d)^2)
    end

    eqnP = nothing; coef = Dict{Symbol,Matrix{Float64}}(); mat = Dict{Symbol,Matrix{Float64}}(); bumpSigma = 3.0
    if equation == :wave
        dt = 0.5 * h / vmaxS                    # CFL 0.5 (2-D limit ≈ 0.707; OPT tested to 0.7)
        f0 = vmin / (2.5 * ppw * h)
    elseif equation == :diffusion
        dt = 0.15 * h^2 / vmaxS                 # explicit Euler; OPT needs ≤ 2h²/(10.7κ)
        f0 = 0.0
    elseif equation == :custom
        eqnP = eqn === nothing ? parseEquation("u_tt = c^2*lap(u)") : eqn
        dt, f0 = customSetup!(coef, eqnP, prop, inside, h, ppw, vmaxS)
        bumpSigma = 0.4 * ppw
    elseif equation == :elastic
        dt, f0 = elasticSetup!(mat, prop, inside, h, ppw, vmaxS, vs, nx, nz)
    else
        error("unknown equation $equation")
    end
    t0 = f0 > 0 ? 1.2 / f0 : 0.0

    s = src === nothing ? (PAD + nx ÷ 2, PAD + nz ÷ 2) : (src[1] + PAD, src[2] + PAD)
    sim = Sim(equation, nx, nz, NX, NZ, Float64(h), dt, prop, inside, damp, vmaxS, f0, t0, s,
              Tuple{Int,Int}[], 0.0, 0, Dict(k => Field(NX, NZ) for k in SCHEMES),
              eqnP, coef, mat, Symbol(srcType), bumpSigma, Dict{Symbol,Symbol}(schemes))
    for f in values(sim.fields)
        names = equation == :custom ? (eqnP.order == 2 ? (:v, :ku, :kv, :au, :av, :bu, :bv, :Lu) : (:ku, :au, :bu, :Lu)) :
                equation == :elastic ? (:vx, :vz, :sxx, :szz, :sxz) :
                equation == :wave ? (:b, :d, :g1, :g2, :gx, :gz) : ()
        for nm in names
            f.aux[nm] = zeros(NX, NZ)
        end
        equation == :elastic && (f.u = f.aux[:vz])      # what is shown and recorded: up-down speed
    end
    for r in recs
        addReceiver!(sim, r[1], r[2])
    end
    return sim
end

"Indices are in model (unpadded) cells."
function addReceiver!(sim::Sim, i::Int, j::Int)
    (1 <= i <= sim.nx && 1 <= j <= sim.nz) || return sim
    push!(sim.recs, (i + PAD, j + PAD))
    for f in values(sim.fields)
        # a receiver added late starts with zeros so that all traces share the time axis
        push!(f.traces, zeros(min(sim.it, MAXSAMPLES)))
    end
    return sim
end

function clearReceivers!(sim::Sim)
    empty!(sim.recs)
    for f in values(sim.fields)
        empty!(f.traces)
    end
    return sim
end

"Move the source and restart the clock (fields and traces are reset, receivers kept)."
function setSource!(sim::Sim, i::Int, j::Int)
    sim.src = (clamp(i, 1, sim.nx) + PAD, clamp(j, 1, sim.nz) + PAD)
    restart!(sim)
end

function restart!(sim::Sim)
    sim.t = 0.0; sim.it = 0
    for f in values(sim.fields)
        fill!(f.u, 0); fill!(f.uold, 0); fill!(f.unew, 0); fill!(f.acc, 0); fill!(f.tmp, 0)
        for A in values(f.aux)
            fill!(A, 0)
        end
        for tr in f.traces
            empty!(tr)
        end
    end
    return sim
end

"Diffusion: drop a Gaussian hot spot (both schemes)."
function addHeat!(sim::Sim, i::Int, j::Int; amplitude = 1.0, σcells = 3.0)
    ic, jc = i + PAD, j + PAD
    R = ceil(Int, 4σcells)
    for f in values(sim.fields), jz in max(1, jc - R):min(sim.NZ, jc + R), ix in max(1, ic - R):min(sim.NX, ic + R)
        sim.inside[ix, jz] || continue
        f.u[ix, jz] += amplitude * exp(-((ix - ic)^2 + (jz - jc)^2) / (2σcells^2))
    end
    return sim
end

"Paint the property in a disk of `radius` cells (model indices). Kept below the stability limit."
function paint!(sim::Sim, i::Int, j::Int, value::Real; radius::Int = 5)
    ic, jc = i + PAD, j + PAD
    v = clamp(Float64(value), 1e-3 * sim.vmaxStable, sim.vmaxStable)
    for jz in max(PAD + 1, jc - radius):min(PAD + sim.nz, jc + radius),
        ix in max(PAD + 1, ic - radius):min(PAD + sim.nx, ic + radius)
        (ix - ic)^2 + (jz - jc)^2 <= radius^2 || continue
        sim.inside[ix, jz] || continue
        sim.prop[ix, jz] = v
        repaint!(sim, ix, jz)
    end
    return sim
end

function repaint!(sim::Sim, i, j)
    if sim.equation == :custom
        for (b, f) in sim.eqn.terms
            sim.coef[b][i, j] = f(sim.prop[i, j])
        end
    elseif sim.equation == :elastic
        vp = sim.prop[i, j]; vs = vsRule(vp); ρ = rhoRule(vp)
        sim.mat[:mu][i, j] = ρ * vs^2; sim.mat[:lam][i, j] = ρ * vp^2 - 2ρ * vs^2; sim.mat[:b][i, j] = 1 / ρ
    end
end

@inline lap5(u, i, j) = u[i+1, j] + u[i-1, j] + u[i, j+1] + u[i, j-1] - 4u[i, j]
@inline cross9(u, i, j) = (u[i+1, j+1] + u[i-1, j+1] + u[i+1, j-1] + u[i-1, j-1]
                           - 2 * (u[i+1, j] + u[i-1, j] + u[i, j+1] + u[i, j-1]) + 4u[i, j])

# wave equation, four schemes (all leapfrog in time, CFL 0.5; von Neumann-checked, see README):
#   CONV3 : 3-point Laplacian                 OPT3 : + Geller–Takeuchi predictor–corrector (3×3)
#   CONV5 : 5-point (4th-order) Laplacian     OPT5 : + time and space error cancellation
#     a = c²L4u + Δt²/12·c⁴L4²u + Δt⁴/360·c⁶L4³u + h⁴/90·c²(∂x⁶ + ∂z⁶)u      (6th-order dispersion)
function lap4!(dst, sim::Sim, src, r0)
    NX, NZ, inside = sim.NX, sim.NZ, sim.inside
    ih = 1 / (12 * sim.h^2)
    fill!(dst, 0.0)
    @threads :static for j in r0+1:NZ-r0
        @inbounds for i in r0+1:NX-r0
            inside[i, j] || continue
            dst[i, j] = (16 * (src[i+1, j] + src[i-1, j] + src[i, j+1] + src[i, j-1]) -
                         (src[i+2, j] + src[i-2, j] + src[i, j+2] + src[i, j-2]) - 60 * src[i, j]) * ih
        end
    end
    return dst
end
function d2!(dst, sim::Sim, src, dir::Int, r0)      # 3-point second difference, dir 1 = x, 2 = z
    NX, NZ = sim.NX, sim.NZ; ih2 = 1 / sim.h^2
    di, dj = dir == 1 ? (1, 0) : (0, 1)
    fill!(dst, 0.0)
    @threads :static for j in r0+1:NZ-r0
        @inbounds for i in r0+1:NX-r0
            dst[i, j] = (src[i+di, j+dj] - 2src[i, j] + src[i-di, j-dj]) * ih2
        end
    end
    return dst
end

function stepWave!(sim::Sim, f::Field, scheme::Symbol)
    NX, NZ, h, dt = sim.NX, sim.NZ, sim.h, sim.dt
    u, uold, unew, acc, tmp = f.u, f.uold, f.unew, f.acc, f.tmp
    c, inside = sim.prop, sim.inside
    ih2 = 1 / h^2
    if scheme in (:CONV3, :OPT3)
        @threads :static for j in 2:NZ-1
            @inbounds for i in 2:NX-1
                acc[i, j] = inside[i, j] ? c[i, j]^2 * lap5(u, i, j) * ih2 : 0.0
            end
        end
        if scheme == :OPT3
            @threads :static for j in 3:NZ-2
                @inbounds for i in 3:NX-2
                    if inside[i, j]
                        c2 = c[i, j]^2
                        tmp[i, j] = acc[i, j] + c2 / 6 * cross9(u, i, j) * ih2 -
                                    (h^2 - c2 * dt^2) / 12 * lap5(acc, i, j) * ih2
                    else
                        tmp[i, j] = 0.0
                    end
                end
            end
            a = tmp
        else
            a = acc
        end
    else
        lap4!(acc, sim, u, 2); acc .*= c .^ 2                               # c² L4 u
        if scheme == :OPT5
            A = f.aux
            b, d, g1, g2, gx, gz = A[:b], A[:d], A[:g1], A[:g2], A[:gx], A[:gz]
            lap4!(b, sim, acc, 4); b .*= c .^ 2                             # c⁴ L4² u
            lap4!(d, sim, b, 6); d .*= c .^ 2                               # c⁶ L4³ u
            d2!(g1, sim, u, 1, 1); d2!(g2, sim, g1, 1, 2); d2!(gx, sim, g2, 1, 3)   # ∂x⁶ u
            d2!(g1, sim, u, 2, 1); d2!(g2, sim, g1, 2, 2); d2!(gz, sim, g2, 2, 3)   # ∂z⁶ u
            t2 = dt^2 / 12; t4 = dt^4 / 360; h4 = h^4 / 90
            @. tmp = ifelse(inside, acc + t2 * b + t4 * d + h4 * c^2 * (gx + gz), 0.0)
            a = tmp
        else
            a = acc
        end
    end
    damp = sim.damp
    @threads :static for j in 2:NZ-1
        @inbounds for i in 2:NX-1
            if inside[i, j]
                g = damp[i, j]
                unew[i, j] = (2u[i, j] - uold[i, j] + dt^2 * a[i, j]) * g
                u[i, j] *= g
            else
                unew[i, j] = 0.0
            end
        end
    end
    is, js = sim.src
    inside[is, js] && (unew[is, js] += dt^2 * ricker(sim.t + dt, sim.f0, sim.t0) * ih2)
    f.uold, f.u, f.unew = u, unew, uold
    return f
end

function stepDiffusion!(sim::Sim, f::Field, scheme::Symbol)
    NX, NZ, h, dt = sim.NX, sim.NZ, sim.h, sim.dt
    u, unew, acc, tmp = f.u, f.unew, f.acc, f.tmp
    κ, inside = sim.prop, sim.inside
    ih2 = 1 / h^2
    @threads :static for j in 2:NZ-1
        @inbounds for i in 2:NX-1
            acc[i, j] = inside[i, j] ? κ[i, j] * lap5(u, i, j) * ih2 : 0.0
        end
    end
    if scheme == :OPT
        @threads :static for j in 3:NZ-2
            @inbounds for i in 3:NX-2
                tmp[i, j] = inside[i, j] ?
                    acc[i, j] + κ[i, j] / 6 * cross9(u, i, j) * ih2 - lap5(acc, i, j) / 12 : 0.0
            end
        end
        r = tmp
    else
        r = acc
    end
    @threads :static for j in 2:NZ-1
        @inbounds for i in 2:NX-1
            unew[i, j] = inside[i, j] ? u[i, j] + dt * r[i, j] : 0.0
        end
    end
    f.u, f.unew = unew, u
    return f
end

"Advance both schemes by `n` time steps and record the receivers."
function step!(sim::Sim, n::Int = 1)
    for _ in 1:n
        for s in SCHEMES
            f = sim.fields[s]
            o = s == :OPT
            if sim.equation == :wave
                stepWave!(sim, f, sim.schemes[s])
            elseif sim.equation == :diffusion
                stepDiffusion!(sim, f, s)
            elseif sim.equation == :custom
                stepCustom!(sim, f, o)
            else
                stepElastic!(sim, f, o)
            end
            if sim.it < MAXSAMPLES
                for (k, (i, j)) in enumerate(sim.recs)
                    push!(f.traces[k], f.u[i, j])
                end
            end
        end
        sim.t += sim.dt
        sim.it += 1
    end
    return sim
end

"The visible part of a padded array."
interiorView(sim::Sim, A::AbstractMatrix) = view(A, PAD+1:PAD+sim.nx, PAD+1:PAD+sim.nz)

include("core_extras.jl")

end # module
