# dev/pegs_dec2026/lib/selfGravSphere.jl -- spheroidal (P-SV) response of a SELF-GRAVITATING, non-rotating,
# elastic, isotropic 1-D Earth (SNREI), per spherical-harmonic degree l, in the frequency domain, with a
# moment-tensor point source: the tool to check the prompt elasto-gravity signals (PEGS) of Tohoku 2011 that
# Vallée et al. (2017, Science 358, 1164) modelled with a flat-layered, non-self-gravitating approach (AXITRA,
# Earth flattening, gravity perturbation from the elastic field, then the induced acceleration from ρΔg).
# Claude-authored 2026-12-18.
#
# Unknowns per radial node: U (radial), V (tangential, B_lm = k⁻¹∇₁Y_lm normalised), P (perturbation of the
# gravitational potential, ∇²P = −4πG ∇·(ρu), φ0 with ∇φ0 = g r̂). Weak forms (r²-weighted, as
# dev/spherical1Delastic/lib/elastic1D.jl, SI units here):
#   U-row, V-row: the DSM elastic forms (dsmZoneBasis, isotropic A = C = λ+2μ, F = λ, L = N = μ) plus
#     U-row  −ρ(4πGρ r² − 4 g r) U − k ρ g r V − ρ r² P'
#     V-row  −k ρ g r U − k ρ r P
#   P-row: −(1/4πG) ∫ (r² w'P' + Λ w P) − ∫ ρ r² w' U − k ∫ ρ r w V − (l+1) a P(a) w(a)/(4πG)
#     (P and P' + 4πGρU continuous, exterior P ∝ r^{−(l+1)}: all natural). The operator is symmetric.
# (gravity terms from ρ∇φ1 + ∇(ρ g U) − g r̂ ∇·(ρu); the radial U coefficient matches Takeuchi & Saito 1972.)
# Fluid zones (outer core, ocean): same displacement form with μ = 0; U and P shared at every interface, V
# separate across a solid–fluid interface (free slip). l = 0: V decouples (no source, stays 0).
# Linear elements, 6-point Gauss per element (conventional DSM / Galerkin): the reference here, not OPT.

using LinearAlgebra, SparseArrays, Printf

const GRAV_G = 6.674e-11

# ---------------------------------------------------------------- models
"""
    premIso(; crust=:prem, ocean=true)

Isotropic PREM (Dziewonski & Anderson 1981, isotropic coefficients; x = r/6371 km), as zones
(rb, rt [m], fluid, f(r) -> (ρ, vp, vs) SI). `crust = :continental40`: PREM below 40 km depth (the LID
continued up to 40 km) under a 2-layer crust 0–20 km (2600, 5800, 3200) and 20–40 km (2900, 6800, 3900),
no ocean (Vallée et al. 2017: "PREM in the mantle combined with a continental crustal thickness of 40 km").
"""
function premIso(; crust=:prem, ocean=true)
    a = 6371.0
    P(c) = x -> evalpoly(x, Tuple(c))
    Z = NamedTuple[]
    add(rb, rt, fl, ρc, pc, sc) = push!(Z, (rb=rb * 1e3, rt=rt * 1e3, fluid=fl,
        f=r -> (x = r / (a * 1e3); (1e3 * P(ρc)(x), 1e3 * P(pc)(x), 1e3 * P(sc)(x)))))
    ρlm = [7.9565, -6.4761, 5.5283, -3.0807]
    add(0.0, 1221.5, false, [13.0885, 0.0, -8.8381], [11.2622, 0.0, -6.3640], [3.6678, 0.0, -4.4475])
    add(1221.5, 3480.0, true, [12.5815, -1.2638, -3.6426, -5.5281], [11.0487, -4.0362, 4.8023, -13.5732], [0.0])
    add(3480.0, 3630.0, false, ρlm, [15.3891, -5.3181, 5.5242, -2.5514], [6.9254, 1.4672, -2.0834, 0.9783])
    add(3630.0, 5600.0, false, ρlm, [24.9520, -40.4673, 51.4832, -26.6419], [11.1671, -13.7818, 17.4575, -9.2777])
    add(5600.0, 5701.0, false, ρlm, [29.2766, -23.6027, 5.5242, -2.5514], [22.3459, -17.2473, -2.0834, 0.9783])
    add(5701.0, 5771.0, false, [5.3197, -1.4836], [19.0957, -9.8672], [9.9839, -4.9324])
    add(5771.0, 5971.0, false, [11.2494, -8.0298], [39.7027, -32.6166], [22.3512, -18.5856])
    add(5971.0, 6151.0, false, [7.1089, -3.8045], [20.3926, -12.2569], [8.9496, -4.4597])
    lid = ([2.6910, 0.6924], [4.1875, 3.9382], [2.1519, 2.3481])
    if crust === :prem
        add(6151.0, 6291.0, false, lid...); add(6291.0, 6346.6, false, lid...)
        add(6346.6, 6356.0, false, [2.9], [6.8], [3.9])
        if ocean
            add(6356.0, 6368.0, false, [2.6], [5.8], [3.2]); add(6368.0, 6371.0, true, [1.02], [1.45], [0.0])
        else
            add(6356.0, 6371.0, false, [2.6], [5.8], [3.2])
        end
    elseif crust === :continental40
        add(6151.0, 6291.0, false, lid...); add(6291.0, 6331.0, false, lid...)
        add(6331.0, 6351.0, false, [2.9], [6.8], [3.9]); add(6351.0, 6371.0, false, [2.6], [5.8], [3.2])
    else
        error("crust = :prem or :continental40")
    end
    Z
end

"Homogeneous sphere (radius a m, ρ, vp, vs): one solid zone."
homogeneousSphere(; a=6371e3, ρ=5515.0, vp=8000.0, vs=4500.0) = [(rb=0.0, rt=a, fluid=false, f=r -> (ρ, vp, vs))]

# ---------------------------------------------------------------- grid and assembly
struct SGSystem
    zones::Vector{Any}
    r::Vector{Vector{Float64}}        # node radii per zone
    dof::Vector{Matrix{Int}}          # dof[z][f, i], f = 1 U, 2 V, 3 P
    nd::Int
    a::Float64
    T::SparseMatrixCSC{Float64,Int}; H0::SparseMatrixCSC{Float64,Int}; Hk::SparseMatrixCSC{Float64,Int}
    HΛ::SparseMatrixCSC{Float64,Int}
    G0::SparseMatrixCSC{Float64,Int}; Gk::SparseMatrixCSC{Float64,Int}       # g0 terms (U,V)
    C0::SparseMatrixCSC{Float64,Int}; Ck::SparseMatrixCSC{Float64,Int}       # (U,V) ↔ P coupling, both ways
    P0::SparseMatrixCSC{Float64,Int}; PΛ::SparseMatrixCSC{Float64,Int}; Pl::SparseMatrixCSC{Float64,Int}  # P–P
    pdofs::Vector{Int}; udofs::Vector{Int}
    gsurf::Float64; ρsurf::Float64
    m::Function; g::Function          # mass inside r, gravity g(r)
end

"g(r) = G m(r)/r² of the zone model (Gauss quadrature of ρ, 4πr²ρ)."
function gravityProfile(zones)
    rb = [z.rb for z in zones]; rt = [z.rt for z in zones]
    q, w = _gl(12)
    mz = [sum(w[k] * (z.rt - z.rb) / 2 * 4π * x^2 * z.f(x)[1] for (k, x) in enumerate((z.rb + z.rt) / 2 .+ (z.rt - z.rb) / 2 .* q)) for z in zones]
    mcum = cumsum(mz)
    function m(r)
        iz = findfirst(z -> z.rb <= r <= z.rt, zones); iz === nothing && return mcum[end]
        z = zones[iz]; base = iz > 1 ? mcum[iz-1] : 0.0
        r <= z.rb && return base
        xs = z.rb .+ (r - z.rb) / 2 .* (1 .+ q)
        base + sum(w[k] * (r - z.rb) / 2 * 4π * xs[k]^2 * z.f(xs[k])[1] for k in eachindex(q))
    end
    g(r) = r <= 0 ? 0.0 : GRAV_G * m(r) / r^2
    m, g
end
function _gl(n)
    β = [k / sqrt(4k^2 - 1) for k in 1:n-1]; E = eigen(SymTridiagonal(zeros(n), β))
    E.values, 2 .* E.vectors[1, :] .^ 2
end

"""
    sgSystem(zones; h=r -> 10e3, minIntervals=4)

Uniform grid per zone with spacing ≤ h(mid-radius), and all the basis matrices.
"""
function sgSystem(zones; h=r -> 10e3, minIntervals=4, nq=6)
    m, g = gravityProfile(zones)
    rs = Vector{Float64}[]; dof = Matrix{Int}[]; nd = 0
    for (iz, z) in enumerate(zones)
        n = max(minIntervals, ceil(Int, (z.rt - z.rb) / h((z.rb + z.rt) / 2)))
        r = collect(range(z.rb, z.rt; length=n + 1)); push!(rs, r)
        D = zeros(Int, 3, n + 1)
        for i in 1:n+1, f in 1:3
            if i == 1 && iz > 1 && (f != 2 || zones[iz-1].fluid == z.fluid)
                D[f, 1] = dof[iz-1][f, end]           # U, P always shared; V only between same-type zones
            else
                nd += 1; D[f, i] = nd
            end
        end
        push!(dof, D)
    end
    keys_ = (:T, :H0, :Hk, :HΛ, :G0, :Gk, :C0, :Ck, :P0, :PΛ, :Pl)
    tr = Dict(k => (Int[], Int[], Float64[]) for k in keys_)
    put!(k, i, j, v) = (v == 0 || (push!(tr[k][1], i); push!(tr[k][2], j); push!(tr[k][3], v)))
    q, w = _gl(nq); c4 = 1 / (4π * GRAV_G)
    for (iz, z) in enumerate(zones)
        r = rs[iz]; D = dof[iz]
        for e in 1:length(r)-1
            a_, b_ = r[e], r[e+1]; he = b_ - a_
            for (qk, wk) in zip(q, w)
                x = (a_ + b_) / 2 + he / 2 * qk; wt = wk * he / 2
                ρ, vp, vs = z.f(x); μ = ρ * vs^2; λ = ρ * vp^2 - 2μ
                A_ = C_ = λ + 2μ; F_ = λ; L_ = N_ = μ; gx = g(x)
                X = ((b_ - x) / he, (x - a_) / he); dX = (-1 / he, 1 / he)
                for i in 1:2, j in 1:2
                    Xi, Xj, dXi, dXj = X[i], X[j], dX[i], dX[j]
                    Ui, Vi, Pi = D[1, e+i-1], D[2, e+i-1], D[3, e+i-1]
                    Uj, Vj, Pj = D[1, e+j-1], D[2, e+j-1], D[3, e+j-1]
                    put!(:T, Ui, Uj, wt * ρ * x^2 * Xi * Xj); put!(:T, Vi, Vj, wt * ρ * x^2 * Xi * Xj)
                    put!(:H0, Ui, Uj, wt * (-dXi * (x^2 * C_ * dXj + 2x * F_ * Xj) + Xi * (-2x * F_ * dXj + (-4A_ + 4N_) * Xj)))
                    put!(:HΛ, Ui, Uj, wt * (-L_ * Xi * Xj))
                    put!(:Hk, Ui, Vj, wt * (dXi * x * F_ * Xj + Xi * (-x * L_ * dXj + (2A_ + L_ - 2N_) * Xj)))
                    put!(:H0, Vi, Vj, wt * (-dXi * (x^2 * L_ * dXj - x * L_ * Xj) + Xi * (x * L_ * dXj + (-L_ + 2N_) * Xj)))
                    put!(:HΛ, Vi, Vj, wt * (-A_ * Xi * Xj))
                    put!(:Hk, Vi, Uj, wt * (-dXi * x * L_ * Xj + Xi * (x * F_ * dXj + (2A_ + L_ - 2N_) * Xj)))
                    # g0 terms
                    put!(:G0, Ui, Uj, wt * (-ρ * (4π * GRAV_G * ρ * x^2 - 4gx * x)) * Xi * Xj)
                    put!(:Gk, Ui, Vj, wt * (-ρ * gx * x) * Xi * Xj); put!(:Gk, Vi, Uj, wt * (-ρ * gx * x) * Xi * Xj)
                    # (U, V) ↔ P
                    put!(:C0, Ui, Pj, wt * (-ρ * x^2) * Xi * dXj); put!(:C0, Pi, Uj, wt * (-ρ * x^2) * dXi * Xj)
                    put!(:Ck, Vi, Pj, wt * (-ρ * x) * Xi * Xj); put!(:Ck, Pi, Vj, wt * (-ρ * x) * Xi * Xj)
                    # P–P
                    put!(:P0, Pi, Pj, wt * (-c4 * x^2) * dXi * dXj); put!(:PΛ, Pi, Pj, wt * (-c4) * Xi * Xj)
                end
            end
        end
    end
    a = zones[end].rt; Ps = dof[end][3, end]
    put!(:P0, Ps, Ps, -c4 * a); put!(:Pl, Ps, Ps, -c4 * a)
    M = Dict(k => sparse(tr[k]..., nd, nd) for k in keys_)
    pd = sort(unique(vcat([D[3, :] for D in dof]...))); ud = setdiff(1:nd, pd)
    SGSystem(collect(zones), rs, dof, nd, a, M[:T], M[:H0], M[:Hk], M[:HΛ], M[:G0], M[:Gk], M[:C0], M[:Ck],
        M[:P0], M[:PΛ], M[:Pl], pd, ud, g(a), zones[end].f(a)[1], m, g)
end

"""
    sgOperator(S, ω, l; gravity=:full)

K(ω, l) (complex ω allowed). gravity = :full (g0 terms + P), :cowling (g0 terms, P rows identity),
:none (elastic, P rows identity).
"""
function sgOperator(S::SGSystem, ω, l; gravity=:full)
    Λ = l * (l + 1); k = sqrt(Λ)
    K = ω^2 .* S.T .+ S.H0 .+ k .* S.Hk .+ Λ .* S.HΛ
    if gravity === :full
        K = K .+ S.G0 .+ k .* S.Gk .+ S.C0 .+ k .* S.Ck .+ S.P0 .+ Λ .* S.PΛ .+ l .* S.Pl
    else
        gravity === :cowling && (K = K .+ S.G0 .+ k .* S.Gk)
        K = K .+ sparse(S.pdofs, S.pdofs, ones(length(S.pdofs)), S.nd, S.nd)
    end
    K
end

"Surface dofs (U, P)."
surfaceUP(S::SGSystem) = (S.dof[end][1, end], S.dof[end][3, end])

# ---------------------------------------------------------------- moment-tensor source (copied from
# dev/spherical1Delastic/lib/sources1D.jl, poleSourceCoefficients, with the same conventions)
function poleCoeffs(l::Integer, m::Integer, M)
    z = zero(ComplexF64); PF = PD = PR = BF = BD = BR = z
    abs(m) > min(l, 2) && return (P=(z, z, z), B=(z, z, z))
    c = sqrt((2l + 1) / (4π)); k = sqrt(l * (l + 1)); q = sqrt(max((l - 1) * (l + 2), 0))
    Mrr, Mrθ, Mrφ, Mθθ, Mθφ, Mφφ = M
    if m == 0
        PD = c * Mrr; PR = c * (Mθθ + Mφφ); BR = -c * k / 2 * (Mθθ + Mφφ)
    elseif abs(m) == 1
        PR = c * k / 2 * (-m * Mrθ + im * Mrφ); BD = c / 2 * (-m * Mrθ + im * Mrφ); BR = -BD
    else
        s = sign(m); BR = c * q / 4 * (Mθθ - Mφφ - 2im * s * Mθφ)
    end
    l == 0 && (BF = BD = BR = z)
    (P=(PF, PD, PR), B=(BF, BD, BR))
end

"Normalised Legendre table (copied from dev/spherical1Delastic/lib/sphericalTI_SH_step3b.jl)."
function normLegendre(lmax::Integer, mmax::Integer, θ::Real)
    θc = clamp(θ, 1e-5, π - 1e-5); x, s = cos(θc), sin(θc)
    X = zeros(lmax + 1, mmax + 1); pmm = 1 / sqrt(4π)
    for m in 0:mmax
        m > 0 && (pmm *= -sqrt((2m + 1) / (2m)) * s)
        m <= lmax || break
        X[m+1, m+1] = pmm
        m + 1 <= lmax && (X[m+2, m+1] = sqrt(2m + 3) * x * pmm)
        for l in m+2:lmax
            a = sqrt((4l^2 - 1) / (l^2 - m^2)); b = sqrt(((l - 1)^2 - m^2) / (4(l - 1)^2 - 1))
            X[l+1, m+1] = a * (x * X[l, m+1] - b * X[l-1, m+1])
        end
    end
    X
end
Ylm(X, l, m, φ) = ((m < 0 && isodd(abs(m))) ? -1.0 : 1.0) * X[l+1, abs(m)+1] * cis(m * φ)

"""
Moment tensor (Mrr, Mrθ, Mrφ, Mθθ, Mθφ, Mφφ) in the pole frame of poleCoeffs, with the receivers at
φ = −azimuth: there θ̂ = North and φ̂ = West at the source. From strike/dip/rake (Aki & Richards; Harvard
r, t = South, p = East): Mrθ = −Mrt, Mrφ = −Mrp, Mθφ = Mtp.
"""
function mtFromSDR(strike, dip, rake, M0)
    φs, δ, λ = deg2rad.((strike, dip, rake))
    Mrr = M0 * sin(2δ) * sin(λ)
    Mtt = -M0 * (sin(δ) * cos(λ) * sin(2φs) + sin(2δ) * sin(λ) * sin(φs)^2)
    Mpp = M0 * (sin(δ) * cos(λ) * sin(2φs) - sin(2δ) * sin(λ) * cos(φs)^2)
    Mrt = -M0 * (cos(δ) * cos(λ) * cos(φs) + cos(2δ) * sin(λ) * sin(φs))
    Mrp = M0 * (cos(δ) * cos(λ) * sin(φs) - cos(2δ) * sin(λ) * cos(φs))
    Mtp = -M0 * (sin(δ) * cos(λ) * cos(2φs) + 0.5 * sin(2δ) * sin(λ) * sin(2φs))
    (Mrr, -Mrt, -Mrp, Mtt, Mtp, Mpp)
end

"Value and r-derivative weights of the 3 nodes nearest rs in its (solid) zone (Lagrange)."
function sourceWeights(S::SGSystem, rs)
    iz = findlast(z -> !z.fluid && z.rb <= rs <= z.rt, S.zones)
    r = S.r[iz]; n = length(r)
    j = clamp(searchsortedlast(r, rs), 1, n - 1)
    i0 = clamp(j - (rs - r[j] < (r[j+1] - r[j]) / 2 ? 1 : 0), 1, n - 2); idx = i0:i0+2
    x = r[idx]
    w0 = [prod((rs - x[b]) / (x[a] - x[b]) for b in 1:3 if b != a) for a in 1:3]
    w1 = [sum(prod((b == c ? 1.0 : (rs - x[b])) / (x[a] - x[b]) for b in 1:3 if b != a) for c in 1:3 if c != a) for a in 1:3]
    (iz=iz, nodes=collect(idx), w0=w0, w1=w1)
end

# ---------------------------------------------------------------- Butterworth (analog, causal) and STF
"Causal Butterworth band-pass: high-pass order nh at fh, low-pass order nl at fl; s = Laplace variable."
function butterworth(s; fh=0.002, nh=2, fl=0.03, nl=6)
    H = one(s)
    wl = 2π * fl
    for k in 1:nl÷2
        H *= wl^2 / (s^2 + 2wl * sin(π * (2k - 1) / (2nl)) * s + wl^2)
    end
    wh = 2π * fh
    for k in 1:nh÷2
        H *= s^2 / (s^2 + 2wh * sin(π * (2k - 1) / (2nh)) * s + wh^2)
    end
    H
end
"Spectrum of the moment function m(t) (unit final value) for an isosceles triangle moment rate 0 … 2τ."
function stfMoment(ωc; τ=70.0)
    x = ωc * τ / 2
    tri = exp(-im * ωc * τ) * (abs(x) < 1e-8 ? one(x) : (sin(x) / x)^2)
    tri / (im * ωc)
end

# ---------------------------------------------------------------- synthetics
"""
    pegsSpectra(S, rs, M; Δdeg, azdeg, tlen, fmax, omegaiTlen, lmaxOf, variants)

Surface vertical displacement U and the potential part of the upward gravity perturbation,
−∂rP(a⁺) = Σ (l+1)/a P_l Y_l (field `P`), at the receivers (epicentral Δ, azimuth from N), for the
moment tensor M (pole frame of mtFromSDR, N·m, impulse in the moment FUNCTION: multiply by stfMoment).
variants: :full (self-gravitating), :none (elastic), :first (Vallée-like first order: P0 from the elastic u,
then u1 from −ρ∇P0 only), :firstG (first order with the g0 terms too). Returns Dict variant => (U, P) nω × nr.
"""
function pegsSpectra(S::SGSystem, rs, M; Δdeg, azdeg, tlen=4096.0, fmax=0.06, omegaiTlen=1e-4,
    lmaxOf=ω -> 300 + ceil(Int, ω * S.a / 2.5e3), lcap=2000, variants=(:full, :none, :first, :firstG), verbose=true, ωsel=nothing)   # ωsel: subset of frequency indices (others stay 0)
    ωI = -log(omegaiTlen) / tlen
    ωs = [2π * k / tlen for k in 0:floor(Int, fmax * tlen)]
    nr = length(Δdeg); lmaxAll = min(lcap, maximum(lmaxOf(ω) for ω in ωs))
    tabs = [normLegendre(lmaxAll, 2, deg2rad(Δ)) for Δ in Δdeg]
    φr = [-deg2rad(a) for a in azdeg]
    sw = sourceWeights(S, rs)
    LP = zeros(ComplexF64, S.nd, 4)                       # loads: U value, U slope, V value, V slope
    for (a, i) in enumerate(sw.nodes)
        LP[S.dof[sw.iz][1, i], 1] -= sw.w0[a]; LP[S.dof[sw.iz][1, i], 2] -= sw.w1[a]
        LP[S.dof[sw.iz][2, i], 3] -= sw.w0[a]; LP[S.dof[sw.iz][2, i], 4] -= sw.w1[a]
    end
    # receiver sums: Σ_m (source functional coefficient j) × Y_lm(receiver)
    SY = [zeros(ComplexF64, lmaxAll + 1, nr) for _ in 1:4]
    for l in 0:lmaxAll, m in -min(l, 2):min(l, 2)
        c = poleCoeffs(l, m, M)
        sP = (c.P[1] + c.P[3] / rs, c.P[2], c.B[1] + c.B[3] / rs, c.B[2])
        all(iszero, sP) && continue
        for ir in 1:nr
            Y = Ylm(tabs[ir], l, m, φr[ir])
            for j in 1:4
                SY[j][l+1, ir] += sP[j] * Y
            end
        end
    end
    Us, Ps = surfaceUP(S)
    out = Dict(v => (U=zeros(ComplexF64, length(ωs), nr), P=zeros(ComplexF64, length(ωs), nr)) for v in variants)
    Threads.nthreads() > 1 && LinearAlgebra.BLAS.set_num_threads(1)
    ndone = Threads.Atomic{Int}(0); t0 = time()
    pp = S.pdofs; uu = S.udofs
    sel = ωsel === nothing ? collect(eachindex(ωs)) : collect(ωsel)
    Threads.@threads :dynamic for iω in sel
        ωc = ωs[iω] - im * ωI
        lmax = min(lmaxAll, lmaxOf(ωs[iω])); l0 = round(Int, 0.8lmax)
        for l in 0:lmax
            tap = l <= l0 ? 1.0 : 0.5 * (1 + cos(π * (l - l0) / (lmax - l0 + 1)))
            res = Dict{Symbol,Tuple{Vector{ComplexF64},Vector{ComplexF64}}}()
            needNone = any(in(variants), (:none, :first, :firstG))
            if :full in variants
                G = lu(sgOperator(S, ωc, l; gravity=:full)) \ LP
                res[:full] = (G[Us, :], G[Ps, :])
            end
            if needNone
                Fe = lu(sgOperator(S, ωc, l; gravity=:none))
                G0 = Fe \ LP
                res[:none] = (G0[Us, :], zeros(ComplexF64, 4))
                if :first in variants || :firstG in variants
                    Λ = l * (l + 1); k = sqrt(Λ)
                    C = S.C0 .+ k .* S.Ck
                    Kpp = (S.P0 .+ Λ .* S.PΛ .+ l .* S.Pl)[pp, pp]
                    P0 = zeros(ComplexF64, S.nd, 4)
                    P0[pp, :] = -(lu(Kpp) \ (C[pp, uu] * G0[uu, :]))
                    rhs = zeros(ComplexF64, S.nd, 4); rhs[uu, :] = -(C[uu, pp] * P0[pp, :])
                    if :first in variants
                        G1 = Fe \ rhs
                        res[:first] = (G0[Us, :] .+ G1[Us, :], P0[Ps, :])
                    end
                    if :firstG in variants
                        rg = copy(rhs); rg[uu, :] .-= ((S.G0 .+ k .* S.Gk)[uu, uu] * G0[uu, :])
                        G1 = Fe \ rg
                        res[:firstG] = (G0[Us, :] .+ G1[Us, :], P0[Ps, :])
                    end
                end
            end
            for v in variants
                gU, gP = res[v]
                for j in 1:4
                    @views out[v].U[iω, :] .+= tap .* gU[j] .* SY[j][l+1, :]
                    @views out[v].P[iω, :] .+= (tap * (l + 1) / S.a) .* gP[j] .* SY[j][l+1, :]
                end
            end
        end
        k = Threads.atomic_add!(ndone, 1) + 1
        verbose && (k % 20 == 0 || k == length(sel)) && (@printf("    %d/%d frequencies, lmax %d, %.0f s\n", k, length(sel), lmax, time() - t0); flush(stdout))
    end
    (ω=ωs, ωI=ωI, tlen=tlen, Δ=collect(Δdeg), az=collect(azdeg), out=out)
end

"""
Time series (dt) of a spectrum X(ω_c) times the factor fac(ωc) (STF, derivatives, filter), with a cosine taper
of the top 10 % of the band (≤ fmax).
"""
function sgTimeSeries(sp, X; fac=ωc -> 1.0, dt=1.0, tmax=sp.tlen, taperFrom=0.9)   # taperFrom: start of the taper / band
    t = collect(0:dt:tmax-dt); nω = length(sp.ω); k0 = floor(Int, taperFrom * (nω - 1))
    w = [k < k0 ? 1.0 : 0.5 * (1 + cos(π * (k - k0) / max(1, nω - 1 - k0))) for k in 0:nω-1]
    Δω = 2π / sp.tlen; nr = size(X, 2); tr = zeros(length(t), nr)
    for ir in 1:nr, (it, tt) in enumerate(t)
        acc = 0.0
        for k in 1:nω
            ωc = sp.ω[k] - im * sp.ωI
            acc += (k == 1 ? 0.5 : 1.0) * real(w[k] * fac(ωc) * X[k, ir] * cis(sp.ω[k] * tt))
        end
        tr[it, ir] = acc * Δω / π * exp(sp.ωI * tt)
    end
    t, tr
end

# ---------------------------------------------------------------- first-arrival P time (straight rays in 1-km
# constant-velocity shells of the zone model; source at rs, receiver on the surface)
function firstP(zones, rs, Δdeg; dr=1e3)
    a = zones[end].rt
    rb = collect(0.0:dr:a-dr); v = [(z = zones[findlast(z -> z.rb <= r + dr / 2, zones)]; z.f(r + dr / 2)[2]) for r in rb]
    function trace(p)                       # p = r sin i / v (s/rad): down from the source, turn, up to the surface
        Δ = 0.0; T = 0.0
        seg(r1, r2, vv) = (b = p * vv; b >= r2 ? (Inf, Inf) : b > r1 ? (acos(b / r2), sqrt(r2^2 - b^2) / vv) :
                                              (acos(b / r2) - acos(b / r1), (sqrt(r2^2 - b^2) - sqrt(r1^2 - b^2)) / vv))
        # downward leg below the source until turning, counted twice up to rs
        for i in length(rb):-1:1
            r1, r2 = rb[i], rb[i] + dr
            r2 <= rs + 1e-6 || continue
            b = p * v[i]; b >= r2 && break
            d, tt = seg(r1, r2, v[i]); Δ += 2d; T += 2tt
            b > r1 && break
        end
        for i in eachindex(rb)              # from the source up to the surface
            r1, r2 = rb[i], rb[i] + dr
            r1 >= rs - 1e-6 || continue
            d, tt = seg(r1, r2, v[i]); isfinite(d) || return (NaN, NaN)
            Δ += d; T += tt
        end
        Δ, T
    end
    vs = v[findlast(r -> r <= rs, rb)]
    ps = range(1.0, rs / vs * 0.99999; length=40000)
    DT = [trace(p) for p in ps]
    [begin
        Δr = deg2rad(D); best = Inf
        for i in 1:length(ps)-1
            (d1, t1), (d2, t2) = DT[i], DT[i+1]
            (isnan(d1) || isnan(d2)) && continue
            if (d1 - Δr) * (d2 - Δr) <= 0 && d1 != d2
                best = min(best, t1 + (t2 - t1) * (Δr - d1) / (d2 - d1))
            end
        end
        best
    end for D in Δdeg]
end
