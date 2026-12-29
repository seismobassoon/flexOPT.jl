# dev/spherical25D_dec2026/lib/spherical25DSystem.jl
#
# Frequency-domain 2.5-D spherical system of one azimuthal order m (DRAFT, dev only):
#   * meridian half-plane grid, the axis s = 0 at HALF a cell (nodes s' = ±1/2, ±3/2, …): the coefficient fields
#     sλ, λ/s, … are finite on every node; the ng columns s' < 0 are mirror nodes whose values are the parity
#     copies of their s' > 0 partners (U_s, U_φ: (−1)^(m+1); U_z, χ: (−1)^m), which carries the axis conditions;
#     the extended problem (signed s in the coefficients) is regular across s = 0, so its rows are used as such
#     and only the s' > 0 rows are kept;
#   * solid (crust, mantle, inner core): entry 2p5DsphericalElasticFreqSingleForce_m<m>; fluid outer core in the
#     Komatitsch potential (u = ∇χ/ρ, p = −χ̈): entry 2p5DsphericalAcousticFreq_m<m> with as = −ω² s/κ,
#     bs = s/ρ, bi = 1/(sρ);
#   * surface, CMB and ICB cut on their exact circles (src/cutCells: cut rows + ghost values, transposed test side);
#     traction ghosts with the 2.5-D traction (hoop terms included, ghostMap25D below), ∂χ/∂n = 0 ghosts;
#   * coupling, n_s out of the solid:  solid rows + ω̃² ∮ s' ŵ χ̃ n_s ds',  fluid rows + ∮ s' q ũ·n_s ds'
#     (one s'-weighted hat matrix for both);
#   * units: lengths in cells (dx), ρ̃ = ρ/ρ0, moduli / (ρ0 v0²), ω̃ = ω dx / v0, ũ = u/dx, χ̃ = χ/(ρ0 dx²);
#     a point force F on the axis gives the forcing density F/(π ρ0 v0² dx²) × (bilinear weights) on the
#     extended plane (the half-line delta of the meridian plane is twice a full-line delta).
# Viscoelasticity later enters only through the moduli (anelastic: complex; viscoelastic: time entry), so the
# assembly below is written per material set and does not depend on the rheology.

using SparseArrays, LinearAlgebra, Printf, Interpolations
!@isdefined(boundaryScheme) && include(joinpath(@__DIR__, "..", "..", "cutCells", "boundaryMoments", "boundaryMoments.jl"))

"2.5-D acoustic frequency entry (Komatitsch potential): as χ − ∂s(bs ∂s χ) − ∂z(bs ∂z χ) + m² bi χ = f"
function spherical25DAcousticFreqEntry(m::Integer)
    @variables as(x,y) bs(x,y) bi(x,y) χ(x,y) f(x,y)
    ∂s, ∂z = ∇₂[1], ∇₂[2]
    exprs = as * χ - (∂s(bs * ∂s(χ)) + ∂z(bs * ∂z(χ))) + m^2 * bi * χ
    coordinates = (x, y)
    ∂, ∂² = usefulPartials(coordinates)
    return exprs, χ, (as, bs, bi), f, f, f, coordinates, ∂, ∂²
end
for m in 0:2
    name = Symbol("eq_2p5DsphericalAcousticFreq_m$(m)")
    @eval flexOPT.famousEquation(::Val{$(QuoteNode(name))}) = spherical25DAcousticFreqEntry($m)
end

"parameter Dict of freqRecipe25D"
function freqParams25D(name; pts = 3)
    off = pts == 3 ? 1.0 : 2.0
    return Dict{String,Any}("famousEquationType" => name, "Δ" => (1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1,
        "pointsInSpace" => pts, "pointsInTime" => 1, "supplementaryOrder" => 2, "variationalForm" => :weak,
        "taylor_inverse_mode" => :weak_operator_optimized,
        "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=off, offsetTime=1, YorderBspace=-1, YorderBtime=1),
        "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=off, offsetTime=1, YorderBspace=-1, YorderBtime=1))
end

"weak-form frequency recipe (OPT3: pts = 3, OPT5: pts = 5) of a 2-D frequency entry, cached in data/semiSymbolic"
function freqRecipe25D(name; pts = 3)
    off = pts == 3 ? 1.0 : 2.0
    P = Dict{String,Any}("famousEquationType" => name, "Δ" => (1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1,
        "pointsInSpace" => pts, "pointsInTime" => 1, "supplementaryOrder" => 2, "variationalForm" => :weak,
        "taylor_inverse_mode" => :weak_operator_optimized,
        "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=off, offsetTime=1, YorderBspace=-1, YorderBtime=1),
        "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=off, offsetTime=1, YorderBspace=-1, YorderBtime=1))
    rec = cachedRecipe(P, "sph25D_" * name * "_pts$(pts)")
    return rec, flexOPT.CutCellScheme(P)
end

function weakVolume25D(recipe, models, label)
    fam = (models = models, modelPoints = size(models[1]), Δ = (1.0, 1.0), modelName = label)
    num = numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe, "modelFam" => fam,
        "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing, "representation" => "matrixfree"))["numOperators"]
    return prepareLinearSystem(num)
end

"PREM (planet1D), Voigt-isotropic (ρ, κ, μ) in SI at radius r (m)"
function premVoigt()
    rKm = collect(0.0:0.5:planet1D.my1DDSMmodel.averagedPlanetRadiusInKilometer)
    rr, p = planet1D.compute1DseismicParamtersFromPolynomialCoefficientsWithGivenRadiiArray(planet1D.my1DDSMmodel, rKm, "below")
    ρ = 1e3 .* p.ρ; A = ρ .* (1e3 .* p.Vph) .^ 2; C = ρ .* (1e3 .* p.Vpv) .^ 2
    N = ρ .* (1e3 .* p.Vsh) .^ 2; L = ρ .* (1e3 .* p.Vsv) .^ 2; F = p.η .* (A .- 2 .* L)
    κ = (4A .+ C .+ 4F .- 4N) ./ 9; μ = (A .+ C .- 2F .+ 5N .+ 6L) ./ 15
    itp(v) = LinearInterpolation(1e3 .* rr, v; extrapolation_bc = Flat())
    iQμ = [q > 0 ? 1 / q : 0.0 for q in p.Qμ]; iQκ = [q > 0 ? 1 / q : 0.0 for q in p.Qκ]
    return (ρ = itp(ρ), κ = itp(κ), μ = itp(μ), A = itp(A), C = itp(C), F = itp(F), L = itp(L), N = itp(N),
            iQμ = itp(iQμ), iQκ = itp(iQκ))
end

"values on non-`source` nodes from the nearest `source` node (window ±w)"
function nearestFill!(A, source; w = 7)
    B = copy(A); n1, n2 = size(A)
    for I in CartesianIndices(A)
        source[I] && continue
        i, k = Tuple(I); best = Inf
        for a in max(1, i - w):min(n1, i + w), b in max(1, k - w):min(n2, k + w)
            source[a, b] || continue
            d = (a - i)^2 + (b - k)^2
            d < best && (best = d; B[I] = A[a, b])
        end
    end
    A .= B
end

"plain weighted LS continuation to the point xI (no condition at the foot xb): [(node, weight)]"
function _plainExtension(own, xc, xb, xI, fit)
    pts = flexOPT._ghostFitNodes(own, xc, xb, fit.radius); ex = flexOPT._ghostExponents(fit.q)
    V = reduce(vcat, [flexOPT._gMono(xc(J), xb, ex)' for J in pts])
    w = [exp(-(hypot(xc(J)[1] - xb[1], xc(J)[2] - xb[2]) / fit.sigma)^2 / 2) for J in pts]
    row = flexOPT._gMono(xI, xb, ex)' * pinv(Diagonal(w) * V) * Diagonal(w)
    return [(pts[j], row[j]) for j in eachindex(pts)]
end

"scalar field: plain LS continuation (same outputs as flexOPT.ghostMapScalar)"
function plainMapScalar(axes, own, foot, fit)
    shape = size(own); LI = LinearIndices(shape); CI = CartesianIndices(shape)
    idx = [LI[I] for I in CI if own[I]]; rank = zeros(Int, prod(shape)); rank[idx] .= 1:length(idx)
    xc(I) = (axes[1][I[1]] - axes[1][1] + 1, axes[2][I[2]] - axes[2][1] + 1)
    Ei, Ej, Ev = copy(idx), collect(1:length(idx)), ones(length(idx))
    for I in CI
        own[I] && continue
        xbP, _, d = foot((axes[1][I[1]], axes[2][I[2]])); (abs(d) <= fit.band && !any(isnan, xbP)) || continue
        xb = (xbP[1] - axes[1][1] + 1, xbP[2] - axes[2][1] + 1)
        for (J, v) in _plainExtension(own, xc, xb, xc(I), fit); push!(Ei, LI[I]); push!(Ej, rank[LI[J]]); push!(Ev, v); end
    end
    return sparse(Ei, Ej, Ev, prod(shape), length(idx)), idx
end

"""
    ghostMap25D(axes, own, foot, lame, m; fit) -> E (3Np × 3Nown), ownIndex

Ghost values of (U_s, U_φ, U_z) of order m with the 2.5-D traction-free condition at the foot point (exact normal,
hoop strain (U_s + m U_φ)/s and the 1/s terms of σ_sφ, σ_φz included); otherwise as ghostMapElastic.
"""
function ghostMap25D(axes, own, foot, lame, m; fit = flexOPT.GhostFit(), plainAt = xb -> nothing)
    shape = size(own); Np = prod(shape); h = (axes[1][2] - axes[1][1], axes[2][2] - axes[2][1])
    CI = CartesianIndices(shape); LI = LinearIndices(shape)
    ownIndex = [LI[I] for I in CI if own[I]]; Nown = length(ownIndex)
    rank = zeros(Int, Np); rank[ownIndex] .= 1:Nown
    xc(I) = ((axes[1][I[1]] - axes[1][1]) / h[1] + 1, (axes[2][I[2]] - axes[2][1]) / h[2] + 1)
    ex = flexOPT._ghostExponents(fit.q); nb = length(ex)
    Ei, Ej = Int[], Int[]; Ev = Float64[]
    for (k, lp) in enumerate(ownIndex), f in 1:3
        push!(Ei, lp + (f - 1) * Np); push!(Ej, k + (f - 1) * Nown); push!(Ev, 1.0)
    end
    for I in CI
        own[I] && continue
        fb = foot((axes[1][I[1]], axes[2][I[2]])); fb === nothing && continue
        xbP, nn, d = fb
        abs(d) / h[1] <= fit.band || continue
        any(isnan, xbP) && continue
        xb = ((xbP[1] - axes[1][1]) / h[1] + 1, (xbP[2] - axes[2][1]) / h[2] + 1)
        fp = plainAt(xbP)                                      # a GhostFit: plain continuation (coupled interface)
        if fp !== nothing
            for (J, v) in _plainExtension(own, xc, xb, xc(I), fp), f in 1:3
                push!(Ei, LI[I] + (f - 1) * Np); push!(Ej, rank[LI[J]] + (f - 1) * Nown); push!(Ev, v)
            end
            continue
        end
        pts = flexOPT._ghostFitNodes(own, xc, xb, fit.radius)
        length(pts) < 3 && continue
        lam, mu = lame(xbP); sb = xbP[1]                       # signed s of the foot point (cell units)
        abs(sb) < 0.25 && (sb = copysign(0.25, sb + eps()))
        V = reduce(vcat, [flexOPT._gMono(xc(J), xb, ex)' for J in pts])
        w = [exp(-(hypot(xc(J)[1] - xb[1], xc(J)[2] - xb[2]) / fit.sigma)^2) for J in pts]
        Z0 = zeros(size(V)); Vb = [V Z0 Z0; Z0 V Z0; Z0 Z0 V]; Wb = Diagonal(sqrt.(vcat(w, w, w)))
        gs, gz = flexOPT._gDx(xb, xb, ex), flexOPT._gDz(xb, xb, ex); e0 = flexOPT._gMono(xb, xb, ex)
        z = zeros(nb); ns_, nz_ = nn
        # unknown vector [c_s; c_φ; c_z]; rows: t_s, t_z, t_φ
        hoop = (e0 ./ sb, m .* e0 ./ sb, z)                    # (U_s + m U_φ)/s
        div = (gs .+ hoop[1], hoop[2], gz)                     # ∂sU_s + ∂zU_z + hoop
        σss = (lam .* div[1] .+ 2mu .* gs, lam .* div[2], lam .* div[3])
        σzz = (lam .* div[1], lam .* div[2], lam .* div[3] .+ 2mu .* gz)
        σsz = (mu .* gz, z, mu .* gs)
        σsφ = (-mu * m .* e0 ./ sb, mu .* (gs .- e0 ./ sb), z)
        σφz = (z, mu .* gz, -mu * m .* e0 ./ sb)
        row(a, b) = vcat(ns_ .* a[1] .+ nz_ .* b[1], ns_ .* a[2] .+ nz_ .* b[2], ns_ .* a[3] .+ nz_ .* b[3])'
        C = [row(σss, σsz); row(σsz, σzz); row(σsφ, σφz)]
        Zn = nullspace(C); S = Zn * pinv(Wb * Vb * Zn) * Wb
        np_ = length(pts); mI = flexOPT._gMono(xc(I), xb, ex)
        for f in 1:3
            e = vcat(f == 1 ? mI : z, f == 2 ? mI : z, f == 3 ? mI : z)
            r = e' * S
            for j in eachindex(r)
                J = pts[mod1(j, np_)]; fs = (j - 1) ÷ np_ + 1
                abs(r[j]) > 1e-14 && (push!(Ei, LI[I] + (f - 1) * Np); push!(Ej, rank[LI[J]] + (fs - 1) * Nown); push!(Ev, r[j]))
            end
        end
    end
    return sparse(Ei, Ej, Ev, 3Np, 3Nown), ownIndex
end

"parity map: own nodes (both sides of the axis) → unknowns (s' > 0 own nodes); signs per field"
function parityMap25D(shape, ownIndex, sCell, signs)
    Np = prod(shape); LI = LinearIndices(shape); CI = CartesianIndices(shape)
    NF = length(signs); Nown = length(ownIndex)
    unk = [lp for lp in ownIndex if sCell[CI[lp][1]] > 0]; rankU = zeros(Int, Np); rankU[unk] .= 1:length(unk)
    nS = length(sCell); mirror(i) = findfirst(j -> abs(sCell[j] + sCell[i]) < 1e-9, 1:nS)
    Pi, Pj, Pv = Int[], Int[], Float64[]
    for (k, lp) in enumerate(ownIndex)
        i, kz = Tuple(CI[lp])
        if sCell[i] > 0
            for f in 1:NF; push!(Pi, k + (f - 1) * Nown); push!(Pj, rankU[lp] + (f - 1) * length(unk)); push!(Pv, 1.0); end
        else
            im_ = mirror(i); im_ === nothing && continue
            lm = LI[im_, kz]; rankU[lm] == 0 && continue
            for f in 1:NF; push!(Pi, k + (f - 1) * Nown); push!(Pj, rankU[lm] + (f - 1) * length(unk)); push!(Pv, signs[f]); end
        end
    end
    return sparse(Pi, Pj, Pv, NF * Nown, NF * length(unk)), unk
end

"""
    build25D(m, ω; dx, pts = 3, ρ0 = 5000, v0 = 1e4, pad = 6, ng = 4) -> NamedTuple

Frequency-domain system of order m at the complex angular frequency ω (rad/s) for PREM (Voigt-isotropic).
"""
function build25D(m::Integer; dx, pts = 3, ρ0 = 5000.0, v0 = 1e4, pad = 6, ng = 4, prem = premVoigt(),
                  label = "sph25D", aniso::Bool = false, trueBC::Bool = false, fit = flexOPT.GhostFit(),
                  anelastic::Bool = false, anomaly = nothing, momentOp::Bool = false, tiIso::Bool = false,
                  core::Symbol = :hat, fitCore = flexOPT.GhostFit(q = 3, sigma = 2.5, radius = 4.5, band = 5),
                  axis::Symbol = :signed, axisTrial::Symbol = :row)
    # core = :hat (hat traces on the exact circles + free ghosts) | :bm (21 Dec 2026, N. Fuji: Nitsche-OPT at the CMB and
    # ICB: σ·n = −p n and u·n through the boundary moments of the cut rows' own Γ_h and value pieces, both fields
    # continued by a plain LS polynomial without any condition; the free surface keeps its ghosts)
    core in (:hat, :bm) || error("core = :hat | :bm"); core === :bm && trueBC && error("core = :bm replaces trueBC")
    # axis = :signed (rows of the extended plane, weight s of both signs) | :fold (21 Dec 2026, prototype: the rows of
    # s = ±½, 3/2 integrated on s > 0 only, regular expansions, parity folding; lib/axisRows.jl)
    # | :mirror (N. Fuji's mirror: OPT rows of the smooth even fields with the weight |s|; lib/axisMirror.jl)
    axis in (:signed, :fold, :mirror) || error("axis = :signed | :fold | :mirror")
    axis !== :signed && (!aniso || core !== :bm) && error("axis = :fold | :mirror needs aniso = true and core = :bm")
    R = planet1D.my1DDSMmodel.averagedPlanetRadiusInKilometer * 1e3
    Rcmb = planet1D.my1DDSMmodel.averagedPlanetCMBInKilometer * 1e3
    Ricb = 1221.5e3
    K = ceil(Int, R / dx) + pad
    sC = collect(((1:(ng + K)) .- ng .- 0.5)); zC = collect(Float64.(-K:K))
    axesC = (sC, zC); shape = (length(sC), length(zC)); Np = prod(shape); CI = CartesianIndices(shape)
    Rc, Rcm, Ric = R / dx, Rcmb / dx, Ricb / dx
    rad(p) = hypot(p[1], p[2])
    φs(p) = max(rad(p) - Rc, min(Rcm - rad(p), rad(p) - Ric)); φf(p) = max(Ric - rad(p), rad(p) - Rcm)
    xy(I) = (sC[I[1]], zC[I[2]])
    solid = BitArray([φs(xy(I)) <= 0 for I in CI]); fluid = BitArray([φf(xy(I)) <= 0 for I in CI])
    rM = [dx * rad(xy(I)) for I in CI]
    ρ = prem.ρ.(min.(rM, R)) ./ ρ0; κ = prem.κ.(min.(rM, R)) ./ (ρ0 * v0^2); μ = prem.μ.(min.(rM, R)) ./ (ρ0 * v0^2)
    if anomaly !== nothing
        # lateral model turned about the axis: anomaly(r, θ) -> (δvp, δvs, δρ), θ from the +z axis (degrees, 0…180)
        aniso && !tiIso && error("anomaly: isotropic path only, or aniso = true with tiIso = true")
        for (l, I) in enumerate(CI)
            r = rM[I]; r > R && continue
            dvp, dvs, dρ = anomaly(r, atand(abs(sC[I[1]]), zC[I[2]]))
            dvp == 0 && dvs == 0 && dρ == 0 && continue          # untouched node: PREM bit for bit (30 Dec 2026)
            vp2 = (κ[l] + 4μ[l] / 3) / ρ[l]; vs2 = μ[l] / ρ[l]
            ρ[l] *= 1 + dρ; μ[l] = ρ[l] * vs2 * (1 + dvs)^2; κ[l] = ρ[l] * vp2 * (1 + dvp)^2 - 4μ[l] / 3
        end
    end
    ρS, λS, μS = copy(ρ), κ .- 2 .* μ ./ 3, copy(μ); ρF, κF = copy(ρ), copy(κ)
    # materials never interpolated across Γ: each side extended by its nearest node
    for A in (ρS, λS, μS); nearestFill!(A, solid); end
    for A in (ρF, κF); nearestFill!(A, fluid); end
    μS[.!(μS .> 0)] .= maximum(μS); ρF[.!(ρF .> 0)] .= 1.0; κF[.!(κF .> 0)] .= maximum(κF)
    S = [sC[I[1]] for I in CI]
    # the operators are affine in each field: stiffness (inertia field 0) and mass (inertia field sρ, moduli 0) are
    # built apart (real; cutCellRows takes real materials) and combined per frequency: A(ω) = K − ω̃² M
    zer = zeros(shape)
    modelsS = Any[zer, S .* λS, S .* μS, λS, μS, λS ./ S, μS ./ S]
    massS = Any[S .* ρS, zer, zer, zer, zer, zer, zer]
    modelsF = Any[zer, S ./ ρF, 1 ./ (S .* ρF)]
    massF = Any[S ./ κF, zer, zer]
    if aniso
        # radial TI (PREM A, C, F, L, N) rotated into (s, z, φ) at each node: 19 stiffness fields (header of the entry)
        Mu = ρ0 * v0^2
        # tiIso (30 Dec 2026, PREM vs Paul sb11 with Q): the TI path fed with the Voigt-isotropic κ, μ of the nodes
        # (after the anomaly, if any): A = C = κ + 4μ/3, F = κ − 2μ/3, L = N = μ (already in ρ0 v0² units)
        tens = [let r = min(rM[I], R), θ = atan(sC[I[1]], zC[I[2]])
                    tiIso ? tiTensor25D(κ[I] + 4μ[I] / 3, κ[I] + 4μ[I] / 3, κ[I] - 2μ[I] / 3, μ[I], μ[I], θ) :
                    tiTensor25D(prem.A(r) / Mu, prem.C(r) / Mu, prem.F(r) / Mu, prem.L(r) / Mu, prem.N(r) / Mu, θ)
                end for I in CI]
        comp(f) = map(f, tens)
        Cf = Dict(:C11 => comp(t -> t.C11), :C12 => comp(t -> t.C12), :C14 => comp(t -> t.C14), :C22 => comp(t -> t.C22),
                  :C24 => comp(t -> t.C24), :C44 => comp(t -> t.C44), :C13 => comp(t -> t.C13), :C23 => comp(t -> t.C23),
                  :C43 => comp(t -> t.C34), :C33 => comp(t -> t.C33), :C55 => comp(t -> t.C55), :C56 => comp(t -> t.C56),
                  :C66 => comp(t -> t.C66))
        for A in values(Cf); nearestFill!(A, solid); end
        bad = .!(Cf[:C44] .> 0)                                      # nodes never reached by the fill
        for (k, A) in Cf; A[bad] .= (k in (:C14, :C24, :C43, :C56) ? 0.0 : (k in (:C44, :C55, :C66) ? maximum(μS) : 1.0)); end
        stiff = Any[S .* Cf[:C11], S .* Cf[:C12], S .* Cf[:C14], S .* Cf[:C22], S .* Cf[:C24], S .* Cf[:C44],
                    Cf[:C13], Cf[:C23], Cf[:C43], Cf[:C33] ./ S,
                    S .* Cf[:C55], S .* Cf[:C56], S .* Cf[:C66], Cf[:C55], Cf[:C56], Cf[:C66],
                    Cf[:C55] ./ S, Cf[:C56] ./ S, Cf[:C66] ./ S]
        modelsS = Any[zer, stiff...]
        massS = Any[S .* ρS, (zer for _ in 1:19)...]
        if anelastic
            # 1/Q-weighted moduli, split as classic DSM (tipsv): κ-parts A−4N/3, C−4N/3, F+2N/3 with Qκ,
            # μ-parts 4N/3, 4N/3, −2N/3, L, N with Qμ. K(ω) = K + g(ω) KQ (g = a(ω) for DSM, SLS sum for the time march)
            tensQ = [let r = min(rM[I], R), θ = atan(sC[I[1]], zC[I[2]]), iκ = prem.iQκ(r), iμ = prem.iQμ(r),
                         A = tiIso ? κ[I] + 4μ[I] / 3 : prem.A(r) / Mu, C = tiIso ? κ[I] + 4μ[I] / 3 : prem.C(r) / Mu,
                         F = tiIso ? κ[I] - 2μ[I] / 3 : prem.F(r) / Mu, L = tiIso ? μ[I] : prem.L(r) / Mu, N = tiIso ? μ[I] : prem.N(r) / Mu
                        tiTensor25D((A - 4N / 3) * iκ + 4N / 3 * iμ, (C - 4N / 3) * iκ + 4N / 3 * iμ,
                                    (F + 2N / 3) * iκ - 2N / 3 * iμ, L * iμ, N * iμ, θ)
                     end for I in CI]
            CQ = Dict(k => map(t -> getfield(t, k == :C43 ? :C34 : k), tensQ) for k in keys(Cf))
            for A in values(CQ); nearestFill!(A, solid); A[bad] .= 0.0; end
            stiffQ = Any[S .* CQ[:C11], S .* CQ[:C12], S .* CQ[:C14], S .* CQ[:C22], S .* CQ[:C24], S .* CQ[:C44],
                         CQ[:C13], CQ[:C23], CQ[:C43], CQ[:C33] ./ S,
                         S .* CQ[:C55], S .* CQ[:C56], S .* CQ[:C66], CQ[:C55], CQ[:C56], CQ[:C66],
                         CQ[:C55] ./ S, CQ[:C56] ./ S, CQ[:C66] ./ S]
            modelsQ = Any[zer, stiffQ...]
        end
        nameS = "2p5DsphericalAnisoElasticFreqSingleForce_m$(m)"
    else
        nameS = "2p5DsphericalElasticFreqSingleForce_m$(m)"
    end
    recS, schS = freqRecipe25D(nameS; pts = pts)
    recF, schF = freqRecipe25D("2p5DsphericalAcousticFreq_m$(m)"; pts = pts)
    t0 = time()
    # ---- solid
    geomS = flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(φs, axesC); maxDegree = schS.maxDegree)
    nearS = [I for I in CI if abs(φs(xy(I))) < 2.5]
    cutOp(rec, sch, geom, near, models, lab) = (v = weakVolume25D(rec, models, lab);
        flexOPT.installRows(v, flexOPT.cutCellRows(sch, geom, near, models, v; side = :minus)))
    sysS = cutOp(recS, schS, geomS, nearS, modelsS, label * "KS"); sysSm = cutOp(recS, schS, geomS, nearS, massS, label * "MS")
    anelastic && !aniso && error("anelastic needs aniso = true (TI path)")
    sysSq = anelastic ? cutOp(recS, schS, geomS, nearS, modelsQ, label * "KQ") : nothing
    circleFoot(p, Rr) = (r = rad(p); nn = (p[1] / r, p[2] / r); ((Rr * nn[1], Rr * nn[2]), nn, r - Rr))
    solidFoot(p) = (r = rad(p); r > (Rcm + Rc) / 2 ? circleFoot(p, Rc) : (abs(r - Ric) < abs(r - Rcm) ? circleFoot(p, Ric) : circleFoot(p, Rcm)))
    coreFoot(p) = (r = rad(p); abs(r - Ric) < abs(r - Rcm) ? circleFoot(p, Ric) : circleFoot(p, Rcm))
    nodeAt(p) = CartesianIndex(clamp(round(Int, p[1] - sC[1]) + 1, 1, shape[1]), clamp(round(Int, p[2] - zC[1]) + 1, 1, shape[2]))
    # Lamé moduli of the traction ghosts: PREM just inside the solid at the foot point (crust below the surface,
    # lowermost mantle above the CMB, inner core below the ICB: all isotropic in PREM)
    function lame(xb)
        r = rad(xb); rin = r > (Rcm + Rc) / 2 ? Rc - 0.02 : (abs(r - Ric) < abs(r - Rcm) ? Ric - 0.02 : Rcm + 0.02)
        rr = rin * dx; μr = prem.μ(rr) / (ρ0 * v0^2)
        return (prem.κ(rr) / (ρ0 * v0^2) - 2μr / 3, μr)
    end
    if trueBC
        solidFootT(p) = (f = solidFoot(p); (f[1], f[2], f[3], rad(p) <= (Rcm + Rc) / 2))
        E1, Eχ1, ownS, _ = ghostMap25DTrue(axesC, solid, solidFootT, lame, m, fluid; fit = fit)
    else
        E1, ownS = ghostMap25D(axesC, solid, solidFoot, lame, m; fit = fit,
                               plainAt = xb -> core === :bm && rad(xb) < (Rcm + Rc) / 2 ? fitCore : nothing)
    end
    P2, unkS = parityMap25D(shape, ownS, sC, ((-1.0)^(m + 1), (-1.0)^(m + 1), (-1.0)^m))
    EE = E1 * P2; Ns = length(unkS)
    rightHalf = vec(Float64[sC[I[1]] > 0 for I in CI])
    maskS = flexOPT.supportRowMask(geomS; side = :minus) .* rightHalf
    KS = flexOPT.ghostReduce(sysS.A_unknown, EE, maskS, 3); MS = flexOPT.ghostReduce(sysSm.A_unknown, EE, maskS, 3)
    KQ = anelastic ? flexOPT.ghostReduce(sysSq.A_unknown, EE, maskS, 3) : nothing
    farAxis = vec(Float64[sC[I[1]] > 2 for I in CI])
    if axis !== :signed
        maskS = maskS .* farAxis; φS = geomS.levelSet.φ
        RK, RM = axis === :fold ? axisSolidRows(m, φS, sC, zC, Cf, ρS; trial = axisTrial) : mirrorSolidRows(m, φS, sC, zC, Cf, ρS; pts = pts)
        KS = foldReduce(sysS.A_unknown, RK, EE, maskS, 3); MS = foldReduce(sysSm.A_unknown, RM, EE, maskS, 3)
        anelastic && (KQ = foldReduce(sysSq.A_unknown, (axis === :fold ? axisSolidRows(m, φS, sC, zC, CQ, ρS; trial = axisTrial) :
                                                       mirrorSolidRows(m, φS, sC, zC, CQ, ρS; pts = pts, mass = false))[1], EE, maskS, 3))
    end
    # ---- fluid (χ)
    geomF = flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(φf, axesC); maxDegree = schF.maxDegree)
    nearF = [I for I in CI if abs(φf(xy(I))) < 2.5]
    sysF = cutOp(recF, schF, geomF, nearF, modelsF, label * "KF"); sysFm = cutOp(recF, schF, geomF, nearF, massF, label * "MF")
    if trueBC
        # n out of the fluid: +r̂ at the CMB (fluid inside), −r̂ at the ICB
        coreFootT(p) = (r = rad(p); abs(r - Ric) < abs(r - Rcm) ?
            (f = circleFoot(p, Ric); (f[1], (-f[2][1], -f[2][2]), f[3])) : circleFoot(p, Rcm))
        ρFat(xb) = (r = rad(xb); prem.ρ(dx * (abs(r - Ric) < abs(r - Rcm) ? Ric + 0.02 : Rcm - 0.02)) / ρ0)
        E1F, Eu1, ownF, _ = ghostMapScalarTrue(axesC, fluid, coreFootT, solid, ρFat; fit = fit)
    elseif core === :bm
        E1F, ownF = plainMapScalar(axesC, fluid, coreFoot, fitCore)
    else
        E1F, ownF = flexOPT.ghostMapScalar(axesC, fluid, coreFoot; fit = fit)
    end
    P2F, unkF = parityMap25D(shape, ownF, sC, ((-1.0)^m,))
    EP = E1F * P2F; Nf = length(unkF)
    maskF = flexOPT.supportRowMask(geomF; side = :minus) .* rightHalf
    KF = flexOPT.ghostReduce(sysF.A_unknown, EP, maskF, 1); MF = flexOPT.ghostReduce(sysFm.A_unknown, EP, maskF, 1)
    if axis !== :signed
        maskF = maskF .* farAxis; φF = geomF.levelSet.φ
        RKf, RMf = axis === :fold ? axisFluidRows(m, φF, sC, zC, 1 ./ ρF, 1 ./ κF; trial = axisTrial) : mirrorFluidRows(m, φF, sC, zC, 1 ./ ρF, 1 ./ κF; pts = pts)
        KF = foldReduce(sysF.A_unknown, RKf, EP, maskF, 1); MF = foldReduce(sysFm.A_unknown, RMf, EP, maskF, 1)
    end
    if trueBC
        Eχ = Eχ1 * P2F; Eu = Eu1 * P2
        Pr3 = sparse([lp + (f - 1) * Np for lp in 1:Np for f in 1:3], [(lp - 1) * 3 + f for lp in 1:Np for f in 1:3], ones(3Np), 3Np, 3Np)
        Ds = Diagonal(repeat(maskS, 3)); Df = Diagonal(maskF)
        KSχ = EE' * (Ds * (Pr3 * sysS.A_unknown)) * Eχ; MSχ = EE' * (Ds * (Pr3 * sysSm.A_unknown)) * Eχ
        KFu = EP' * (Df * sysF.A_unknown) * Eu; MFu = EP' * (Df * sysFm.A_unknown) * Eu
    else
        KSχ = spzeros(3Ns, Nf); MSχ = spzeros(3Ns, Nf); KFu = spzeros(Nf, 3Ns); MFu = spzeros(Nf, 3Ns); Eχ = spzeros(3Np, Nf)
    end
    # ---- coupling: s'-weighted hat matrix on the CMB (n out of the mantle) and the ICB (n out of the inner core)
    nθ(Rr) = max(720, ceil(Int, 16 * 2π * Rr))
    q2, n2, d2 = flexOPT.circleQuadrature((0.0, 0.0), Rcm, nθ(Rcm); outward = false)
    q1, n1, d1 = flexOPT.circleQuadrature((0.0, 0.0), Ric, nθ(Ric); outward = true)
    qs = vcat(q2, q1); ds = vcat(d2, d1) .* [q[1] for q in qs]
    Hn = flexOPT.interfaceHatMatrix(axesC, qs, vcat(n2, n1), ds)
    HnS, HnZ = Hn[1:Np, :], Hn[Np+1:2Np, :]
    if core === :bm
        # ∮ s W (·) n over Γ_h with the value pieces of the fluid recipe; geomF gives n out of the fluid = −n_s
        bV = boundaryScheme(freqParams25D("2p5DsphericalAcousticFreq_m0"; pts = pts), :value); pb = bV.maxDegree
        rec0, _ = freqRecipe25D("2p5DsphericalAcousticFreq_m0"; pts = pts)
        mV = Any[S, zer, zer]; prepV = weakVolume25D(rec0, mV, label * "BV"); BMom = boundaryMoments2D(geomF, pb)
        look(q) = c -> (haskey(BMom, c) ? BMom[c][q][1:pb+1, 1:pb+1] : zeros(pb + 1, pb + 1))
        nodesV = [I for I in CI if abs(φf(xy(I))) < 3.0]
        VS = rowsToSparse(boundaryRows(bV, look(2), nodesV, mV, prepV), Np); VZ = rowsToSparse(boundaryRows(bV, look(3), nodesV, mV, prepV), Np)
        # check on a linear pressure (both conventions integrate ∮ s p n ds): must agree to the Γ_h / circle difference
        pl = vec([1.0 + 0.01 * xy(I)[2] for I in CI]); hw = vec([xy(I)[2] for I in CI]) .* rightHalf
        @printf("  core coupling by boundary moments: ∮ s z p n_z: %.6e, hat %.6e; nnz %d / %d\n", -dot(hw, VZ * pl), dot(hw, HnZ * pl), nnz(VZ), nnz(HnZ))
        HnS, HnZ = -VS, -VZ
    end
    Dr = Diagonal(rightHalf); Z0 = spzeros(Np, Np)
    CE = EE' * (Diagonal(repeat(rightHalf, 3)) * vcat(HnS, Z0, HnZ)) * EP          # × ω̃² per frequency
    CF = EP' * (Dr * hcat(HnS, Z0, HnZ)) * EE
    if axis !== :signed
        BS, BF = axis === :fold ? axisCouplingRows(m, geomF.levelSet.φ, sC, zC; trial = axisTrial) : mirrorCouplingRows(m, geomF.levelSet.φ, sC, zC; pts = pts); Df = Diagonal(farAxis)
        CE = EE' * (Diagonal(repeat(farAxis, 3)) * vcat(HnS, Z0, HnZ) + BS) * EP
        CF = EP' * (Df * hcat(HnS, Z0, HnZ) + BF) * EE
    end
    # ---- source: force F_z on the axis (m = 0) or F_x (m = 1, cos convention: U_s, U_φ components)
    Rforce = sysS.R_force
    # moment-tensor source operator Γ_M (20 Dec 2026, point sources): R_force of the 2.5-D moment-tensor entry of the
    # same OPT configuration (−div M, test-function derivatives); independent of the material fields (dummy ones)
    RforceM = nothing
    if momentOp
        recM, _ = freqRecipe25D("2p5DsphericalElasticFreqMomentTensor_m$(m)"; pts = pts)
        # SPH25_RM_MODELS = ones (dummy fields) | real (the isotropic solid fields): the OPT source operator may depend
        # on the fields through the optimisation (20 Dec 2026 test)
        mM = get(ENV, "SPH25_RM_MODELS", "ones") == "real" ? modelsS : Any[ones(shape) for _ in 1:7]
        RforceM = weakVolume25D(recM, mM, label * "RM").R_force
    end
    @printf("  2.5-D m = %d, dx %.0f km: grid %s, %d solid + %d fluid unknowns, nnz K %.1f M (%.0f s)\n",
        m, dx / 1e3, string(shape), 3Ns, Nf, (nnz(KS) + nnz(KF)) / 1e6, time() - t0)
    return (; KS, MS, KF, MF, CE, CF, EE, EP, Ns, Nf, Np, shape, sC, zC, axesC, Rforce, RforceM, maskS, ρ0, v0, dx, m, unkS, unkF, solid, fluid, aniso,
            KSχ, MSχ, KFu, MFu, Eχ, KQ, axis)
end

"system matrix at the complex angular frequency ω (rad/s)"
function matrix25D(sys, ω)
    ω̃ = ω * sys.dx / sys.v0
    if hasproperty(sys, :KSχ)
        return [sys.KS .- ω̃^2 .* sys.MS  ω̃^2 .* (sys.CE .+ sys.KSχ .- ω̃^2 .* sys.MSχ);
                complex.(sys.CF .+ sys.KFu) .- ω̃^2 .* sys.MFu  sys.KF .- ω̃^2 .* sys.MF]
    end
    return [sys.KS .- ω̃^2 .* sys.MS  ω̃^2 .* sys.CE; complex.(sys.CF)  sys.KF .- ω̃^2 .* sys.MF]
end

"right-hand side of a point force (N) on the axis at radius rs (north pole): F_z for m = 0, F_x for m = 1"
function forceRHS25D(sys, F, rs)
    zc = rs / sys.dx; k = searchsortedlast(sys.zC, zc); t = zc - sys.zC[k]
    i1 = findfirst(s -> abs(s - 0.5) < 1e-9, sys.sC); i0 = findfirst(s -> abs(s + 0.5) < 1e-9, sys.sC)
    LI = LinearIndices(sys.shape); Np = sys.Np
    f = zeros(ComplexF64, 3Np)
    amp = F / (π * sys.ρ0 * sys.v0^2 * sys.dx^2)
    # the s-weighted equations are odd in s on the extended plane (fields of parity +1 → rows of parity −1), so the
    # axis force must be odd too: (3, +1, −1) for m = 0. (3, +1, +1) was the first version (over-forces by ~6–8 %).
    # SPH25_ODDSRC: 0 = even (default, first version), 1 = odd through R_force, 2 = direct (no R_force: b = φ_i(x_s) F/2π)
    srcMode = get(ENV, "SPH25_ODDSRC", "0"); oddAxis = srcMode == "1"
    comps = sys.m == 0 ? ((3, 1.0, oddAxis ? -1.0 : 1.0),) : ((1, 1.0, -1.0), (2, -1.0, 1.0))   # (field, sign at s'>0, sign at s'<0)
    # m = 1, F_x on the axis: f_s = F cos φ, f_φ = −F sin φ → U_s and U_φ forcing (U_φ ∝ sin φ: coefficient −1)
    for (fld, sgnR, sgnL) in comps, (kk, wz) in ((k, 1 - t), (k + 1, t))
        f[LI[i1, kk] + (fld - 1) * Np] += sgnR * amp * 0.5 * wz
        f[LI[i0, kk] + (fld - 1) * Np] += sgnL * amp * 0.5 * wz
    end
    P = sparse([lp + (fl - 1) * Np for lp in 1:Np for fl in 1:3], [(lp - 1) * 3 + fl for lp in 1:Np for fl in 1:3], ones(3Np), 3Np, 3Np)
    if srcMode == "2"
        f[[LI[i0, kk] + (fl - 1) * Np for kk in (k, k + 1) for fl in 1:3]] .= 0   # s' > 0 nodes only, identity
        b = sys.EE' * (Diagonal(repeat(sys.maskS, 3)) * f)                        # f is already field-blocked
    else
        b = sys.EE' * (Diagonal(repeat(sys.maskS, 3)) * (P * (sys.Rforce * f)))
    end
    return vcat(b, zeros(ComplexF64, sys.Nf))
end

"surface displacement (m): (u_r, u_θ) at polar angles θdeg (from the +z axis) of the order-m solution at φ = 0"
function surfaceU25D(sys, x, θdeg; R = planet1D.my1DDSMmodel.averagedPlanetRadiusInKilometer * 1e3, depth = 0.0)
    uF = sys.EE * x[1:3sys.Ns]; Np = sys.Np
    out = map(θdeg) do θ
        sP = (R - depth) * sind(θ) / sys.dx; zP = (R - depth) * cosd(θ) / sys.dx
        i = searchsortedlast(sys.sC, sP); k = searchsortedlast(sys.zC, zP)
        a = sP - sys.sC[i]; b = zP - sys.zC[k]; LI = LinearIndices(sys.shape)
        val(fl) = sum(w * uF[LI[ii, kk] + (fl - 1) * Np] for (ii, kk, w) in
            ((i, k, (1 - a) * (1 - b)), (i + 1, k, a * (1 - b)), (i, k + 1, (1 - a) * b), (i + 1, k + 1, a * b)))
        Us, Uφ, Uz = val(1), val(2), val(3)
        (ur = sys.dx * (Us * sind(θ) + Uz * cosd(θ)), uθ = sys.dx * (Us * cosd(θ) - Uz * sind(θ)), uφ = sys.dx * Uφ)
    end
    # order-m amplitudes: u_r, u_θ multiply cos mφ, u_φ multiplies sin mφ (third value added 20 Dec 2026; callers that
    # destructure two values are unchanged)
    return [o.ur for o in out], [o.uθ for o in out], [o.uφ for o in out]
end

# ---------------------------------------------------------------------------------------------------------------
# Ghosts with the TRUE fluid–solid conditions (Nobu, "B + C": the true interface condition with the normals).
# ghostMap25D / ghostMapScalar constrain the ghost polynomial by σ·n = 0 and ∂χ/∂n = 0 at the CMB / ICB, which is
# the right natural condition for the cut rows (the actual traction comes from the line integrals) but not the
# field's: σ_s·n = −p n = −ω̃² χ̃ n and ∂χ̃/∂n = ρ̃_f ũ_s·n. The extension then misrepresents the field next to Γ
# (first order). Here the constraint is C c = g with g read from the OTHER side (its own degree-q LS polynomial at
# the foot point):  c = S u + T g,  S = Z (W V Z)⁺ W,  T = (I − S V) C⁺.  Solid ghosts: g ∝ ω̃² χ (affine in ω̃²);
# fluid ghosts: g = ρ̃ u·n (no ω).

"LS value row of a field at xb from its own nodes (unconstrained degree-q fit): returns (pts, row)"
function _lsValueRow(own, xc, xb, ex, fit)
    pts = flexOPT._ghostFitNodes(own, xc, xb, fit.radius)
    length(pts) < length(ex) && return (pts, nothing)
    V = reduce(vcat, [flexOPT._gMono(xc(J), xb, ex)' for J in pts])
    w = [exp(-(hypot(xc(J)[1] - xb[1], xc(J)[2] - xb[2]) / fit.sigma)^2) for J in pts]
    W = Diagonal(sqrt.(w))
    return (pts, (flexOPT._gMono(xb, xb, ex)' * (pinv(W * V) * W)))
end

"""
    ghostMap25DTrue(axes, own, foot, lame, m, ownF, ρF; fit) -> (E, Eχ, ownIndex, ownFIndex)

Solid extension u_full = E u + ω̃² Eχ χ: traction ghosts with σ·n = −ω̃² χ(x_b) n at feet on the fluid side
(`foot` returns (xb, n, d, fluidSide::Bool)), σ·n = 0 at the free surface.
"""
function ghostMap25DTrue(axes, own, foot, lame, m, ownF; fit = flexOPT.GhostFit())
    shape = size(own); Np = prod(shape); h = (axes[1][2] - axes[1][1], axes[2][2] - axes[2][1])
    CI = CartesianIndices(shape); LI = LinearIndices(shape)
    ownIndex = [LI[I] for I in CI if own[I]]; Nown = length(ownIndex)
    ownFIndex = [LI[I] for I in CI if ownF[I]]; NF = length(ownFIndex)
    rank = zeros(Int, Np); rank[ownIndex] .= 1:Nown; rankF = zeros(Int, Np); rankF[ownFIndex] .= 1:NF
    xc(I) = ((axes[1][I[1]] - axes[1][1]) / h[1] + 1, (axes[2][I[2]] - axes[2][1]) / h[2] + 1)
    ex = flexOPT._ghostExponents(fit.q); nb = length(ex)
    Ei, Ej, Ev = Int[], Int[], Float64[]; Xi, Xj, Xv = Int[], Int[], Float64[]
    for (k, lp) in enumerate(ownIndex), f in 1:3
        push!(Ei, lp + (f - 1) * Np); push!(Ej, k + (f - 1) * Nown); push!(Ev, 1.0)
    end
    for I in CI
        own[I] && continue
        fb = foot((axes[1][I[1]], axes[2][I[2]])); fb === nothing && continue
        xbP, nn, d, fluidSide = fb
        abs(d) / h[1] <= fit.band || continue
        xb = ((xbP[1] - axes[1][1]) / h[1] + 1, (xbP[2] - axes[2][1]) / h[2] + 1)
        pts = flexOPT._ghostFitNodes(own, xc, xb, fit.radius); length(pts) < 3 && continue
        lam, mu = lame(xbP); sb = xbP[1]; abs(sb) < 0.25 && (sb = copysign(0.25, sb + eps()))
        V = reduce(vcat, [flexOPT._gMono(xc(J), xb, ex)' for J in pts])
        w = [exp(-(hypot(xc(J)[1] - xb[1], xc(J)[2] - xb[2]) / fit.sigma)^2) for J in pts]
        Z0 = zeros(size(V)); Vb = [V Z0 Z0; Z0 V Z0; Z0 Z0 V]; Wb = Diagonal(sqrt.(vcat(w, w, w)))
        e0 = flexOPT._gMono(xb, xb, ex); gs, gz = flexOPT._gDx(xb, xb, ex), flexOPT._gDz(xb, xb, ex)
        Cv = voigt25D(tiTensor25D(lam + 2mu, lam + 2mu, lam, mu, mu, 0.0))
        C = traction25D(Cv, nn, sb, m, e0, gs, gz)
        Zn = nullspace(C); S = Zn * pinv(Wb * Vb * Zn) * Wb
        T = (Matrix(1.0LinearAlgebra.I, 3nb, 3nb) - S * Vb) * pinv(C)                          # coefficients from the constraint value g (3)
        np_ = length(pts); mI = flexOPT._gMono(xc(I), xb, ex); z = zeros(nb)
        χrow = nothing
        if fluidSide
            ptsF, χrow = _lsValueRow(ownF, xc, xb, ex, fit)
        end
        for f in 1:3
            e = vcat(f == 1 ? mI : z, f == 2 ? mI : z, f == 3 ? mI : z)
            r = e' * S
            for j in eachindex(r)
                J = pts[mod1(j, np_)]; fs = (j - 1) ÷ np_ + 1
                abs(r[j]) > 1e-14 && (push!(Ei, LI[I] + (f - 1) * Np); push!(Ej, rank[LI[J]] + (fs - 1) * Nown); push!(Ev, r[j]))
            end
            if χrow !== nothing
                # g = −χ(xb) (n_s, n_z, 0) (to be multiplied by ω̃²)
                tg = (e' * T) * [-nn[1], -nn[2], 0.0]
                for (j, J) in enumerate(ptsF)
                    v = tg * χrow[j]; abs(v) > 1e-14 && (push!(Xi, LI[I] + (f - 1) * Np); push!(Xj, rankF[LI[J]]); push!(Xv, v))
                end
            end
        end
    end
    return sparse(Ei, Ej, Ev, 3Np, 3Nown), sparse(Xi, Xj, Xv, 3Np, NF), ownIndex, ownFIndex
end

"""
    ghostMapScalarTrue(axes, ownF, foot, ownS, ρF, m; fit) -> (E, Eu)

Fluid extension χ_full = E χ + Eu u: ghosts with ∂χ/∂n = ρ̃_f u_s(x_b)·n_f (n_f out of the fluid), u_s from the
solid's own LS polynomial at the foot point.
"""
function ghostMapScalarTrue(axes, ownF, foot, ownS, ρF; fit = flexOPT.GhostFit())
    shape = size(ownF); Np = prod(shape); h = (axes[1][2] - axes[1][1], axes[2][2] - axes[2][1])
    CI = CartesianIndices(shape); LI = LinearIndices(shape)
    ownIndex = [LI[I] for I in CI if ownF[I]]; Nown = length(ownIndex)
    ownSIndex = [LI[I] for I in CI if ownS[I]]; NS = length(ownSIndex)
    rank = zeros(Int, Np); rank[ownIndex] .= 1:Nown; rankS = zeros(Int, Np); rankS[ownSIndex] .= 1:NS
    xc(I) = ((axes[1][I[1]] - axes[1][1]) / h[1] + 1, (axes[2][I[2]] - axes[2][1]) / h[2] + 1)
    ex = flexOPT._ghostExponents(fit.q); nb = length(ex)
    Ei, Ej, Ev = Int[], Int[], Float64[]; Ui, Uj, Uv = Int[], Int[], Float64[]
    for (k, lp) in enumerate(ownIndex); push!(Ei, lp); push!(Ej, k); push!(Ev, 1.0); end
    for I in CI
        ownF[I] && continue
        fb = foot((axes[1][I[1]], axes[2][I[2]])); fb === nothing && continue
        xbP, nn, d = fb                                           # nn out of the fluid
        abs(d) / h[1] <= fit.band || continue
        xb = ((xbP[1] - axes[1][1]) / h[1] + 1, (xbP[2] - axes[2][1]) / h[2] + 1)
        pts = flexOPT._ghostFitNodes(ownF, xc, xb, fit.radius); length(pts) < 3 && continue
        V = reduce(vcat, [flexOPT._gMono(xc(J), xb, ex)' for J in pts])
        w = [exp(-(hypot(xc(J)[1] - xb[1], xc(J)[2] - xb[2]) / fit.sigma)^2) for J in pts]
        W = Diagonal(sqrt.(w))
        C = (nn[1] .* flexOPT._gDx(xb, xb, ex) .+ nn[2] .* flexOPT._gDz(xb, xb, ex))'
        Zn = nullspace(C); S = Zn * pinv(W * V * Zn) * W
        T = (Matrix(1.0LinearAlgebra.I, nb, nb) - S * V) * pinv(C)
        mI = flexOPT._gMono(xc(I), xb, ex)
        r = mI' * S
        for (j, J) in enumerate(pts); abs(r[j]) > 1e-14 && (push!(Ei, LI[I]); push!(Ej, rank[LI[J]]); push!(Ev, r[j])); end
        ptsS, urow = _lsValueRow(ownS, xc, xb, ex, fit)
        urow === nothing && continue
        tg = (mI' * T)[1] * ρF(xbP)
        for (j, J) in enumerate(ptsS), (f, nc) in ((1, nn[1]), (3, nn[2]))
            v = tg * nc * urow[j]; abs(v) > 1e-14 && (push!(Ui, LI[I]); push!(Uj, rankS[LI[J]] + (f - 1) * NS); push!(Uv, v))
        end
    end
    return sparse(Ei, Ej, Ev, Np, Nown), sparse(Ui, Uj, Uv, Np, 3NS), ownIndex, ownSIndex
end

"""
    forceRHS25DGauss(sys, F, rs; σ = 1.0) — vertical force (m = 0) spread as a 3-D Gaussian of width σ cells centred
on the axis at radius rs: the forcing field is the s-weighted density s̃ f̃ = s̃ G̃ F/(ρ0 v0² dx²), with SIGNED s
(odd on the extended plane, like the z-equation itself), so that the source is consistent with the rows near the
axis. Far field = point force × exp(−k²σ²/2) per wavenumber.
"""
function forceRHS25DGauss(sys, F, rs; σ = 1.0, normalise = get(ENV, "SPH25_GNORM", "0") == "1")
    zc = rs / sys.dx; Np = sys.Np; CI = CartesianIndices(sys.shape)
    f = zeros(ComplexF64, 3Np)
    c = F / (sys.ρ0 * sys.v0^2 * sys.dx^2) / ((2π)^1.5 * σ^3)
    for (lp, I) in enumerate(CI)
        s, z = sys.sC[I[1]], sys.zC[I[2]]
        g = exp(-(s^2 + (z - zc)^2) / (2σ^2)); g < 1e-14 && continue
        f[lp + 2Np] = s * c * g
    end
    P = sparse([lp + (fl - 1) * Np for lp in 1:Np for fl in 1:3], [(lp - 1) * 3 + fl for lp in 1:Np for fl in 1:3], ones(3Np), 3Np, 3Np)
    b = sys.EE' * (Diagonal(repeat(sys.maskS, 3)) * (P * (sys.Rforce * f)))
    n = sys.Ns; tot = F / (2π * sys.ρ0 * sys.v0^2 * sys.dx^2)
    @printf("  Gaussian source σ = %.2f cells: Σ b_z / (F/2π) = %.5f\n", σ, real(sum(b[2n+1:3n])) / tot)
    normalise && (b .*= tot / real(sum(b[2n+1:3n])))
    return vcat(b, zeros(ComplexF64, sys.Nf))
end

"""
    momentRHS25D(sys, M, rs; σ = 1.0)

Moment tensor (N m) on the axis at radius rs (north pole), Cartesian components at the pole M = (Mxx, Myy, Mzz, Mxz,
Myz, Mxy) with x = θ̂ on the meridian φ = 0, as a Gaussian of σ cells: f = −∇·(M g). Returns the right-hand side
of order sys.m (u = [U_s cos mφ, U_φ sin mφ, U_z cos mφ]):
  m = 0: Mss = Mφφ = (Mxx + Myy)/2, Mzz;   m = 1: Mxz (cos φ part; Myz, the sin φ part, needs the other parity);
  m = 2: D = (Mxx − Myy)/2 (cos 2φ part; Mxy, the sin 2φ part, needs the other parity).
"""
function momentRHS25D(sys, M, rs; σ = 1.0)
    Mxx, Myy, Mzz, Mxz, Myz, Mxy = M
    ((sys.m == 1 && Myz != 0) || (sys.m == 2 && Mxy != 0)) && @warn "sin-parity part ignored"
    zc = rs / sys.dx; Np = sys.Np; CI = CartesianIndices(sys.shape); f = zeros(3Np)
    cM = 1 / (sys.ρ0 * sys.v0^2 * sys.dx^3) / ((2π)^1.5 * σ^3)
    for (lp, I) in enumerate(CI)
        s, z = sys.sC[I[1]], sys.zC[I[2]]
        g = exp(-(s^2 + (z - zc)^2) / (2σ^2)); g < 1e-14 && continue
        gs, gz = -s / σ^2 * g, -(z - zc) / σ^2 * g
        Fs, Fφ, Fz = if sys.m == 0
            (-(Mxx + Myy) / 2 * gs, 0.0, -Mzz * gz)
        elseif sys.m == 1
            (-Mxz * gz, Mxz * gz, -Mxz * gs)
        elseif sys.m == 2
            D = (Mxx - Myy) / 2; (-D * gs, D * gs, 0.0)
        else
            (0.0, 0.0, 0.0)
        end
        f[lp] = s * cM * Fs; f[lp + Np] = s * cM * Fφ; f[lp + 2Np] = s * cM * Fz     # s-weighted
    end
    P = sparse([lp + (fl - 1) * Np for lp in 1:Np for fl in 1:3], [(lp - 1) * 3 + fl for lp in 1:Np for fl in 1:3], ones(3Np), 3Np, 3Np)
    b = sys.EE' * (Diagonal(repeat(sys.maskS, 3)) * (P * (sys.Rforce * f)))
    return vcat(b, zeros(sys.Nf))
end


# ---------------------------------------------------------------------------------------------------------------
# Point sources on the axis through Γ (N. Fuji, 20 Dec 2026: no Gaussian spreading; the source goes through the OPT
# operator of the same configuration as the fields, Γ f of the CMAME paper). The 3-D Dirac on the axis, s-weighted
# on the half-plane, is the discrete Dirac at the first column s = ½ (cell units): δ_h = 1/π there, so that
# Σ_{s>0} s δ_h = 1/2π = ∫ s δ³ ds dz; z linear between the two nearest rows. The mirror column s = −½ carries the
# parity copy of each density (stress parity of order m: σss, σzz, σφφ, σsφ ∝ (−1)^m; σsz, σφz ∝ (−1)^(m+1);
# s-weighted fields flip once more).
function _axisDirac(sys, rs)
    zc = rs / sys.dx; k = searchsortedlast(sys.zC, zc); a = zc - sys.zC[k]
    iR = findfirst(==(0.5), sys.sC); iL = findfirst(==(-0.5), sys.sC)
    LI = LinearIndices(sys.shape)
    return [(LI[iR, k], LI[iL, k], (1 - a) / π), (LI[iR, k + 1], LI[iL, k + 1], a / π)]
end

"""
    forceRHS25DPoint(sys, F, rs) — point force on the axis at radius rs: F = (Fs, Fz) cylindrical amplitudes of
order sys.m (m = 0: (0, F_z); m = 1: (F_x, 0) with U_s, U_φ cos/sin convention, F_φ = −F_x). Through sys.Rforce.
"""
function forceRHS25DPoint(sys, F, rs)
    Np = sys.Np; m = sys.m; f = zeros(3Np); c = 1 / (sys.ρ0 * sys.v0^2 * sys.dx^2)
    Fs, Fz = F; amps = (Fs, m == 1 ? -Fs : 0.0, Fz)
    par = ((-1.0)^m, (-1.0)^m, (-1.0)^(m + 1))          # s-weighted (s f): parity of U flipped once
    for (lR, lL, w) in _axisDirac(sys, rs), fl in 1:3
        v = 0.5 * c * amps[fl] * w; f[lR + (fl - 1) * Np] += v; f[lL + (fl - 1) * Np] += par[fl] * v
    end
    P = sparse([lp + (fl - 1) * Np for lp in 1:Np for fl in 1:3], [(lp - 1) * 3 + fl for lp in 1:Np for fl in 1:3], ones(3Np), 3Np, 3Np)
    b = sys.EE' * (Diagonal(repeat(sys.maskS, 3)) * (P * (sys.Rforce * f)))
    return vcat(b, zeros(sys.Nf))
end

"""
    momentRHS25DPoint(sys, M, rs) — point moment tensor (N m) on the axis at radius rs, M = (Mxx, Myy, Mzz, Mxz, Myz,
Mxy) as momentRHS25D, through Γ_M (build25D(...; momentOp = true)). Order amplitudes (cos parity):
  m = 0: Mss = Mφφ = (Mxx + Myy)/2, Mzz;  m = 1: Msz = Mxz, Mφz = −Mxz;  m = 2: Mss = D, Mφφ = −D, Msφ = −D.
"""
function momentRHS25DPoint(sys, M, rs)
    sys.RforceM === nothing && error("build25D(...; momentOp = true) first")
    Mxx, Myy, Mzz, Mxz, Myz, Mxy = M; m = sys.m
    ((m == 1 && Myz != 0) || (m == 2 && Mxy != 0)) && @warn "sin-parity part ignored"
    D = (Mxx - Myy) / 2; Np = sys.Np; c = 1 / (sys.ρ0 * sys.v0^2 * sys.dx^3); zc = rs / sys.dx
    CI = CartesianIndices(sys.shape); sv = vec([sys.sC[I[1]] for I in CI]); zv = vec([sys.zC[I[2]] - zc for I in CI]); zer = zeros(Np)
    # amplitudes of (σss, σzz, σsz, σsφ, σφz, σφφ) for order m
    A = m == 0 ? ((Mxx + Myy) / 2, Mzz, 0.0, 0.0, 0.0, (Mxx + Myy) / 2) :
        m == 1 ? (0.0, 0.0, Mxz, 0.0, -Mxz, 0.0) : m == 2 ? (D, 0.0, 0.0, -D, 0.0, -D) : ntuple(_ -> 0.0, 6)
    pσ = ((-1.0)^m, (-1.0)^m, (-1.0)^(m + 1), (-1.0)^m, (-1.0)^(m + 1), (-1.0)^m)
    # recipe fields (sσss, sσzz, sσsz, sσsφ, sσφz, σφφ, σsφ, σφz): (component, s-weighted?, linear test field (Us, Uφ, Uz),
    # exact work of that field on it ×2π/c per unit amplitude). Weak work of −div M with test w:
    #   sσss ∂s ws + sσzz ∂z wz + sσsz (∂z ws + ∂s wz) + sσsφ ∂s wφ + sσφz ∂z wφ + σφφ (ws + m wφ)/s·s − σsφ (m ws + wφ) − m σφz wz
    # (unweighted densities ∝ δ³ = δ(s)δ(z)/2πs: their work is the /s value on the axis). Each field is scaled to its own
    # exact work, so that every moment component is exact (the discrete Dirac at s = ½ and the trial interpolation of
    # odd densities across the axis otherwise weigh the fields differently: −0.54, −0.81, −1.18 for sσss, sσzz, σφφ).
    tests = Dict(1 => ((sv, zer, zer), 1.0), 2 => ((zer, zer, zv), 1.0), 3 => ((zv, zer, zer), 1.0),
                 4 => ((zer, sv, zer), 1.0), 5 => ((zer, zv, zer), 1.0), 6 => ((sv, zer, zer), 1.0),
                 7 => ((zer, sv, zer), -1.0), 8 => ((zer, zer, sv), -Float64(m)))
    fields = ((1, true), (2, true), (3, true), (4, true), (5, true), (6, false), (4, false), (5, false))
    P = sparse([lp + (fl - 1) * Np for lp in 1:Np for fl in 1:3], [(lp - 1) * 3 + fl for lp in 1:Np for fl in 1:3], ones(3Np), 3Np, 3Np)
    Dm = Diagonal(repeat(sys.maskS, 3)); r = zeros(3Np); msg = String[]
    for (q, (j, sw)) in enumerate(fields)
        iszero(A[j]) && continue
        f = zeros(8Np)
        for (lR, lL, w) in _axisDirac(sys, rs)
            v = c * w * (sw ? 0.5 : 1.0); par = pσ[j] * (sw ? -1.0 : 1.0)
            f[lR + (q - 1) * Np] += v; f[lL + (q - 1) * Np] += par * v
        end
        rq = Dm * (P * (sys.RforceM * f)); U, op = tests[q]
        W = dot(rq, vcat(U...)); E = c * op / 2π
        push!(msg, @sprintf("%d: %+.3f", q, W / E)); r .+= (A[j] * E / W) .* rq
    end
    # no net force (m = 0: u_z = 1; m = 1: u_x = 1), removed with the point force through Γ (no first moment)
    if m <= 1 && any(!iszero, A)
        u0 = m == 0 ? vcat(zer, zer, ones(Np)) : vcat(ones(Np), -ones(Np), zer); ff = zeros(3Np)
        for (lR, lL, w) in _axisDirac(sys, rs)
            if m == 0
                ff[lR + 2Np] += 0.5w; ff[lL + 2Np] -= 0.5w
            else
                ff[lR] += 0.5w; ff[lL] += 0.5w; ff[lR + Np] -= 0.5w; ff[lL + Np] -= 0.5w
            end
        end
        rF = Dm * (P * (sys.Rforce * ff)); netF = dot(r, u0) / dot(rF, u0); r .-= netF .* rF
        push!(msg, @sprintf("net force %.2e", netF / max(maximum(abs, A), 1e-300)))
    end
    println("  point moment source m = $m, Γ_M work / exact per field (rescaled to 1): ", join(msg, ", "))
    return vcat(sys.EE' * r, zeros(sys.Nf))
end

# ---------------------------------------------------------------------------------------------------------------
# Exact point moment source on the axis, M:∇w(0, z_s), read through the regular field (21 Dec 2026)
# The rows of the first two columns carry an O(1) error that does not depend on dx (axis_adjoint.jl: the adjoint field
# is 1.000 of the regular one from the 3rd column on, U_z 1.09 on the first): any source placed on those rows, the exact
# M:∇ of their test functions included, inherits it. Here w is the regular polynomial of order m (parities of
# Nissen-Meyer et al. 2007: m = 0: U_s ~ s, U_z ~ 1; m = 1: U_s = −U_φ ~ 1, U_z ~ s; m = 2: U_s = −U_φ ~ s, U_z ~ s²)
# determined by the nodes s = 2.5 … , and M:∇w is taken at s = 0 with the exact limit of the U/s terms. Nothing is
# calibrated on a seismogram.
"weights (is, kz, component, value) such that Σ value · w(node) = M:∇w(0, z_s) × (1 for m = 0, 2 for m ≥ 1), cell units"
function _regularMomentWeights(m, sC, zC, zc, M; sMin = 2.0, sMax = 7.0, zHalf = 5.0, degree = 7, σ = 4.0)
    Mxx, Myy, Mzz, Mxz, _, _ = M
    nodes = [(i, k) for i in eachindex(sC) for k in eachindex(zC) if sMin < sC[i] < sMax && abs(zC[k] - zc) <= zHalf]
    # basis: (kind, a, b) = s^a z^b; kinds: :P (U_s and −U_φ together, m ≥ 1), :s, :f, :z
    l = m == 1 ? 0 : 1; bas = Tuple{Symbol,Int,Int}[]
    for b in 0:degree, j in 0:degree
        l + 2j + b <= degree && (j == 0 ? push!(bas, (:P, l, b)) : (push!(bas, (:s, l + 2j, b)); m > 0 && push!(bas, (:f, l + 2j, b))))
        m + 2j + b <= degree && push!(bas, (:z, m + 2j, b))
    end
    comps = m == 0 ? (1, 3) : (1, 2, 3); A = zeros(length(nodes) * length(comps), length(bas)); wt = zeros(size(A, 1)); tag = Tuple{Int,Int,Int}[]
    for (n, (i, k)) in enumerate(nodes), (jc, c) in enumerate(comps)
        r = (n - 1) * length(comps) + jc; s = sC[i]; z = zC[k] - zc; push!(tag, (i, k, c)); wt[r] = exp(-((s / σ)^2 + (z / σ)^2) / 2)
        for (q, (kd, a, b)) in enumerate(bas)
            g = kd === :P ? (c == 1 ? 1.0 : c == 2 && m > 0 ? -1.0 : 0.0) : Float64((kd, c) in ((:s, 1), (:f, 2), (:z, 3)))
            A[r, q] = g * s^a * z^b
        end
    end
    L = zeros(length(bas)); at(t) = findfirst(==(t), bas)
    if m == 0; L[at((:z, 0, 1))] += Mzz; L[at((:P, 1, 0))] += Mxx + Myy          # ∂s U_s + U_s/s → 2 P: (Mxx+Myy)/2 · 2P
    elseif m == 1; L[at((:P, 0, 1))] += 2Mxz; L[at((:z, 1, 0))] += 2Mxz          # M_xz (∂z u_x + ∂x u_z)
    elseif m == 2; L[at((:P, 1, 0))] += 2 * (Mxx - Myy); end                       # (x, −y) P: (M_xx − M_yy) P
    B = Diagonal(wt) * A
    return tag, wt .* (B * ((B' * B) \ L))
end

"right-hand side of the exact point moment tensor at radius rs on the axis (no R_force, no rescaling)"
function momentRHS25DRegular(sys, M, rs; kw...)
    tag, v = _regularMomentWeights(sys.m, sys.sC, sys.zC, rs / sys.dx, M; kw...)
    c = 1 / (sys.ρ0 * sys.v0^2 * sys.dx^3) / 2π; LI = LinearIndices(sys.shape); r = zeros(3sys.Np)
    for ((i, k, f), x) in zip(tag, v); r[LI[i, k] + (f - 1) * sys.Np] += c * x; end
    return vcat(sys.EE' * r, zeros(sys.Nf))
end

include(joinpath(@__DIR__, "axisRows.jl"))      # rows next to the axis (axis = :fold) and their sources
include(joinpath(@__DIR__, "axisMirror.jl"))    # the axis as a mirror (axis = :mirror)
