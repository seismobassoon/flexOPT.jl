# dev/spherical25D_dec2026/lib/spherical25DLayered.jl
#
# 2.5-D frequency system with the solid discontinuities CUT (Nobu, 19 Dec 2026, "B + C": each side keeps its own
# equation and materials, the true interface condition is imposed with the exact normals, also for the
# discontinuities inside the rock):
#   * the solid is split into radial layers [a_r, b_r] (inner core; mantle cut at 670, 400, 220 km by default);
#     each layer has its OWN displacement field, its own operator (anisotropic 2.5-D entry, PREM of that layer
#     evaluated at the radius clamped into the layer, i.e. its polynomial continued across the interface instead
#     of the neighbour's values) and its own cut-cell rows;
#   * nodes of the other side within `band` of a layer's boundary carry ghost values of that layer's field:
#       - free surface, CMB, ICB (fluid side): degree-q polynomial on the layer's nodes with σ·n = 0 at the foot
#         point (as ghostMap25D; the fluid traction enters through the line integrals, as before);
#       - welded solid–solid interface: the two polynomials p_A (on A's nodes) and p_B (on B's nodes) are fitted
#         TOGETHER, constrained at the foot point by u_A = u_B and σ_A·n = σ_B·n (exact normal, each side with its
#         own tensor and the 2.5-D hoop terms); the ghost of A is p_A, of B is p_B;
#   * rows: every layer's rows whose test support touches the layer, reduced with the same extension map
#     (transposed test side), summed: K = Σ_r E_rᵀ D_r K_r E_r (and M, the couplings).
# All tensors: tiTensor25D (radial TI of PREM, or its Voigt-isotropic average with ti = false).

"6×6 (ss, zz, φφ, sz, sφ, φz; engineering shear) matrix of a tiTensor25D NamedTuple"
voigt25D(T) = [T.C11 T.C12 T.C13 T.C14 0 0; T.C12 T.C22 T.C23 T.C24 0 0; T.C13 T.C23 T.C33 T.C34 0 0;
               T.C14 T.C24 T.C34 T.C44 0 0; 0 0 0 0 T.C55 T.C56; 0 0 0 0 T.C56 T.C66]

"""
traction rows (t_s, t_z, t_φ) × [c_s; c_φ; c_z] of the polynomial coefficients at the foot point, for the 6×6
tensor Cv, normal nn = (n_s, n_z), signed s of the foot point sb, order m
"""
function traction25D(Cv, nn, sb, m, e0, gs, gz)
    z = zero(e0)
    # strain rows (each a 3-tuple over the components s, φ, z)
    ε = ((gs, z, z),                                   # e1 = ∂sU_s
         (z, z, gz),                                   # e2 = ∂zU_z
         (e0 ./ sb, m .* e0 ./ sb, z),                 # ε_φφ = (U_s + m U_φ)/s
         (gz, z, gs),                                  # γ_sz
         (-m .* e0 ./ sb, gs .- e0 ./ sb, z),          # γ_sφ
         (z, gz, -m .* e0 ./ sb))                      # γ_φz
    σ(I) = ntuple(c -> sum(Cv[I, K] .* ε[K][c] for K in 1:6), 3)
    row(a, b) = vcat((nn[1] .* a[c] .+ nn[2] .* b[c] for c in 1:3)...)'
    return [row(σ(1), σ(4)); row(σ(4), σ(2)); row(σ(5), σ(6))]
end

"""
    weldedGhostMaps25D(axes, owns, regionFoot, tensorOf, m; fit) -> (E, offsets, ownIdx)

Extension map of all solid layers at once: rows (3Np per layer, layer by layer, column ordering node + (c−1)Np),
columns = the own nodes of every layer (layer by layer, 3 components each). `regionFoot(r, p)` returns
(xb, n out of layer r, signed distance, neighbour layer index or 0 for a free/fluid side) in cell units, or nothing.
"""
function weldedGhostMaps25D(axes, owns, regionFoot, tensorOf, m; fit = flexOPT.GhostFit(), weld::Symbol = :joint)
    NR = length(owns); shape = size(owns[1]); Np = prod(shape)
    CI = CartesianIndices(shape); LI = LinearIndices(shape); h = (axes[1][2] - axes[1][1], axes[2][2] - axes[2][1])
    ownIdx = [[LI[I] for I in CI if o[I]] for o in owns]; Nown = length.(ownIdx)
    rank = [let v = zeros(Int, Np); v[ownIdx[r]] .= 1:Nown[r]; v end for r in 1:NR]
    coff = vcat(0, cumsum(3 .* Nown))                               # column offsets of the layers
    col(r, k, c) = coff[r] + k + (c - 1) * Nown[r]
    rowi(r, lp, c) = (r - 1) * 3Np + lp + (c - 1) * Np
    xc(I) = ((axes[1][I[1]] - axes[1][1]) / h[1] + 1, (axes[2][I[2]] - axes[2][1]) / h[2] + 1)
    ex = flexOPT._ghostExponents(fit.q); nb = length(ex)
    Ei, Ej, Ev = Int[], Int[], Float64[]
    for r in 1:NR, (k, lp) in enumerate(ownIdx[r]), c in 1:3
        push!(Ei, rowi(r, lp, c)); push!(Ej, col(r, k, c)); push!(Ev, 1.0)
    end
    nskip = 0
    for r in 1:NR, I in CI
        owns[r][I] && continue
        p = (axes[1][I[1]], axes[2][I[2]])
        fb = regionFoot(r, p); fb === nothing && continue
        xbP, nn, d, nbr = fb
        abs(d) / h[1] <= fit.band || continue
        xb = ((xbP[1] - axes[1][1]) / h[1] + 1, (xbP[2] - axes[2][1]) / h[2] + 1)
        sb = xbP[1]; abs(sb) < 0.25 && (sb = copysign(0.25, sb + eps()))
        e0 = flexOPT._gMono(xb, xb, ex); gs = flexOPT._gDx(xb, xb, ex); gz = flexOPT._gDz(xb, xb, ex)
        ptsA = flexOPT._ghostFitNodes(owns[r], xc, xb, fit.radius)
        length(ptsA) < 3 && (nskip += 1; continue)
        VA = reduce(vcat, [flexOPT._gMono(xc(J), xb, ex)' for J in ptsA])
        wA = [exp(-(hypot(xc(J)[1] - xb[1], xc(J)[2] - xb[2]) / fit.sigma)^2) for J in ptsA]
        TA = traction25D(tensorOf(r, xbP), nn, sb, m, e0, gs, gz)
        Z0 = zeros(size(VA))
        VbA = [VA Z0 Z0; Z0 VA Z0; Z0 Z0 VA]
        if nbr == 0 || weld in (:nitsche, :bm)
            # free/fluid side: traction-free fit; Nitsche welded side: plain LS extension (no constraint)
            Zn = nbr == 0 ? nullspace(TA) : Matrix(1.0LinearAlgebra.I, 3nb, 3nb); S = Zn * pinv(Diagonal(sqrt.(vcat(wA, wA, wA))) * VbA * Zn) * Diagonal(sqrt.(vcat(wA, wA, wA)))
            cols = [col(r, rank[r][LI[J]], c) for c in 1:3 for J in ptsA]
            mI = flexOPT._gMono(xc(I), xb, ex); zz = zeros(nb)
            for c in 1:3
                e = vcat(c == 1 ? mI : zz, c == 2 ? mI : zz, c == 3 ? mI : zz)
                rw = e' * S
                for j in eachindex(rw); abs(rw[j]) > 1e-14 && (push!(Ei, rowi(r, LI[I], c)); push!(Ej, cols[j]); push!(Ev, rw[j])); end
            end
        else
            ptsB = flexOPT._ghostFitNodes(owns[nbr], xc, xb, fit.radius)
            length(ptsB) < 3 && (nskip += 1; continue)
            VB = reduce(vcat, [flexOPT._gMono(xc(J), xb, ex)' for J in ptsB])
            wB = [exp(-(hypot(xc(J)[1] - xb[1], xc(J)[2] - xb[2]) / fit.sigma)^2) for J in ptsB]
            TB = traction25D(tensorOf(nbr, xbP), nn, sb, m, e0, gs, gz)
            Z1 = zeros(size(VB))
            VbB = [VB Z1 Z1; Z1 VB Z1; Z1 Z1 VB]
            Ze = zeros(1, nb)
            cont = [e0' Ze Ze; Ze e0' Ze; Ze Ze e0']                 # u_A − u_B at the foot
            C = [cont -cont; TA -TB]
            Vb = [VbA zeros(size(VbA, 1), size(VbB, 2)); zeros(size(VbB, 1), size(VbA, 2)) VbB]
            W = Diagonal(sqrt.(vcat(wA, wA, wA, wB, wB, wB)))
            Zn = nullspace(C); S = Zn * pinv(W * Vb * Zn) * W
            cols = vcat([col(r, rank[r][LI[J]], c) for c in 1:3 for J in ptsA],
                        [col(nbr, rank[nbr][LI[J]], c) for c in 1:3 for J in ptsB])
            mI = flexOPT._gMono(xc(I), xb, ex); zz = zeros(nb)
            for c in 1:3
                e = vcat(c == 1 ? mI : zz, c == 2 ? mI : zz, c == 3 ? mI : zz, zeros(3nb))
                rw = e' * S
                for j in eachindex(rw); abs(rw[j]) > 1e-14 && (push!(Ei, rowi(r, LI[I], c)); push!(Ej, cols[j]); push!(Ev, rw[j])); end
            end
        end
    end
    nskip > 0 && @printf("  welded ghosts: %d nodes skipped (fewer than 3 fit nodes)\n", nskip)
    return sparse(Ei, Ej, Ev, NR * 3Np, coff[end]), coff, ownIdx
end

"parity map of all layers: own nodes (both halves of the axis) → unknowns (s' > 0); returns P and the unknowns"
function parityMapLayers25D(shape, ownIdx, sC, m)
    blocks = [parityMap25D(shape, oi, sC, ((-1.0)^(m + 1), (-1.0)^(m + 1), (-1.0)^m)) for oi in ownIdx]
    return blockdiag((b[1] for b in blocks)...), [b[2] for b in blocks]
end

"""
    build25DLayered(m; dx, pts = 5, cuts = [5701e3, 5971e3, 6151e3], ti = true, ...) -> NamedTuple

Same as build25D(…; aniso = true) with the solid split at the radii `cuts` (m) into welded layers.
"""
function build25DLayered(m::Integer; dx, pts = 5, cuts = [5701e3, 5971e3, 6151e3], ti::Bool = true, ρ0 = 5000.0,
                         v0 = 1e4, pad = 6, ng = 4, prem = premVoigt(), fit = flexOPT.GhostFit(), label = "sph25DL",
                         testSide::Symbol = :continuous, weld::Symbol = :joint, γN = 20.0, anelastic::Bool = false)
    R = planet1D.my1DDSMmodel.averagedPlanetRadiusInKilometer * 1e3
    Rcmb = planet1D.my1DDSMmodel.averagedPlanetCMBInKilometer * 1e3
    Ricb = 1221.5e3
    K = ceil(Int, R / dx) + pad
    sC = collect(((1:(ng + K)) .- ng .- 0.5)); zC = collect(Float64.(-K:K))
    axesC = (sC, zC); shape = (length(sC), length(zC)); Np = prod(shape); CI = CartesianIndices(shape)
    rad(p) = hypot(p[1], p[2]); xy(I) = (sC[I[1]], zC[I[2]])
    # layers (cell units): inner core, then the mantle between the CMB, the cuts and the surface
    edges = vcat(Rcmb, sort(cuts), R) ./ dx
    layers = vcat([(0.0, Ricb / dx)], [(edges[i], edges[i+1]) for i in 1:length(edges)-1])
    NR = length(layers)
    φlayer(r, p) = r == 1 ? rad(p) - layers[1][2] : max(rad(p) - layers[r][2], layers[r][1] - rad(p))
    owns = [BitArray([φlayer(r, xy(I)) <= 0 for I in CI]) for r in 1:NR]
    Rc, Rcm, Ric = R / dx, Rcmb / dx, Ricb / dx
    φf(p) = max(Ric - rad(p), rad(p) - Rcm); fluid = BitArray([φf(xy(I)) <= 0 for I in CI])
    # neighbours: layer 1 (inner core) — fluid above; layer 2 — fluid below; welded between consecutive mantle layers
    function regionFoot(r, p)
        rr = rad(p); a, b = layers[r]; nr = (p[1] / rr, p[2] / rr)
        if r == 1 || abs(rr - b) <= abs(rr - a)
            nbr = (r == 1 || r == NR) ? 0 : r + 1
            return ((b * nr[1], b * nr[2]), nr, rr - b, nbr)
        else
            nbr = r == 2 ? 0 : r - 1
            return ((a * nr[1], a * nr[2]), (-nr[1], -nr[2]), a - rr, nbr)
        end
    end
    Mu = ρ0 * v0^2
    δ = 1.0 / (dx / 1e3)                                             # 1 km in cells: stay inside the layer
    rIn(r, rc) = clamp(rc, layers[r][1] + (r == 1 ? 0.0 : δ), layers[r][2] - δ) * dx
    function tensorAt(rm, θ)
        ti && return tiTensor25D(prem.A(rm) / Mu, prem.C(rm) / Mu, prem.F(rm) / Mu, prem.L(rm) / Mu, prem.N(rm) / Mu, θ)
        λ = (prem.κ(rm) - 2prem.μ(rm) / 3) / Mu; μ = prem.μ(rm) / Mu
        return tiTensor25D(λ + 2μ, λ + 2μ, λ, μ, μ, θ)
    end
    tensorOf(r, xb) = voigt25D(tensorAt(rIn(r, rad(xb)), atan(xb[1], xb[2])))
    S = [sC[I[1]] for I in CI]; zer = zeros(shape)
    nameS = "2p5DsphericalAnisoElasticFreqSingleForce_m$(m)"
    recS, schS = freqRecipe25D(nameS; pts = pts)
    recF, schF = freqRecipe25D("2p5DsphericalAcousticFreq_m$(m)"; pts = pts)
    cutOp(rec, sch, geom, near, models, lab) = (v = weakVolume25D(rec, models, lab);
        flexOPT.installRows(v, flexOPT.cutCellRows(sch, geom, near, models, v; side = :minus)))
    rightHalf = vec(Float64[sC[I[1]] > 0 for I in CI])
    t0 = time()
    sysK, sysM, masks, Rforces = Any[], Any[], Vector{Float64}[], Any[]
    sysKfull, stiffs, geoms = Any[], Any[], Any[]
    sysQ, sysQfull, stiffsQ = Any[], Any[], Any[]          # anelastic (22 Dec 2026): 1/Q-weighted moduli per layer
    for r in 1:NR
        tens = [tensorAt(rIn(r, rad(xy(I))), atan(sC[I[1]], zC[I[2]])) for I in CI]
        g(f) = map(f, tens)
        C11, C12, C14, C22, C24, C44 = g(t -> t.C11), g(t -> t.C12), g(t -> t.C14), g(t -> t.C22), g(t -> t.C24), g(t -> t.C44)
        C13, C23, C43, C33 = g(t -> t.C13), g(t -> t.C23), g(t -> t.C34), g(t -> t.C33)
        C55, C56, C66 = g(t -> t.C55), g(t -> t.C56), g(t -> t.C66)
        ρr = [prem.ρ(rIn(r, rad(xy(I)))) / ρ0 for I in CI]
        stiff = Any[S .* C11, S .* C12, S .* C14, S .* C22, S .* C24, S .* C44, C13, C23, C43, C33 ./ S,
                    S .* C55, S .* C56, S .* C66, C55, C56, C66, C55 ./ S, C56 ./ S, C66 ./ S]
        φr(p) = φlayer(r, p)
        geom = flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(φr, axesC); maxDegree = schS.maxDegree)
        near = [I for I in CI if abs(φr(xy(I))) < 2.5]
        kfull = cutOp(recS, schS, geom, near, Any[zer, stiff...], label * "K$r")
        push!(sysK, kfull.A_unknown)
        weld === :bm && (push!(sysKfull, kfull); push!(stiffs, Any[zer, stiff...]); push!(geoms, geom))
        if anelastic
            # as build25D: tipsv split, κ-parts A−4N/3, C−4N/3, F+2N/3 with Qκ, μ-parts 4N/3, 4N/3, −2N/3, L, N with Qμ
            tQ = [let rm = rIn(r, rad(xy(I))), θ = atan(sC[I[1]], zC[I[2]]), iκ = prem.iQκ(rm), iμ = prem.iQμ(rm),
                      A = prem.A(rm) / Mu, C = prem.C(rm) / Mu, F = prem.F(rm) / Mu, L = prem.L(rm) / Mu, N = prem.N(rm) / Mu
                     tiTensor25D((A - 4N / 3) * iκ + 4N / 3 * iμ, (C - 4N / 3) * iκ + 4N / 3 * iμ,
                                 (F + 2N / 3) * iκ - 2N / 3 * iμ, L * iμ, N * iμ, θ)
                  end for I in CI]
            q(f) = map(f, tQ)
            stQ = Any[zer, S .* q(t -> t.C11), S .* q(t -> t.C12), S .* q(t -> t.C14), S .* q(t -> t.C22), S .* q(t -> t.C24),
                      S .* q(t -> t.C44), q(t -> t.C13), q(t -> t.C23), q(t -> t.C34), q(t -> t.C33) ./ S,
                      S .* q(t -> t.C55), S .* q(t -> t.C56), S .* q(t -> t.C66), q(t -> t.C55), q(t -> t.C56), q(t -> t.C66),
                      q(t -> t.C55) ./ S, q(t -> t.C56) ./ S, q(t -> t.C66) ./ S]
            kq = cutOp(recS, schS, geom, near, stQ, label * "Q$r")
            push!(sysQ, kq.A_unknown); push!(sysQfull, kq); push!(stiffsQ, stQ)
        end
        sm = cutOp(recS, schS, geom, near, Any[S .* ρr, (zer for _ in 1:19)...], label * "M$r")
        push!(sysM, sm.A_unknown)
        push!(masks, flexOPT.supportRowMask(geom; side = :minus) .* rightHalf)
        @printf("  layer %d [%.0f, %.0f] km: %d own nodes (%.0f s)\n", r, layers[r][1] * dx / 1e3, layers[r][2] * dx / 1e3, count(owns[r]), time() - t0)
        push!(Rforces, sm.R_force)
    end
    E1, coff, ownIdx = weldedGhostMaps25D(axesC, owns, regionFoot, tensorOf, m; fit = fit, weld = weld)
    weld in (:nitsche, :bm) && (testSide = :transposed)
    P2, unk = parityMapLayers25D(shape, ownIdx, sC, m)
    EE = E1 * P2                                                      # (NR·3Np) × (all solid unknowns)
    Eblk(r) = EE[(r-1)*3Np+1:r*3Np, :]
    # TEST side. Transposed (row of a ghost node distributed like its value) is right where the other side is
    # fluid or air: the weak form there carries no interface term. Across a WELDED interface the test functions
    # must be continuous, otherwise ∮ σ·n (w_A − w_B) survives: the row of layer r at a node owned by another
    # solid layer is the plain hat of that node, assigned to that layer's unknown (owner's identity row of E1).
    T1 = if testSide === :continuous
        owner = zeros(Int, Np); for r in NR:-1:1, lp in ownIdx[r]; owner[lp] = r; end
        Ti, Tj, Tv = Int[], Int[], Float64[]
        rowsE = rowvals(sparse(E1')); valsE = nonzeros(sparse(E1')); Et = sparse(E1')
        for r in 1:NR, c in 1:3, lp in 1:Np
            row = (r - 1) * 3Np + lp + (c - 1) * Np
            src = owner[lp] == 0 ? row : (owner[lp] - 1) * 3Np + lp + (c - 1) * Np
            for q in nzrange(Et, src); push!(Ti, row); push!(Tj, rowvals(Et)[q]); push!(Tv, nonzeros(Et)[q]); end
        end
        sparse(Ti, Tj, Tv, size(E1)...)
    else
        E1
    end
    TT = T1 * P2; Tblk(r) = TT[(r-1)*3Np+1:r*3Np, :]
    Pr = sparse([lp + (f - 1) * Np for lp in 1:Np for f in 1:3], [(lp - 1) * 3 + f for lp in 1:Np for f in 1:3], ones(3Np), 3Np, 3Np)
    red(Mr, r) = Tblk(r)' * (Diagonal(repeat(masks[r], 3)) * (Pr * Mr)) * Eblk(r)
    KS = sum(red(sysK[r], r) for r in 1:NR); MS = sum(red(sysM[r], r) for r in 1:NR)
    KQ = anelastic ? sum(red(sysQ[r], r) for r in 1:NR) : nothing
    if weld === :bm
        KS = KS + boundaryMomentTerms25D(nameS, pts, layers, sysKfull, stiffs, geoms, S, zer, masks, Tblk, Eblk, Pr, Np, tensorOf, γN, rad)
        # the traction in the consistency term carries the 1/Q part too (σ = (C + g C_Q) ε); no penalty on KQ (γ = 0)
        anelastic && (KQ = KQ + boundaryMomentTerms25D(nameS, pts, layers, sysQfull, stiffsQ, geoms, S, zer, masks, Tblk, Eblk, Pr, Np, tensorOf, 0.0, rad))
    end
    if weld === :nitsche
        KG = nitscheBlocks25D(axesC, owns, coff, [(r, r + 1, layers[r][2]) for r in 2:NR-1], tensorOf, m, γN; fit = fit,
                              E1 = get(ENV, "SPH25_NITSCHE_HAT", "1") == "1" ? E1 : nothing)
        KS = KS + P2' * KG * P2
        @printf("  Nitsche on %d welded interfaces (γ = %.0f): nnz %d\n", NR - 2, γN, nnz(KG))
    end
    Ns = size(EE, 2)
    # fluid
    modelsF = Any[zer, S ./ [prem.ρ(clamp(dx * rad(xy(I)), Ricb + 1e3, Rcmb - 1e3)) / ρ0 for I in CI],
                  1 ./ (S .* [prem.ρ(clamp(dx * rad(xy(I)), Ricb + 1e3, Rcmb - 1e3)) / ρ0 for I in CI])]
    massF = Any[S ./ [prem.κ(clamp(dx * rad(xy(I)), Ricb + 1e3, Rcmb - 1e3)) / Mu for I in CI], zer, zer]
    geomF = flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(φf, axesC); maxDegree = schF.maxDegree)
    nearF = [I for I in CI if abs(φf(xy(I))) < 2.5]
    sysF = cutOp(recF, schF, geomF, nearF, modelsF, label * "KF"); sysFm = cutOp(recF, schF, geomF, nearF, massF, label * "MF")
    circleFoot(p, Rr) = (r = rad(p); nn = (p[1] / r, p[2] / r); ((Rr * nn[1], Rr * nn[2]), nn, r - Rr))
    coreFoot(p) = (r = rad(p); abs(r - Ric) < abs(r - Rcm) ? circleFoot(p, Ric) : circleFoot(p, Rcm))
    E1F, ownF = flexOPT.ghostMapScalar(axesC, fluid, coreFoot)
    P2F, unkF = parityMap25D(shape, ownF, sC, ((-1.0)^m,))
    EP = E1F * P2F; Nf = length(unkF)
    maskF = flexOPT.supportRowMask(geomF; side = :minus) .* rightHalf
    KF = flexOPT.ghostReduce(sysF.A_unknown, EP, maskF, 1); MF = flexOPT.ghostReduce(sysFm.A_unknown, EP, maskF, 1)
    # couplings: CMB with layer 2 (lowermost mantle), ICB with layer 1 (inner core)
    nθ(Rr) = max(720, ceil(Int, 16 * 2π * Rr))
    function hatBlocks(Rr, outward)
        q, n, d = flexOPT.circleQuadrature((0.0, 0.0), Rr, nθ(Rr); outward = outward)
        H = flexOPT.interfaceHatMatrix(axesC, q, n, d .* [p[1] for p in q]); (H[1:Np, :], H[Np+1:2Np, :])
    end
    Dr = Diagonal(rightHalf); Z0 = spzeros(Np, Np)
    CE = spzeros(Ns, Nf); CF = spzeros(Nf, Ns)
    for (r, Rr, outward) in ((2, Rcm, false), (1, Ric, true))
        Hs, Hz = hatBlocks(Rr, outward); Er = Eblk(r)
        CE += Tblk(r)' * (Diagonal(repeat(rightHalf, 3)) * vcat(Hs, Z0, Hz)) * EP
        CF += EP' * (Dr * hcat(Hs, Z0, Hz)) * Er
    end
    @printf("  2.5-D layered m = %d, dx %.1f km, %d solid layers: %d solid + %d fluid unknowns, nnz K %.1f M (%.0f s)\n",
        m, dx / 1e3, NR, Ns, Nf, (nnz(KS) + nnz(KF)) / 1e6, time() - t0)
    return (; KS, MS, KQ, KF, MF, CE, CF, EE, EP, Ns, Nf, Np, shape, sC, zC, axesC, Rforces, masks, layers, unk, owns,
            TT, ρ0, v0, dx, m, NR, layerOfRadius = rc -> findfirst(l -> l[1] <= rc / dx <= l[2], layers))
end

"point force on the axis (as forceRHS25D) for the layered system"
function forceRHS25DLayered(sys, F, rs)
    r = sys.layerOfRadius(rs); Np = sys.Np
    zc = rs / sys.dx; k = searchsortedlast(sys.zC, zc); t = zc - sys.zC[k]
    i1 = findfirst(s -> abs(s - 0.5) < 1e-9, sys.sC); i0 = findfirst(s -> abs(s + 0.5) < 1e-9, sys.sC)
    LI = LinearIndices(sys.shape); f = zeros(ComplexF64, 3Np)
    amp = F / (π * sys.ρ0 * sys.v0^2 * sys.dx^2)
    comps = sys.m == 0 ? ((3, 1.0, 1.0),) : ((1, 1.0, -1.0), (2, -1.0, 1.0))
    for (fld, sR, sL) in comps, (kk, wz) in ((k, 1 - t), (k + 1, t))
        f[LI[i1, kk] + (fld - 1) * Np] += sR * amp * 0.5 * wz
        f[LI[i0, kk] + (fld - 1) * Np] += sL * amp * 0.5 * wz
    end
    Pr = sparse([lp + (fl - 1) * Np for lp in 1:Np for fl in 1:3], [(lp - 1) * 3 + fl for lp in 1:Np for fl in 1:3], ones(3Np), 3Np, 3Np)
    Er = sys.TT[(r-1)*3Np+1:r*3Np, :]
    b = Er' * (Diagonal(repeat(sys.masks[r], 3)) * (Pr * (sys.Rforces[r] * f)))
    return vcat(b, zeros(ComplexF64, sys.Nf))
end

"surface (u_r, u_θ) of the layered solution: the top layer's field"
function surfaceU25DLayered(sys, x, θdeg)
    top = (; EE = sys.EE[(sys.NR-1)*3sys.Np+1:sys.NR*3sys.Np, :], Ns = sys.Ns, Np = sys.Np, sC = sys.sC, zC = sys.zC,
           shape = sys.shape, dx = sys.dx)
    uF = top.EE * x[1:sys.Ns]
    R = planet1D.my1DDSMmodel.averagedPlanetRadiusInKilometer * 1e3
    LI = LinearIndices(sys.shape); Np = sys.Np
    out = map(θdeg) do θ
        sP = R * sind(θ) / sys.dx; zP = R * cosd(θ) / sys.dx
        i = searchsortedlast(sys.sC, sP); k = searchsortedlast(sys.zC, zP); a = sP - sys.sC[i]; b = zP - sys.zC[k]
        val(fl) = sum(w * uF[LI[ii, kk] + (fl - 1) * Np] for (ii, kk, w) in
            ((i, k, (1 - a) * (1 - b)), (i + 1, k, a * (1 - b)), (i, k + 1, (1 - a) * b), (i + 1, k + 1, a * b)))
        Us, Uz = val(1), val(3)
        (ur = sys.dx * (Us * sind(θ) + Uz * cosd(θ)), uθ = sys.dx * (Us * cosd(θ) - Uz * sind(θ)))
    end
    return [o.ur for o in out], [o.uθ for o in out]
end

matrix25DLayered(sys, ω) = matrix25D(sys, ω)


"""
    nitscheBlocks25D(axes, owns, coff, ifaces, tensorOf, m, γ; fit) -> KG (columns/rows = own-node columns of E1)

Symmetric Nitsche terms on the welded circles ifaces = [(A, B, radius in cells)], n from A (inside) to B:
  −∫ {σ(u)·n}·[w] s dΓ − ∫ {σ(w)·n}·[u] s dΓ + γ μ̄ ∫ [u]·[w] s dΓ   (h = 1 cell, κ_A = κ_B = ½).
Traces from the own-side LS polynomial of each layer at the quadrature point (unconstrained degree-q fit), the
traction with the 2.5-D hoop terms (traction25D). Only the half plane s > 0 (where the rows live).
"""
function nitscheBlocks25D(axes, owns, coff, ifaces, tensorOf, m, γ; fit = flexOPT.GhostFit(), E1 = nothing)
    shape = size(owns[1]); Np = prod(shape); CI = CartesianIndices(shape); LI = LinearIndices(shape)
    h = (axes[1][2] - axes[1][1], axes[2][2] - axes[2][1])
    ownIdx = [[LI[I] for I in CI if o[I]] for o in owns]; Nown = length.(ownIdx)
    rank = [let v = zeros(Int, Np); v[ownIdx[r]] .= 1:Nown[r]; v end for r in eachindex(owns)]
    xc(I) = ((axes[1][I[1]] - axes[1][1]) / h[1] + 1, (axes[2][I[2]] - axes[2][1]) / h[2] + 1)
    ex = flexOPT._ghostExponents(fit.q); nb = length(ex)
    Ntot = coff[end]
    Ki, Kj, Kv = Int[], Int[], Float64[]
    # v2 (E1 given): the TEST traces [w] are the bilinear hats of the extended test field (E1 rows), like the
    # fluid coupling (interfaceHatMatrix), so that −∫{σn}[w] cancels the boundary term the cut rows leave out.
    Hi, Hj, Hv = Int[], Int[], Float64[]; Li, Lj, Lv = Int[], Int[], Float64[]; Si, Sj, Sv = Int[], Int[], Float64[]
    wv = Float64[]; gv = Float64[]; nrow = 0
    function hatRows!(r, p, sgn, row0)
        i = searchsortedlast(axes[1], p[1]); k = searchsortedlast(axes[2], p[2])
        a = (p[1] - axes[1][i]) / h[1]; bb = (p[2] - axes[2][k]) / h[2]
        for (ii, kk, w) in ((i, k, (1 - a) * (1 - bb)), (i + 1, k, a * (1 - bb)), (i, k + 1, (1 - a) * bb), (i + 1, k + 1, a * bb)), c in 1:3
            push!(Hi, row0 + c); push!(Hj, (r - 1) * 3Np + LI[ii, kk] + (c - 1) * Np); push!(Hv, sgn * w)
        end
    end
    function traces(r, xbP, nn)
        xb = ((xbP[1] - axes[1][1]) / h[1] + 1, (xbP[2] - axes[2][1]) / h[2] + 1)
        pts = flexOPT._ghostFitNodes(owns[r], xc, xb, fit.radius)
        V = reduce(vcat, [flexOPT._gMono(xc(J), xb, ex)' for J in pts])
        w = [exp(-(hypot(xc(J)[1] - xb[1], xc(J)[2] - xb[2]) / fit.sigma)^2) for J in pts]
        W = Diagonal(sqrt.(w)); Sc = pinv(W * V) * W                       # nb × np
        Z = zeros(nb, length(pts)); S3 = [Sc Z Z; Z Sc Z; Z Z Sc]            # 3nb × 3np (components s, φ, z)
        e0 = flexOPT._gMono(xb, xb, ex); gs = flexOPT._gDx(xb, xb, ex); gz = flexOPT._gDz(xb, xb, ex)
        ze = zeros(1, nb)
        val = [e0' ze ze; ze e0' ze; ze ze e0'] * S3                         # (u_s, u_φ, u_z)
        tr = traction25D(tensorOf(r, xbP), nn, xbP[1], m, e0, gs, gz) * S3    # (t_s, t_z, t_φ)
        tr = tr[[1, 3, 2], :]                                                # reorder → (t_s, t_φ, t_z)
        cols = [coff[r] + rank[r][LI[J]] + (c - 1) * Nown[r] for c in 1:3 for J in pts]
        return val, tr, cols
    end
    μ̄ = 0.0
    for (A, B, Rw) in ifaces
        q, nq, d = flexOPT.circleQuadrature((0.0, 0.0), Rw, max(720, ceil(Int, 16 * 2π * Rw)); outward = true)
        for (k, p) in enumerate(q)
            p[1] > 0 || continue
            nn = nq[k]; wq = d[k] * p[1]
            vA, tA, cA = traces(A, p, nn); vB, tB, cB = traces(B, p, nn)
            μA = tensorOf(A, p)[6, 6]; μB = tensorOf(B, p)[6, 6]; mu = max(μA, μB); μ̄ = max(μ̄, mu)
            cols = vcat(cA, cB)
            J = hcat(vA, -vB)                                                # [u]
            Sg = hcat(0.5 .* tA, 0.5 .* tB)                                  # {σ·n}
            if E1 === nothing
                Kloc = wq .* (-(J' * Sg) .- (Sg' * J) .+ γ * mu .* (J' * J))
                for b in eachindex(cols), a in eachindex(cols)
                    v = Kloc[a, b]; abs(v) > 1e-15 && (push!(Ki, cols[a]); push!(Kj, cols[b]); push!(Kv, v))
                end
            else
                hatRows!(A, p, 1.0, nrow); hatRows!(B, p, -1.0, nrow)
                for c in 1:3, j in eachindex(cols)
                    abs(J[c, j]) > 1e-15 && (push!(Li, nrow + c); push!(Lj, cols[j]); push!(Lv, J[c, j]))
                    abs(Sg[c, j]) > 1e-15 && (push!(Si, nrow + c); push!(Sj, cols[j]); push!(Sv, Sg[c, j]))
                end
                append!(wv, fill(wq, 3)); append!(gv, fill(γ * mu, 3)); nrow += 3
            end
        end
    end
    E1 === nothing && return sparse(Ki, Kj, Kv, Ntot, Ntot)
    Jh = sparse(Hi, Hj, Hv, nrow, size(E1, 1)) * E1                         # [w] by hats of the extended field
    Jl = sparse(Li, Lj, Lv, nrow, Ntot); Sg = sparse(Si, Sj, Sv, nrow, Ntot)
    W = Diagonal(wv); G = Diagonal(wv .* gv)
    return -(Jh' * W * Sg) .- (Sg' * W * Jl) .+ (Jh' * G * Jl)
end


# ---------------------------------------------------------------------------------------------------------------
# Γ terms from the boundary moments of the recipe (dev/cutCells/boundaryMoments; Nobu, 20 Dec 2026): for every
# welded interface A | B (A inside, n out of A), with F_r the boundary-flux rows of layer r (same pieces as its cut
# rows, test order lowered, boundary moments of Γ_h) and V the value rows (∮ s W u):
#   rows of A: −½ (F_A u_A + F_B u_B) + γ μ̄ V (u_A − u_B),   rows of B: +½ (F_A u_A + F_B u_B) − γ μ̄ V (u_A − u_B)
# (consistency + penalty; the symmetric term is left out — it changed nothing in 1-D, bar1D.jl BM_SYM=0).
!@isdefined(boundaryScheme) && include(joinpath(@__DIR__, "..", "..", "cutCells", "boundaryMoments", "boundaryMoments.jl"))
const _BM_SCHEMES = Dict{Any,Any}()
function boundaryMomentTerms25D(nameS, pts, layers, sysKfull, stiffs, geoms, S, zer, masks, Tblk, Eblk, Pr, Np, tensorOf, γ, rad)
    P = freqParams25D(nameS; pts = pts)
    bs = get!(_BM_SCHEMES, (nameS, pts)) do
        (boundaryScheme(P, :flux; axis = 1), boundaryScheme(P, :flux; axis = 2), boundaryScheme(P, :value))
    end
    p = maximum(b.maxDegree for b in bs)
    NR = length(layers); total = spzeros(size(Tblk(1), 2), size(Eblk(1), 2))
    trim(B) = B[1:p+1, 1:p+1]
    for A in 2:NR-1
        Bl = A + 1; Rw = layers[A][2]
        BM = boundaryMoments2D(geoms[A], p)
        filter!(kv -> abs(rad((kv[1][1] + 0.5, kv[1][2] + 0.5)) - 0.0) >= 0 &&
            abs(hypot(geoms[A].levelSet.axes[1][kv[1][1]] + 0.5, geoms[A].levelSet.axes[2][kv[1][2]] + 0.5) - Rw) < 2.0, BM)
        look(k) = c -> (haskey(BM, c) ? trim(BM[c][k]) : zeros(p + 1, p + 1))
        ax = geoms[A].levelSet.axes
        nodes = [I for I in CartesianIndices((length(ax[1]), length(ax[2]))) if abs(hypot(ax[1][I[1]], ax[2][I[2]]) - Rw) < 3.0]
        flux(r) = rowsToSparse(boundaryRows(bs[1], look(2), nodes, stiffs[r], sysKfull[r]), 3Np) .+
                  rowsToSparse(boundaryRows(bs[2], look(3), nodes, stiffs[r], sysKfull[r]), 3Np)
        FA, FB = flux(A), flux(Bl)
        V = rowsToSparse(boundaryRows(bs[3], look(1), nodes, Any[S, (zer for _ in 1:19)...], sysKfull[A]), 3Np)
        xw = (0.7Rw, 0.7Rw); μ̄ = max(tensorOf(A, xw)[6, 6], tensorOf(Bl, xw)[6, 6])
        red2(M, r, c) = Tblk(r)' * (Diagonal(repeat(masks[r], 3)) * (Pr * M)) * Eblk(c)
        total += red2(-0.5 .* FA .+ γ * μ̄ .* V, A, A) .+ red2(-0.5 .* FB .- γ * μ̄ .* V, A, Bl) .+
                 red2(0.5 .* FA .- γ * μ̄ .* V, Bl, A) .+ red2(0.5 .* FB .+ γ * μ̄ .* V, Bl, Bl)
        @printf("  boundary-moment Γ terms at r = %.1f cells: %d cut cells, %d rows, nnz F %d + %d, V %d (μ̄ = %.3f, γ = %.0f)\n",
            Rw * sysKfull[A].NpointsSpace * 0 + Rw, length(BM), length(nodes), nnz(FA), nnz(FB), nnz(V), μ̄, γ)
    end
    return total
end


# ---------------------------------------------------------------------------------------------------------------
# Views for the build25D callers (22 Dec 2026, visco_vs_1D.jl with SPH25_CUTS): the moment-tensor right-hand sides
# and surfaceU25D read EE / Ns as for one solid; give them the source layer's block (test side = trial side with
# weld = :bm, transposed) or the top layer's block. Ns there counts NODES (3Ns unknowns).
function layerView25D(sys, r)
    NsN = sys.Ns ÷ 3; 3NsN == sys.Ns || error("layered Ns not a multiple of 3")
    blk = sys.EE[(r-1)*3sys.Np+1:r*3sys.Np, :]
    return (; EE = blk, Ns = NsN, Nf = sys.Nf, Np = sys.Np, sC = sys.sC, zC = sys.zC, shape = sys.shape, dx = sys.dx,
            m = sys.m, ρ0 = sys.ρ0, v0 = sys.v0)
end
sourceView25D(sys, rs) = layerView25D(sys, sys.layerOfRadius(rs))
topView25D(sys) = layerView25D(sys, sys.NR)
