# dev/cutCells/boundaryMoments/inclusion2D.jl -- circular FLUID inclusion (pressure p) in an elastic solid
# (displacement u, P-SV plane strain), frequency domain, OPT5, against the exact scattering of a plane P wave
# (Bessel/Hankel series). Each side has its own field, its own cut rows (src cutCellRows, side −) and a plain LS
# continuation across Γ (degree q, no constraint); test side transposed. Coupling by the natural terms only,
# built with the recipe's value pieces and the boundary moments of Γ_h (boundaryMoments.jl):
#     solid rows (component c):  r_s(u)_c − ∮ W p n_f,c          (σ·n_s = −p n_s, n_s = −n_f)
#     fluid rows:                r_f(p)  − ω² ∮ W u·n_f          ((1/ρ_f) ∂p/∂n_f = ω² u·n_f)
# The exact total field is imposed on a rim of `pin` nodes at the box edge (no absorbing boundary needed).
#   ENV INC_CASE (water | air | soft), INC_PPW ("8,12,16,24": points per FLUID wavelength), INC_KA (k_f a, 6),
#       INC_Q (ghost degree, 3), INC_RAD (fit radius, 4.5), INC_SIG (2.5), INC_BAND (5), INC_BOX (box / a, 5)
if !@isdefined(flexopt_root)
    flexopt_root = normpath(joinpath(@__DIR__, "..", "..", ".."))
    import Pkg; Pkg.activate(flexopt_root; io = devnull)
end
include(joinpath(flexopt_root, "dev", "cutCells", "env.jl"))
include(joinpath(@__DIR__, "boundaryMoments.jl"))
using LinearAlgebra, SparseArrays, Printf, StaticArrays
const SF = Base.require(Base.PkgId(Base.UUID("276daf66-3868-5448-9aa4-cd146d93841b"), "SpecialFunctions"))
# integer-order Bessel / Hankel through |n| (Z_{−n} = (−1)^n Z_n): Amos overflows on negative orders of complex args
bj(n, z) = (m = abs(n); v = SF.besselj(m, z); n < 0 && isodd(m) ? -v : v)
bh(n, z) = (m = abs(n); v = SF.hankelh1(m, z); n < 0 && isodd(m) ? -v : v)

function freqParams(name)
    Dict{String,Any}("famousEquationType" => name, "Δ" => (1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1,
        "pointsInSpace" => 5, "pointsInTime" => 1, "supplementaryOrder" => 2, "variationalForm" => :weak,
        "taylor_inverse_mode" => :weak_operator_optimized,
        "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=2.0, offsetTime=1, YorderBspace=-1, YorderBtime=1),
        "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=2.0, offsetTime=1, YorderBspace=-1, YorderBtime=1))
end
PS, PF = freqParams("2DsismoFreqIsoHetero"), freqParams("2DacousticFreq")
recS = cachedRecipe(PS, "bm_2DsismoFreqIsoHetero_pts5"); schS = flexOPT.CutCellScheme(PS)
recF = cachedRecipe(PF, "bm_2DacousticFreq_pts5");       schF = flexOPT.CutCellScheme(PF)
bValF = boundaryScheme(PF, :value)

case = get(ENV, "INC_CASE", "water")
ρs, vs, vp = 1.0, 1.0, sqrt(3.0); μs = ρs * vs^2; λs = ρs * vp^2 - 2μs
ρf, cf = case == "water" ? (1000 / 2700, 1500 / 3460) : case == "air" ? (1.2 / 2700, 343 / 3460) : (0.6, 0.7)
κf = ρf * cf^2
qg = parse(Int, get(ENV, "INC_Q", "3")); fitR = parse(Float64, get(ENV, "INC_RAD", "4.5"))
fitS = parse(Float64, get(ENV, "INC_SIG", "2.5")); band = parse(Float64, get(ENV, "INC_BAND", "5"))
ka = parse(Float64, get(ENV, "INC_KA", "6")); boxF = parse(Float64, get(ENV, "INC_BOX", "5"))

volume(rec, models, label) = (fam = (models = models, modelPoints = size(models[1]), Δ = (1.0, 1.0), modelName = label);
    prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec" => rec, "modelFam" => fam,
        "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing, "representation" => "matrixfree"))["numOperators"]))
cutOp(rec, sch, geom, near, models, lab) = (v = volume(rec, models, lab);
    flexOPT.installRows(v, flexOPT.cutCellRows(sch, geom, near, models, v; side = :minus)))

# ---------------- exact solution: plane P wave e^{i k_p x} on a fluid cylinder of radius a (centre 0)
function exactCoefficients(ω, a; nmax = ceil(Int, abs(ω) * a / cf) + 20)
    kp, ks, kf = ω / vp, ω / vs, ω / cf
    Z(f, n, z) = f(n, z); dZ(f, n, z) = (f(n - 1, z) - f(n + 1, z)) / 2
    co = Dict{Int,NTuple{3,ComplexF64}}()
    for n in -nmax:nmax
        r = a; in_ = im * n
        # radial pieces (value, d/dr, d²/dr²) of k-Bessel functions
        rad(f, k) = (F = Z(f, n, k * r); F1 = k * dZ(f, n, k * r); F2 = -F1 / r - (k^2 - n^2 / r^2) * F; (F, F1, F2))
        ur(Fp, Gp) = Fp[2] + in_ / r * Gp[1]
        uθ(Fp, Gp) = in_ / r * Fp[1] - Gp[2]
        duθ(Fp, Gp) = in_ * (Fp[2] / r - Fp[1] / r^2) - Gp[3]
        σrr(Fp, Gp) = -λs * kp^2 * Fp[1] + 2μs * (Fp[3] + in_ * (Gp[2] / r - Gp[1] / r^2))
        σrθ(Fp, Gp) = μs * (in_ / r * ur(Fp, Gp) + duθ(Fp, Gp) - uθ(Fp, Gp) / r)
        z0 = (0.0im, 0.0im, 0.0im)
        local Pi, Ps, Ss, Jf
        try
            Pi = rad(bj, kp) .* cis(π * n / 2); Ps = rad(bh, kp); Ss = rad(bh, ks); Jf = rad(bj, kf)
        catch err
            err isa SF.AmosException || rethrow(); continue      # very high order: negligible mode (complex ω)
        end
        M = ComplexF64[ur(Ps, z0)   ur(z0, Ss)   -Jf[2] / (ρf * ω^2);
                       σrr(Ps, z0)  σrr(z0, Ss)  Jf[1];
                       σrθ(Ps, z0)  σrθ(z0, Ss)  0]
        rhs = -ComplexF64[ur(Pi, z0), σrr(Pi, z0), σrθ(Pi, z0)]
        c = M \ rhs; co[n] = (c[1], c[2], c[3])
    end
    return co
end
"total solid displacement (u_x, u_y) and fluid pressure at (x, y)"
function exactAt(co, ω, x, y)
    kp, ks, kf = ω / vp, ω / vs, ω / cf
    r = max(hypot(x, y), 1e-12); θ = atan(y, x)
    ux = uy = p = 0.0im
    for (n, (A, B, C)) in co
        in_ = im * n; e = cis(n * θ)
        abs(A) + abs(B) + abs(C) < 1e-300 && continue
        p += C * bj(n, kf * r) * e
        r < 2.0 && continue                     # deep in the fluid: no solid field needed (Hankel singular at 0)
        Fi = cis(π * n / 2) * bj(n, kp * r); Fi1 = cis(π * n / 2) * kp * (bj(n - 1, kp * r) - bj(n + 1, kp * r)) / 2
        Fs = A * bh(n, kp * r); Fs1 = A * kp * (bh(n - 1, kp * r) - bh(n + 1, kp * r)) / 2
        G = B * bh(n, ks * r); G1 = B * ks * (bh(n - 1, ks * r) - bh(n + 1, ks * r)) / 2
        F, F1 = Fi + Fs, Fi1 + Fs1
        urn = F1 + in_ / r * G; uθn = in_ / r * F - G1
        ux += (urn * cos(θ) - uθn * sin(θ)) * e; uy += (urn * sin(θ) + uθn * cos(θ)) * e
    end
    return ux, uy, p
end

# ---------------- plain LS continuation of a scalar field owned on `own` across the circle |x| = a
function extensionLS(axes, own, a; q = qg, radius = fitR, sigma = fitS, band = band)
    shape = size(own); Np = prod(shape); CI = CartesianIndices(shape); LI = LinearIndices(shape)
    idx = [LI[I] for I in CI if own[I]]; rank = zeros(Int, Np); rank[idx] .= 1:length(idx)
    x0 = (axes[1][1], axes[2][1]); xc(I) = (axes[1][I[1]] - x0[1] + 1, axes[2][I[2]] - x0[2] + 1)
    ex = flexOPT._ghostExponents(q)
    Ei, Ej, Ev = Int[], Int[], Float64[]
    for (k, l) in enumerate(idx); push!(Ei, l); push!(Ej, k); push!(Ev, 1.0); end
    for I in CI
        own[I] && continue
        p = (axes[1][I[1]], axes[2][I[2]]); r = hypot(p...); abs(r - a) <= band || continue
        fb = (a * p[1] / r, a * p[2] / r); xb = (fb[1] - x0[1] + 1, fb[2] - x0[2] + 1)
        pts = flexOPT._ghostFitNodes(own, xc, xb, radius)
        V = reduce(vcat, [flexOPT._gMono(xc(J), xb, ex)' for J in pts])
        w = sqrt.([exp(-(hypot(xc(J)[1] - xb[1], xc(J)[2] - xb[2]) / sigma)^2) for J in pts])
        rw = flexOPT._gMono(xc(I), xb, ex)' * pinv(Diagonal(w) * V) * Diagonal(w)
        for (j, J) in enumerate(pts); push!(Ei, LI[I]); push!(Ej, rank[LI[J]]); push!(Ev, rw[j]); end
    end
    return sparse(Ei, Ej, Ev, Np, length(idx)), idx
end

function inclusionRun(ppw)
    # INC_EPS = ε: complex frequency ω (1 + iε) in the discrete system AND the exact solution — damps the
    # eigenmodes of the closed box (the exact total field is imposed on its rim), which otherwise amplify the
    # discretisation error by orders of magnitude near a cavity resonance
    ε = parse(Float64, get(ENV, "INC_EPS", "0"))
    λf = ppw * 1.0; kf = 2π / λf; ω = kf * cf * (ε == 0 ? 1.0 : 1.0 + im * ε); a = ka / kf          # a in cells
    L = ceil(Int, boxF * a); axes = (collect(-L:1.0:L), collect(-L:1.0:L)); n1 = length(axes[1])
    shape = (n1, n1); Np = prod(shape); CI = CartesianIndices(shape); xy(I) = (axes[1][I[1]], axes[2][I[2]])
    φF(p) = hypot(p[1], p[2]) - a; φS(p) = a - hypot(p[1], p[2])
    zer = zeros(shape); one_ = ones(shape)
    t0 = time()
    geomS = flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(φS, axes); maxDegree = schS.maxDegree)
    geomF = flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(φF, axes); maxDegree = schF.maxDegree)
    near = [I for I in CI if abs(φF(xy(I))) < 2.5]
    KS = cutOp(recS, schS, geomS, near, Any[zer, fill(λs, shape), fill(μs, shape)], "incKS").A_unknown
    MS = cutOp(recS, schS, geomS, near, Any[fill(ρs, shape), zer, zer], "incMS").A_unknown
    KF = cutOp(recF, schF, geomF, near, Any[zer, fill(1 / ρf, shape)], "incKF").A_unknown
    MF = cutOp(recF, schF, geomF, near, Any[fill(1 / κf, shape), zer], "incMF").A_unknown
    mS = vec(flexOPT.supportRowMask(geomS; side = :minus)); mF = vec(flexOPT.supportRowMask(geomF; side = :minus))
    # boundary moments of Γ_h (normal out of the fluid) and the value rows ∮ W (·) n_f,c of the fluid recipe
    p = bValF.maxDegree
    BM = boundaryMoments2D(geomF, p); trim(B) = B[1:p+1, 1:p+1]
    look(k) = c -> (haskey(BM, c) ? trim(BM[c][k]) : zeros(p + 1, p + 1))
    nodesV = [I for I in CI if abs(φF(xy(I))) < 3.0]
    Vx = rowsToSparse(boundaryRows(bValF, look(2), nodesV, Any[one_, zer], volume(recF, Any[one_, zer], "incV")), Np)
    Vy = rowsToSparse(boundaryRows(bValF, look(3), nodesV, Any[one_, zer], volume(recF, Any[one_, zer], "incV")), Np)
    # extensions
    # aggregation (INC_AGG = δ, cells): a node of either side whose level set is within δ of Γ carries only a
    # sliver of its material: it is not an unknown, its value is the LS extension of the deeper nodes of its side
    # and (transposed test side) its row is added to theirs — the small-cut-cell aggregation of Badia et al.
    δagg = parse(Float64, get(ENV, "INC_AGG", "0"))
    ownS = [φS(xy(I)) <= -δagg for I in CI]; ownF = [φF(xy(I)) <= -δagg for I in CI]
    ES, iS = extensionLS(axes, ownS, a); EF, iF = extensionLS(axes, ownF, a)
    ES2 = blockdiag(ES, ES)
    DS = Diagonal(Float64.(vcat(mS, mS))); DF = Diagonal(Float64.(mF))
    # rows of a vector operator come in residual ordering (node − 1) NF + f: permute them to (f − 1) Np + node
    Pr = sparse([lp + (f - 1) * Np for lp in 1:Np for f in 1:2], [(lp - 1) * 2 + f for lp in 1:Np for f in 1:2], ones(2Np), 2Np, 2Np)
    AS = DS * (Pr * (KS .- ω^2 .* MS)) * ES2
    ASF = DS * (-[Vx; Vy]) * EF
    AFS = DF * (-ω^2 .* [Vx Vy]) * ES2
    AF = DF * (KF .- ω^2 .* MF) * EF
    Afull = [AS ASF; AFS AF]
    A = blockdiag(ES2, EF)' * Afull
    if get(ENV, "INC_STATIC", "0") == "1"
        # ω = 0 exact polynomial state: uniform pressure p0 = 1 in the fluid, isotropic compression in the solid
        c0 = -1.0 / (2(λs + μs)); nS, nF = length(iS), length(iF)
        zs = vcat([c0 * xy(CI[l])[1] for l in iS], [c0 * xy(CI[l])[2] for l in iS], ones(nF))
        AS0 = DS * (Pr * KS) * ES2; AF0 = DF * KF * EF            # ω = 0: no mass, no −ω² V u term
        Afull0 = [AS0 ASF; spzeros(Np, size(ES2, 2)) AF0]
        res = Afull0 * zs                     # rows of all nodes (solid 2Np, fluid Np), before the transposed test side
        dist(l) = abs(φF(xy(CI[l])))
        sc = maximum(abs, AS0) * maximum(abs, zs)
        for (lab, rr, ll) in (("solid x", res[1:Np], 1:Np), ("solid y", res[Np+1:2Np], 1:Np), ("fluid", res[2Np+1:end], 1:Np))
            nearR = [dist(l) < 3 for l in ll]; farR = [3 <= dist(l) && min(CI[l][1], CI[l][2], n1 + 1 - CI[l][1], n1 + 1 - CI[l][2]) > 6 for l in ll]
            @printf("  static: %-8s rows near Γ max %.2e, away %.2e (relative to |A||z|)\n", lab, maximum(abs, rr[nearR]) / sc, maximum(abs, rr[farR]) / sc)
        end
        # same without the coupling blocks (what the cut rows alone leave)
        r0 = [AS0 * zs[1:2nS]; AF0 * zs[2nS+1:end]]
        @printf("  static without coupling: solid near Γ %.2e, fluid near Γ %.2e\n", maximum(abs, r0[1:2Np]) / sc, maximum(abs, r0[2Np+1:end]) / sc)
        return 0.0, 0.0
    end
    # exact fields on the own nodes
    co = exactCoefficients(ω, a)
    nS, nF = length(iS), length(iF)
    ex = [exactAt(co, ω, xy(CI[l])...) for l in iS]; exf = [exactAt(co, ω, xy(CI[l])...)[3] for l in iF]
    zex = vcat(first.(ex), getindex.(ex, 2), exf)
    pin = parse(Int, get(ENV, "INC_PIN", "6"))
    rim(l) = (I = CI[l]; min(I[1], I[2], n1 + 1 - I[1], n1 + 1 - I[2]) <= pin)
    known = vcat([rim(l) for l in iS], [rim(l) for l in iS], falses(nF)); free = .!known
    Af = A[free, free]
    zr = findall(vec(sum(abs, Af; dims = 2)) .== 0); zc = findall(vec(sum(abs, Af; dims = 1)) .== 0)
    if !isempty(zr) || !isempty(zc)
        fr = findall(free); where(g) = (l = g <= 2nS ? iS[mod1(g, nS)] : iF[g - 2nS]; (g <= nS ? "ux" : g <= 2nS ? "uy" : "p", xy(CI[l]), round(φF(xy(CI[l])); digits = 2)))
        @printf("  %d empty rows, %d empty columns; first: rows %s, columns %s\n", length(zr), length(zc),
            string([where(fr[j]) for j in zr[1:min(end, 4)]]), string([where(fr[j]) for j in zc[1:min(end, 4)]]))
    end
    z = copy(zex); z[free] .= lu(Af) \ (-(A[free, known] * zex[known]))
    err = abs.(z .- zex)
    us = hcat(zex[1:nS], zex[nS+1:2nS]); umax = maximum(hypot.(abs.(us[:, 1]), abs.(us[:, 2])))
    eu = maximum(err[1:2nS][free[1:2nS]]) / umax; ep = maximum(err[2nS+1:end]) / maximum(abs, exf)
    # error near Γ only (within 3 cells)
    nearS = [abs(φF(xy(CI[l]))) < 3 for l in iS]
    eun = maximum(vcat(err[1:nS][nearS .& free[1:nS]], err[nS+1:2nS][nearS .& free[nS+1:2nS]])) / umax
    @printf("  ppw_f %3d  a = %5.2f cells, box %d², ω = %.3f: max err u %.3e (near Γ %.3e), p %.3e   (exact max|p| %.2f, max|u| %.2f)  [%d + %d unknowns, %.0f s]\n",
        ppw, a, n1, real(ω), eu, eun, ep, maximum(abs, exf), umax, 2nS, nF, time() - t0)
    flush(stdout)
    return eu, ep
end

@printf("aggregation δ = %s, ε = %s; ", get(ENV, "INC_AGG", "0"), get(ENV, "INC_EPS", "0")); @printf("fluid inclusion (%s): ρ_f/ρ_s = %.3g, c_f/v_s = %.3g, v_p/v_s = %.3g, k_f a = %.1f; ghost degree %d, radius %.1f, σ %.1f, band %.0f\n",
    case, ρf, cf, vp, ka, qg, fitR, fitS, band)
for kaV in parse.(Float64, split(get(ENV, "INC_KAS", string(ka)), ","))
    global ka = kaV
    haskey(ENV, "INC_KAS") && @printf(" k_f a = %.3f\n", ka)
    for ppw in parse.(Int, split(get(ENV, "INC_PPW", "8,12,16,24"), ","))
        inclusionRun(ppw)
    end
end
