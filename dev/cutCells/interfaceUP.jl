# dev/cutCells/interfaceUP.jl -- OPT5 cut-cell FLUID–SOLID coupling in u–P (Nobu's choice B + C, 20 Dec 2026).
# Fluid inclusion(s) (pressure p, ∂t²p − c²Δp = 0, 2DacousticTime) in an elastic solid (u, 2DsismoTimeIsoHeteroSingleForce),
# box with a pinned rim. Nothing is interpolated across Γ: each side has its own recipe, materials and cut rows
# (src cutCellRows, side − = fluid, + = solid), and its own boundary-condition ghosts (diskEigen.jl): solid ghosts
# constrained by σ·n = 0, fluid ghosts by ∂p/∂n = 0, both with the exact normal; the test side is reduced with the
# same ghost map (Eᵀ R E). The interface conditions σ·n = −p n and ∂p/∂n = −ρ_f ü·n enter as the line integrals
# of the weak forms on Γ:
#   solid rows  + c_E Δt² ∮ w_I p n_s ds           (time weights of the stiffness: a, b, a)
#   fluid rows  + c_P c_f² ρ_f ∮ q_I (Δ²u)·n_f ds   (second difference in time, as ü Δt²)
# with p and u on Γ from Gaussian-weighted LS polynomials (degree q) of each side's own nodes.
# Checks: eigenvalues of the one-step matrix, exact LU march.
#   ENV UP_R (radius, cells, 4), UP_INCL ("x,z,R;x,z,R" several inclusions, overrides UP_R), UP_CF (fluid
#       speed / vs, 0.866 = water-like 1.5 vs 1.73 km/s... ), UP_RHOF (ρ_f/ρ_s, 0.37), UP_Q (2), UP_MARCH (Δx/vs),
#       UP_COUPLE (1; 0 = uncoupled: free cavity and rigid-walled fluid)
#   julia --project=. -t 8 dev/cutCells/interfaceUP.jl
if !@isdefined(flexopt_root)
    flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
    import Pkg; Pkg.activate(flexopt_root; io=devnull)
end
include(joinpath(@__DIR__, "env.jl"))
using LinearAlgebra, SparseArrays, Printf

vp, vs, rhoS = sqrt(3.0), 1.0, 1.0
lam, mu = rhoS * (vp^2 - 2vs^2), rhoS * vs^2
cf = parse(Float64, get(ENV, "UP_CF", "0.866")); rhoF = parse(Float64, get(ENV, "UP_RHOF", "0.37"))
q = parse(Int, get(ENV, "UP_Q", "2")); gSig, gRad = 2.0, 3.5
couple = get(ENV, "UP_COUPLE", "1") == "1"
incl = if haskey(ENV, "UP_INCL")
    [Tuple(parse.(Float64, split(t, ","))) for t in split(ENV["UP_INCL"], ";")]      # x,z,R[,c_f,ρ_f]
else
    [(0.37, 0.23, parse(Float64, get(ENV, "UP_R", "4")))]
end
inclCf(c) = length(c) >= 5 ? c[4] : cf; inclRho(c) = length(c) >= 5 ? c[5] : rhoF
cfl = 0.3; dt = cfl / (sqrt(2) * max(vp, cf, maximum(inclCf.(incl))))

base = Dict{String,Any}(
    "Δ" => (1.0, 1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1,
    "pointsInSpace" => 5, "pointsInTime" => 3, "supplementaryOrder" => 2,
    "variationalForm" => :weak, "taylor_inverse_mode" => :weak_operator_optimized,
    "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=2.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=2.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1))
ENV["FLEXOPT_CPU_RECIPE"] = "1"
optE = merge(base, Dict{String,Any}("famousEquationType" => "2DsismoTimeIsoHeteroSingleForce"))
optP = merge(base, Dict{String,Any}("famousEquationType" => "2DacousticTime"))
recE = cachedRecipe(optE, "elastic2D_OPT5"); recP = cachedRecipe(optP, "acoustic2D_OPT5")
schE = flexOPT.CutCellScheme(optE); schP = flexOPT.CutCellScheme(optP)

extent = maximum(abs(c[1]) + c[3] for c in incl) + 9
Rd = parse(Float64, get(ENV, "UP_DISK", "0"))       # > 0: the solid is a free disk of radius Rd (centre 0, 0) instead of a pinned box
half = Rd > 0 ? ceil(Int, Rd) + 6 : ceil(Int, maximum(max(abs(c[1]), abs(c[2])) + c[3] for c in incl)) + 9
xs = collect(Float64, -half:half); n = length(xs); shape = (n, n); Np = n * n
CI = CartesianIndices(shape); LI = LinearIndices(shape)
xy(I) = (xs[I[1]], xs[I[2]])
"signed distance to the nearest inclusion boundary (< 0 inside = fluid), its centre and radius"
function nearestIncl(p)
    best = (Inf, incl[1])
    for c in incl
        d = hypot(p[1] - c[1], p[2] - c[2]) - c[3]
        abs(d) < abs(best[1]) && (best = (d, c))
    end
    # inside one inclusion wins
    for c in incl
        d = hypot(p[1] - c[1], p[2] - c[2]) - c[3]
        d <= 0 && return (d, c)
    end
    return best
end
φf(r) = minimum(hypot(r[1] - c[1], r[2] - c[2]) - c[3] for c in incl)
fluid = BitArray([φf(xy(I)) <= 0 for I in CI])
rockShape = get(ENV, "UP_SHAPE", "disk")
φrock(r) = (θ = atan(r[2], r[1]); hypot(r[1], r[2]) - Rd * (rockShape == "rock" ? 1 + 0.07cos(3θ + 0.4) + 0.05sin(5θ) + 0.03cos(7θ + 1.3) : 1.0))
∇φrock(r) = (h = 1e-5; ((φrock((r[1] + h, r[2])) - φrock((r[1] - h, r[2]))) / 2h, (φrock((r[1], r[2] + h)) - φrock((r[1], r[2] - h))) / 2h))
function rockFoot(x)
    p = x
    for _ in 1:8
        g = ∇φrock(p); g2 = g[1]^2 + g[2]^2; v = φrock(p)
        p = (p[1] - v * g[1] / g2, p[2] - v * g[2] / g2)
    end
    g = ∇φrock(p); gn = hypot(g...)
    return p, (g[1] / gn, g[2] / gn), φrock(x)
end
rim = Rd > 0 ? BitArray([φrock(xy(I)) > 0 for I in CI]) :      # void outside the rock (free surface)
    BitArray([I[1] <= 3 || I[1] > n - 3 || I[2] <= 3 || I[2] > n - 3 for I in CI])
φs(r) = Rd > 0 ? max(φrock(r), -φf(r)) : -φf(r)    # solid ≤ 0
tmE = recE["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
tmP = recP["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
function volumeOf(rec, tmx, models, label)
    family = (models = models, modelPoints = getModelPoints(models[1], 5, tmx), Δ = (1.0, 1.0, 1.0), modelName = label)
    prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec" => rec, "modelFam" => family,
        "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing, "boundaryConditions" => nothing,
        "representation" => "matrixfree"))["numOperators"]; free_surface_spacing = (1.0, 1.0))
end
mE = [fill(rhoS, shape), fill(lam * dt^2, shape), fill(mu * dt^2, shape)]
cfNode = [inclCf(nearestIncl(xy(I))[2]) for I in CI]; rhoNode = [inclRho(nearestIncl(xy(I))[2]) for I in CI]
mP = [cfNode .* dt]
volE = volumeOf(recE, tmE, mE, "upE"); volP = volumeOf(recP, tmP, mP, "upP")
# mass-only systems → the normalisation c of the rows and the time weights (a, b, a) of the stiffness
volE0 = volumeOf(recE, tmE, [fill(rhoS, shape), zeros(shape), zeros(shape)], "upE0")
volP0 = volumeOf(recP, tmP, [zeros(shape)], "upP0")
Ic = LI[CartesianIndex(half + 1, half + 1)]       # a node far from Γ? only used for normalisation below
function normalisation(vol, vol0, NF, interior)
    r = (interior - 1) * NF + 1                   # residual row of field 1 at the interior node
    N = NF * Np
    A0 = vol0.A_unknown; L0 = vol0.L_known
    c = sum(A0[r, :])                              # Σ_j M_rj (= c ∫w ρ, ρ = 1, ∫w = 1)
    a = vol.A_unknown[r, :] - A0[r, :]; b = vol.L_known[r, N+1:2N] - L0[r, N+1:2N]
    # stiffness weights: a K, b K → fractions; K applied to the field x² (non-zero Laplacian)
    f = zeros(N); for I in CI; f[LI[I]] = xs[I[1]]^2; end
    ka, kb = dot(a, f), dot(b, f)
    return c, ka / (2ka + kb), kb / (2ka + kb)
end
farNode = LI[CartesianIndex(5, 5)]
cE, aE, bE = normalisation(volE, volE0, 2, farNode); cP, aP, bP = normalisation(volP, volP0, 1, farNode)
@printf("row normalisation: elastic c = %.4f (stiffness weights %.4f, %.4f), acoustic c = %.4f (%.4f, %.4f)\n", cE, aE, bE, cP, aP, bP)

ls = flexOPT.levelSetFromFunction(φf, (xs, xs))
geom = flexOPT.CutCellGeometry(ls; maxDegree = schE.maxDegree)
geomS = flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(φs, (xs, xs)); maxDegree = schE.maxDegree)
near = [I for I in CI if (abs(φf(xy(I))) < 2.5 || abs(φs(xy(I))) < 2.5) && (Rd > 0 || !rim[I])]
rowsE = flexOPT.cutCellRows(schE, geomS, near, mE, volE; side = :minus)
rowsP = flexOPT.cutCellRows(schP, geom, near, mP, volP; side = :minus)
sysE = flexOPT.installRows(volE, rowsE); sysP = flexOPT.installRows(volP, rowsP)
function supportHas(I, wantFluid)
    for o in CartesianIndices((-1:0, -1:0))
        g = wantFluid ? geom : geomS
        c = I + o; checkbounds(Bool, g.state, c) || continue
        st = g.state[c]; (st == 2 || st == 1) && return true
    end
    false
end

# ---- LS polynomial helpers (degree q, centred at xb)
expo = [(a, d - a) for d in 0:q for a in d:-1:0]; nb = length(expo)
mono(p, xb) = [(p[1] - xb[1])^e[1] * (p[2] - xb[2])^e[2] for e in expo]
dmx(p, xb) = [e[1] == 0 ? 0.0 : e[1] * (p[1] - xb[1])^(e[1] - 1) * (p[2] - xb[2])^e[2] for e in expo]
dmz(p, xb) = [e[2] == 0 ? 0.0 : e[2] * (p[1] - xb[1])^e[1] * (p[2] - xb[2])^(e[2] - 1) for e in expo]
gw(J, xb) = exp(-(hypot(xy(J)[1] - xb[1], xy(J)[2] - xb[2]) / gSig)^2)
function footOf(p)
    d = nearestIncl(p); c = d[2]; rr = hypot(p[1] - c[1], p[2] - c[2])
    nn = ((p[1] - c[1]) / rr, (p[2] - c[2]) / rr)
    return (c[1] + c[3] * nn[1], c[2] + c[3] * nn[2]), nn, d[1]
end

# unknowns: u on solid non-rim nodes (2 comps), p on fluid nodes
solidIdx = [LI[I] for I in CI if !fluid[I] && !rim[I]]; Ns = length(solidIdx)
fluidIdx = [LI[I] for I in CI if fluid[I]]; Nf = length(fluidIdx)
redS = zeros(Int, Np); redS[solidIdx] .= 1:Ns; redF = zeros(Int, Np); redF[fluidIdx] .= 1:Nf
colE(f, lp) = lp + (f - 1) * Np

"Ghost/extension maps: E_E (2Np × 2Ns) and E_P (Np × Nf)."
function ghostMaps()
    Ei, Ej, Ev = Int[], Int[], Float64[]
    for (k, lp) in enumerate(solidIdx), f in 1:2; push!(Ei, colE(f, lp)); push!(Ej, k + (f - 1) * Ns); push!(Ev, 1.0); end
    Pi, Pj, Pv = Int[], Int[], Float64[]
    for (k, lp) in enumerate(fluidIdx); push!(Pi, lp); push!(Pj, k); push!(Pv, 1.0); end
    for I in CI
        xI = xy(I)
        xbI, nnI, dI = footOf(xI)                         # nearest inclusion
        doSolid = false
        if rim[I]
            Rd > 0 || continue
            if φrock(xI) <= 3.0
                xb, nn, d = rockFoot(xI); doSolid = true      # free surface of the rock / disk
            end
        elseif fluid[I]
            xb, nn, d = xbI, nnI, dI; doSolid = abs(d) <= 3.0
        end
        if doSolid             # solid ghost: σ·n = 0
            pts = [J for J in CI if !fluid[J] && !rim[J] && hypot(xy(J)[1] - xb[1], xy(J)[2] - xb[2]) <= gRad]
            if length(pts) < 3 || any(isnan, xb)
                println("  warning: solid ghost at $(Tuple(I)) (x = $xI, foot $xb) has $(length(pts)) solid nodes; skipped")
                @goto fluidGhost
            end
            V = reduce(vcat, [mono(xy(J), xb)' for J in pts]); w = [gw(J, xb) for J in pts]
            Vb = [V zeros(size(V)); zeros(size(V)) V]; Wb = Diagonal(sqrt.(vcat(w, w)))
            gx, gz = dmx(xb, xb), dmz(xb, xb)
            C = [vcat((lam + 2mu) * nn[1] .* gx .+ mu * nn[2] .* gz, lam * nn[1] .* gz .+ mu * nn[2] .* gx)';
                 vcat(mu * nn[1] .* gz .+ lam * nn[2] .* gx, mu * nn[1] .* gx .+ (lam + 2mu) * nn[2] .* gz)']
            Z = nullspace(C); S = Z * pinv(Wb * Vb * Z) * Wb
            npS = length(pts)
            for f in 1:2
                e = f == 1 ? vcat(mono(xI, xb), zeros(nb)) : vcat(zeros(nb), mono(xI, xb))
                row = e' * S
                for k in eachindex(row)
                    J = pts[mod1(k, npS)]; fs = (k - 1) ÷ npS + 1
                    abs(row[k]) > 1e-14 && (push!(Ei, colE(f, LI[I])); push!(Ej, redS[LI[J]] + (fs - 1) * Ns); push!(Ev, row[k]))
                end
            end
        end
        @label fluidGhost
    end
    return sparse(Ei, Ej, Ev, 2Np, 2Ns), sparse(Pi, Pj, Pv, Np, Nf)
end
EE, _ = ghostMaps()
# ---- per-inclusion fluid fields: each inclusion m has its own χ_m, ghosts ∂χ_m/∂n = 0 on every node outside m
# (solid, void or another inclusion's fluid) within 3 cells of Γ_m; rows masked by the support of m's own fluid.
inclIdx = [findfirst(c -> hypot(xy(I)[1] - c[1], xy(I)[2] - c[2]) <= c[3], incl) for I in CI]
geomM = [flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(r -> hypot(r[1] - c[1], r[2] - c[2]) - c[3], (xs, xs));
    maxDegree = schE.maxDegree) for c in incl]
function supportHasM(I, m)
    g = geomM[m]
    for o in CartesianIndices((-1:0, -1:0))
        c = I + o; checkbounds(Bool, g.state, c) || continue
        st = g.state[c]; (st == 2 || st == 1) && return true
    end
    false
end
function fluidMap(m)
    c = incl[m]
    Pi, Pj, Pv = Int[], Int[], Float64[]
    for I in CI
        if inclIdx[I] == m
            push!(Pi, LI[I]); push!(Pj, redF[LI[I]]); push!(Pv, 1.0); continue
        end
        xI = xy(I); rr = hypot(xI[1] - c[1], xI[2] - c[2]); dI = rr - c[3]
        dI <= 3.0 || continue
        nn = ((xI[1] - c[1]) / rr, (xI[2] - c[2]) / rr); xb = (c[1] + c[3] * nn[1], c[2] + c[3] * nn[2])
        pts = [J for J in CI if inclIdx[J] == m && hypot(xy(J)[1] - xb[1], xy(J)[2] - xb[2]) <= gRad]
        length(pts) < 2 && continue
        V = reduce(vcat, [mono(xy(J), xb)' for J in pts]); Wb = Diagonal(sqrt.([gw(J, xb) for J in pts]))
        C = (nn[1] .* dmx(xb, xb) .+ nn[2] .* dmz(xb, xb))'
        Z = nullspace(C); S = Z * pinv(Wb * V * Z) * Wb
        row = mono(xI, xb)' * S
        for k in eachindex(row)
            abs(row[k]) > 1e-14 && (push!(Pi, LI[I]); push!(Pj, redF[LI[pts[k]]]); push!(Pv, row[k]))
        end
    end
    return sparse(Pi, Pj, Pv, Np, Nf)
end
EPm = [fluidMap(m) for m in eachindex(incl)]
mkPm = [Diagonal([supportHasM(CI[lp], m) ? 1.0 : 0.0 for lp in 1:Np]) for m in eachindex(incl)]
EP = sum(EPm)        # only for diagnostics
keepE = Float64[]; keepP = Float64[]
resToColE = sparse([colE(f, lp) for lp in 1:Np for f in 1:2], [(lp - 1) * 2 + f for lp in 1:Np for f in 1:2], ones(2Np), 2Np, 2Np)
mkE = Diagonal([supportHas(CI[lp], false) && (Rd > 0 || !rim[CI[lp]]) ? 1.0 : 0.0 for f in 1:2 for lp in 1:Np])     # col ordering
mkP = Diagonal([supportHas(CI[lp], true) ? 1.0 : 0.0 for lp in 1:Np])
redE(M) = EE' * mkE * (resToColE * M)          # rows: test side reduced with the same map
redP(M) = sum(EPm[m]' * mkPm[m] * M * EPm[m] for m in eachindex(incl))
AEE = redE(sysE.A_unknown) * EE
LE1 = redE(sysE.L_known[:, 1:2Np]) * EE; LE2 = redE(sysE.L_known[:, 2Np+1:4Np]) * EE
APP = redP(sysP.A_unknown)
LP1 = redP(sysP.L_known[:, 1:Np]); LP2 = redP(sysP.L_known[:, Np+1:2Np])

# ---- line integrals on Γ
CEp = spzeros(2Np, Nf)       # solid rows (col ordering, before reduction) × fluid unknowns: ∮ w_I p n_s
CPu = spzeros(Np, 2Ns)       # fluid rows × solid unknowns: ∮ q_I u·n_f
if couple
    hat(t) = max(0.0, 1 - abs(t))
    Nθ = 720
    Ci, Cj, Cv = Int[], Int[], Float64[]; Di, Dj, Dv = Int[], Int[], Float64[]
    for I in CI
        rim[I] && continue
        xI = xy(I)
        any(c -> abs(hypot(xI[1] - c[1], xI[2] - c[2]) - c[3]) < 1.5, incl) || continue
        xb, nn0, _ = footOf(xI)
        ptsF = [J for J in CI if fluid[J] && hypot(xy(J)[1] - xb[1], xy(J)[2] - xb[2]) <= gRad]
        ptsS = [J for J in CI if !fluid[J] && !rim[J] && hypot(xy(J)[1] - xb[1], xy(J)[2] - xb[2]) <= gRad]
        VF = reduce(vcat, [mono(xy(J), xb)' for J in ptsF]); SF = pinv(Diagonal(sqrt.([gw(J, xb) for J in ptsF])) * VF) * Diagonal(sqrt.([gw(J, xb) for J in ptsF]))
        VS = reduce(vcat, [mono(xy(J), xb)' for J in ptsS]); SS = pinv(Diagonal(sqrt.([gw(J, xb) for J in ptsS])) * VS) * Diagonal(sqrt.([gw(J, xb) for J in ptsS]))
        intP = zeros(2, length(ptsF)); intU = zeros(length(ptsS), 2)      # ∮ w p n_s (2 comps); ∮ q u·n_f
        for c in incl
            ds = 2π * c[3] / Nθ
            for k in 0:Nθ-1
                θ = 2π * (k + 0.5) / Nθ
                p = (c[1] + c[3] * cos(θ), c[2] + c[3] * sin(θ)); ns = (-cos(θ), -sin(θ))   # outward of the solid = into the fluid
                wI = hat(p[1] - xI[1]) * hat(p[2] - xI[2]); wI == 0 && continue
                m = mono(p, xb)
                pr = (m' * SF)                     # p(p) from fluid values
                intP[1, :] .+= wI * ns[1] * ds .* vec(pr); intP[2, :] .+= wI * ns[2] * ds .* vec(pr)
                ur = (m' * SS)                     # each component of u from solid values
                intU[:, 1] .+= wI * (-ns[1]) * ds .* vec(ur); intU[:, 2] .+= wI * (-ns[2]) * ds .* vec(ur)   # n_f = −n_s
            end
        end
        if !fluid[I] || supportHas(I, false)
            for f in 1:2, (k, J) in enumerate(ptsF)
                v = cE * dt^2 * intP[f, k]
                abs(v) > 1e-15 && (push!(Ci, colE(f, LI[I])); push!(Cj, redF[LI[J]]); push!(Cv, v))
            end
        end
        if fluid[I] || supportHas(I, true)
            for f in 1:2, (k, J) in enumerate(ptsS)
                v = cP * cf^2 * rhoF * intU[k, f]
                abs(v) > 1e-15 && (push!(Di, LI[I]); push!(Dj, redS[LI[J]] + (f - 1) * Ns); push!(Dv, v))
            end
        end
    end
    CEp = sparse(Ci, Cj, Cv, 2Np, Nf); CPu = sparse(Di, Dj, Dv, Np, 2Ns)
end
if get(ENV, "UP_PAIR", "1") == "1"
    # transpose pair: Hn_c[I, J] = ∮ hat_I hat_J n_s,c ds over Γ (all nodes, bilinear hats of Δx = 1), fields on Γ from
    # the ghost-extended node values: solid rows c_E Δt² Hn (E_P p), fluid rows c_P c_f² ρ_f (−Hn)ᵀ (E_E u)
    hatf(t) = max(0.0, 1 - abs(t))
    Nθ = 1440
    CEr = spzeros(2Ns, Nf); CPr = spzeros(Nf, 2Ns)
    for (m, c) in enumerate(incl)
        Hi, Hj, Hx, Hz = Int[], Int[], Float64[], Float64[]
        ds = 2π * c[3] / Nθ
        for k in 0:Nθ-1
            θ = 2π * (k + 0.5) / Nθ
            pt = (c[1] + c[3] * cos(θ), c[2] + c[3] * sin(θ)); ns = (-cos(θ), -sin(θ))
            i0 = searchsortedlast(xs, pt[1]); k0 = searchsortedlast(xs, pt[2])
            nodesH = [(CartesianIndex(i0 + a, k0 + b), hatf(pt[1] - xs[i0 + a]) * hatf(pt[2] - xs[k0 + b])) for a in 0:1 for b in 0:1]
            for (Ia, wa) in nodesH, (Ib, wb) in nodesH
                push!(Hi, LI[Ia]); push!(Hj, LI[Ib]); push!(Hx, wa * wb * ns[1] * ds); push!(Hz, wa * wb * ns[2] * ds)
            end
        end
        HnX = sparse(Hi, Hj, Hx, Np, Np); HnZ = sparse(Hi, Hj, Hz, Np, Np)
        Hn = [HnX; HnZ]                                       # (2Np, Np): rows (component c, node I) in col ordering
        global CEr += cE * dt^2 .* (EE' * (Hn * EPm[m]))             # solid test (reduced) × fluid unknowns of m: ∮ w_I p n_s
        global CPr += cP * cf^2 * rhoF .* (EPm[m]' * (-Hn' * EE))    # ∮ q u·n_f, n_f = −n_s
    end
else
CEr = EE' * mkE * CEp; CPr = parse(Float64, get(ENV, "UP_SIGN", "1")) .* (EP' * mkP * CPu)
end
# ---- coupled 3-level system, unknowns [u_s; p_f] (UP_VAR=p) or [u_s; χ_f] (UP_VAR=chi, displacement potential,
# u_f = ∇χ, p = −ρ_f χ̈: solid rows get −ρ_f ∮ w (Δ²χ) n_s (mass-like), fluid rows get −c_f² ∮ q u·n_f with the
# stiffness weights: the coupling is the transpose pair of the symmetric χ formulation)
upVar = get(ENV, "UP_VAR", "chi")
if upVar == "p"
    Atot = [AEE (aE .* CEr); CPr APP]
    L1t = [LE1 (aE .* CEr); CPr LP1]
    L2t = [LE2 (bE .* CEr); (-2 .* CPr) LP2]
else
    ρcol = [rhoNode[CI[lp]] for lp in fluidIdx]; c2row = [cfNode[CI[lp]]^2 for lp in fluidIdx]
    CEχ = (-1 / dt^2) .* CEr * Diagonal(ρcol)            # CEr carries c_E Δt² ∮ w (·) n_s  →  −ρ_f ∮ w Δ²χ n_s
    CPχ = Diagonal(-c2row ./ (cf^2 * rhoF)) * CPr        # CPr carries c_P c_f² ρ_f ∮ q u·n_f  →  −c_f² ∮ q u·n_f (× Δt²)
    CPχ = CPχ .* dt^2
    Atot = [AEE CEχ; (aP .* CPχ) APP]
    L1t = [LE1 CEχ; (aP .* CPχ) LP1]
    L2t = [LE2 (-2 .* CEχ); (bP .* CPχ) LP2]
end
let one = ones(size(APP, 2)), KP = APP + LP1 + LP2, MP = (APP + LP1) ./ 2
    @printf("fluid operator on χ = 1: |K 1|/|K| = %.2e, |1ᵀK|/|K| = %.2e; |E_P 1 − 1| on extended nodes = %.2e\n",
        norm(KP * one) / norm(KP, 1), norm(KP' * one) / norm(KP, 1), maximum(abs.(EP * one .- [x > 0 ? 1.0 : 0.0 for x in vec(sum(abs.(EP), dims = 2))])))
end
N = size(Atot, 1)
F = get(ENV, "UP_NOEIG", "0") == "1" ? lu(sparse(Atot)) : lu(Matrix(Atot))
noEig = get(ENV, "UP_NOEIG", "0") == "1"
if !noEig
G = [zeros(N, N) Matrix(I, N, N); -(F \ Matrix(L1t)) -(F \ Matrix(L2t))]
Eg = eigen(G); λall = Eg.values; mags = sort(abs.(λall), rev = true)
let o = sortperm(abs.(λall), rev = true)[1:6]
    for k in o
        v = Eg.vectors[N+1:2N, k]; eu = sum(abs2, v[1:2Ns]); ep = sum(abs2, v[2Ns+1:end])
        @printf("   λ = %.6f %+.6fi  |λ| = %.6f  share u %.2f p %.2f\n", real(λall[k]), imag(λall[k]), abs(λall[k]), eu / (eu + ep), ep / (eu + ep))
    end
end
@printf("fluid inclusions %s, c_f = %.3f, ρ_f = %.2f, q = %d, coupled %s: %d solid + %d fluid nodes; largest |λ| %s; growth %.3e vs/Δx (%d modes > 1)\n",
    string(incl), cf, rhoF, q, couple, Ns, Nf, join([@sprintf("%.6f", m) for m in mags[1:4]], " "), log(mags[1]) / dt, count(>(1 + 1e-9), mags))
end
Tm = parse(Float64, get(ENV, "UP_MARCH", "0"))
# χ is defined up to one constant per inclusion: after each step, shift the two stored levels of χ_m by the mean of
# the new one (differences, hence u and p = −ρ_f χ̈, unchanged); UP_PROJ = 0 switches it off.
projGroups = get(ENV, "UP_PROJ", "1") == "1" ?
    [2Ns .+ findall(j -> inclIdx[CI[fluidIdx[j]]] == m, 1:Nf) for m in eachindex(incl)] : Vector{Int}[]
function projectMean!(xc, xn)
    for g in projGroups
        isempty(g) && continue
        μ = sum(@view xn[g]) / length(g)
        xn[g] .-= μ; xc[g] .-= μ
    end
end
if Tm > 0
    function marchLU(F, L1, L2, x0, nst, dt, Ns, Nf)
        xm, xc = copy(x0), copy(x0)
        for k in 1:nst
            xn = -(F \ (L1 * xm .+ L2 * xc))
            projectMean!(xc, xn)
            if k % max(1, nst ÷ 10) == 0 || k == nst
                f = xc[2Ns+1:end]; fp = xm[2Ns+1:end]; fn = xn[2Ns+1:end]; mf = sum(f) / length(f)
                @printf("   t = %7.1f Δx/vs   max|u| = %.4e   mean χ = %.4e   max|χ−mean| = %.4e   max|Δ²χ|/Δt² = %.4e\n",
                    k * dt, maximum(abs, xc[1:2Ns]), mf, maximum(abs, f .- mf), maximum(abs, fn .- 2f .+ fp) / dt^2)
                flush(stdout)
            end
            xm, xc = xc, xn
        end
    end
    x0 = zeros(N)
    c1 = incl[1]
    for (k, lp) in enumerate(solidIdx)
        I = CI[lp]; x0[k] = exp(-((xs[I[1]] - c1[1])^2 + (xs[I[2]] - c1[2] - c1[3] - 3)^2) / 2)
    end
    marchLU(F, sparse(L1t), sparse(L2t), x0, ceil(Int, Tm / dt), dt, Ns, Nf)
end

# ---------------------------------------------------------------------------------------------
# UP_VIDEO = path.mp4: exact (LU) march with a vertical Ricker point force in the solid (UP_SRC = "x,z",
# UP_F0 in vs/Δx, default 0.12, i.e. λ_s ≈ 8 Δx), UP_VTIME (Δx/vs, 400); frames: solid |u̇| (grey), fluid
# p = −ρ_f χ̈ (red/blue, each fluid inclusion on its own symmetric scale, written on the frame), contours.
vpath = get(ENV, "UP_VIDEO", "")
if !isempty(vpath)
    using CairoMakie
    src = parse.(Float64, split(get(ENV, "UP_SRC", "0,0"), ","))
    f0 = parse(Float64, get(ENV, "UP_F0", "0.12")); Tv = parse(Float64, get(ENV, "UP_VTIME", "400"))
    t0 = 1.2 / f0
    ricker(t) = (a = (π * f0 * (t - t0))^2; (1 - 2a) * exp(-a))
    g = zeros(Ns)
    for (k, lp) in enumerate(solidIdx)
        I = CI[lp]; g[k] = exp(-((xs[I[1]] - src[1])^2 + (xs[I[2]] - src[2])^2) / (2 * 0.8^2))
    end
    g ./= sum(g)
    nst = ceil(Int, Tv / dt); every = max(1, nst ÷ 450)
    L1s, L2s = sparse(L1t), sparse(L2t)
    function marchVideo(F, L1s, L2s, g, N, Ns, nst, every, dt, Tv)
        xm = zeros(N); xc = zeros(N)
        frames = Tuple{Float64,Matrix{Float64},Matrix{Float64}}[]
        vel = zeros(shape); pf = zeros(shape)
        tw = time()
        for k in 1:nst
            b = zeros(N); b[Ns+1:2Ns] .= dt^2 * ricker(k * dt) .* g        # vertical force on the u_z rows
            xn = F \ (b .- L1s * xm .- L2s * xc)
            projectMean!(xc, xn)
            if k % every == 0
                du = xn[1:2Ns] .- xm[1:2Ns]
                fill!(vel, NaN); fill!(pf, NaN)
                for (j, lp) in enumerate(solidIdx); vel[lp] = hypot(du[j], du[Ns+j]) / (2dt); end
                for (j, lp) in enumerate(fluidIdx); pf[lp] = -rhoNode[CI[lp]] * (xn[2Ns+j] - 2xc[2Ns+j] + xm[2Ns+j]) / dt^2; end
                push!(frames, (k * dt, copy(vel), copy(pf)))
            end
            xm, xc = xc, xn
            if k % max(1, nst ÷ 10) == 0
                @printf("   video march t = %.0f / %.0f Δx/vs, max|u| = %.3e (%.0f s)\n", k * dt, Tv, maximum(abs, xc[1:2Ns]), time() - tw); flush(stdout)
            end
        end
        return frames
    end
    frames = marchVideo(F, L1s, L2s, g, N, Ns, nst, every, dt, Tv)
    # scales: solid from the 99.5 % quantile of all frames; each inclusion its own symmetric scale
    allv = sort(filter(isfinite, vcat([vec(f[2]) for f in frames]...)))
    vmaxS = allv[ceil(Int, 0.995 * length(allv))]
    inclOf = [fluid[I] ? findfirst(c -> hypot(xy(I)[1] - c[1], xy(I)[2] - c[2]) <= c[3], incl) : 0 for I in CI]
    pscale = [begin
        vals = [abs(f[3][lp]) for f in frames for lp in fluidIdx if inclOf[lp] == m && isfinite(f[3][lp])]
        isempty(vals) ? 1.0 : sort(vals)[ceil(Int, 0.995 * length(vals))]
    end for m in eachindex(incl)]
    fig = Figure(size = (900, 900), backgroundcolor = :white)
    ax = Axis(fig[1, 1]; aspect = DataAspect(), xlabel = "x (Δx)", ylabel = "z (Δx)",
        title = "OPT5 cut cells: rock with water and air inclusions (u in the rock, χ in the fluids)")
    hidespines!(ax)
    obsV = Observable(frames[1][2] ./ vmaxS)
    obsP = Observable(zeros(shape))
    heatmap!(ax, xs, xs, obsV; colormap = Reverse(:grays), colorrange = (0, 1), nan_color = :transparent, interpolate = true)
    heatmap!(ax, xs, xs, obsP; colormap = :balance, colorrange = (-1, 1), nan_color = :transparent, interpolate = true)
    θs = range(0, 2π; length = 400)
    for c in incl
        lines!(ax, c[1] .+ c[3] .* cos.(θs), c[2] .+ c[3] .* sin.(θs); color = (:dodgerblue, 0.9), linewidth = 1.5)
        text!(ax, c[1] + c[3] * 0.75, c[2] + c[3] * 0.75; text = (length(c) >= 5 && c[5] < 0.01 ? "air" : "water"), align = (:left, :bottom), fontsize = 12, color = :dodgerblue4)
    end
    if Rd > 0
        rr = [Rd * (rockShape == "rock" ? 1 + 0.07cos(3θ + 0.4) + 0.05sin(5θ) + 0.03cos(7θ + 1.3) : 1.0) for θ in θs]
        lines!(ax, rr .* cos.(θs), rr .* sin.(θs); color = :black, linewidth = 2)
    end
    scatter!(ax, [src[1]], [src[2]]; marker = :star5, color = :orange, markersize = 18)
    tlabel = Observable("")
    text!(ax, xs[1] + 1, xs[end] - 1; text = tlabel, align = (:left, :top), fontsize = 16)
    Label(fig[2, 1], "grey: |u̇| in the rock (clipped at the 99.5 % value); red/blue: pressure p = −ρ_f χ̈ in each inclusion, each on its own\n" *
        "symmetric scale (air pressure is ~1e-4 of water pressure); star: vertical Ricker point force; curved free surface and interfaces cut, exact march"; fontsize = 12, tellwidth = false)
    function showFrame(fi)
        t, v, pp = frames[fi]
        obsV[] = v ./ vmaxS
        P = fill(NaN, shape)
        for lp in fluidIdx; m = inclOf[lp]; (m === nothing || m == 0) && continue; P[lp] = pp[lp] / pscale[m]; end
        obsP[] = P
        tlabel[] = @sprintf("t = %.0f Δx/vs", t)
    end
    for frac in (0.15, 0.35, 0.7)
        showFrame(max(1, round(Int, frac * length(frames)))); save(replace(vpath, ".mp4" => "_$(round(Int, 100frac)).png"), fig)
    end
    record(fig, vpath, eachindex(frames); framerate = 25) do fi
        t, v, pp = frames[fi]
        obsV[] = v ./ vmaxS
        P = fill(NaN, shape)
        for lp in fluidIdx; m = inclOf[lp]; m === nothing && continue; m == 0 && continue; P[lp] = pp[lp] / pscale[m]; end
        obsP[] = P
        tlabel[] = @sprintf("t = %.0f Δx/vs", t)
    end
    println("video written: $vpath ($(length(frames)) frames)")
end
