# dev/cutCells/interfaceEigen.jl -- OPT5 cut-cell INTERFACES between two elastic solids (Nobu's choice B + C,
# 20 Dec 2026), the solid–solid half of the plan. A circular inclusion (side A, φ = r − Ri ≤ 0) in a matrix
# (side B) inside a box whose outer 3 rings are pinned. One displacement field on the whole grid; every row is
#     row(I) = R_A(I) E_A + R_B(I) E_B
# R_s(I): the weak-form row integrated over the part of side s in the support of I (src cutCellRows with side
# s's materials; the plain volume row when the support is entirely in s, zero when it holds none of s);
# E_s: the field seen by side s = the node values on side s, and on the other side within 3 cells of Γ the
# GHOST of side s: a degree-q polynomial fitted (Gaussian-weighted LS) on side-s nodes around the foot point
# x_b and constrained at x_b, with the exact normal, by continuity of u and of σ·n with the (unconstrained LS)
# polynomial of the other side. No material is interpolated across Γ.
# Checks: eigenvalues of the one-step matrix (|λ| ≤ 1?), skew of K, exact LU march.
#   ENV IF_R (inclusion radius, cells, 4), IF_MUFAC (μ_A/μ_B, 0.1), IF_RHOFAC (1), IF_Q (2), IF_SIG (2),
#       IF_RAD (3.5), IF_HALF (box half width, cells, Ri + 9), IF_MARCH (Δx/vs, 0), IF_NAIVE=1 (sharp
#       node-value materials in one volume operator instead, for comparison)
#   julia --project=. -t 8 dev/cutCells/interfaceEigen.jl
if !@isdefined(flexopt_root)
    flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
    import Pkg; Pkg.activate(flexopt_root; io=devnull)
end
include(joinpath(@__DIR__, "env.jl"))
using LinearAlgebra, SparseArrays, Printf
const I2 = LinearAlgebra.I(2)

Ri = parse(Float64, get(ENV, "IF_R", "4")); muFac = parse(Float64, get(ENV, "IF_MUFAC", "0.1"))
rhoFac = parse(Float64, get(ENV, "IF_RHOFAC", "1")); q = parse(Int, get(ENV, "IF_Q", "2"))
gSig = parse(Float64, get(ENV, "IF_SIG", "2")); gRad = parse(Float64, get(ENV, "IF_RAD", "3.5"))
naive = get(ENV, "IF_NAIVE", "0") == "1"
cfl = 0.3; vpB, vsB, rhoB = sqrt(3.0), 1.0, 1.0
lamB, muB = rhoB * (vpB^2 - 2vsB^2), rhoB * vsB^2
muA = muFac * muB; lamA = lamB + 2muB - 2muA          # keep λ + 2μ (vp) of the matrix: only μ (vs) changes
rhoA = rhoFac * rhoB
vmax = sqrt(max((lamB + 2muB) / rhoB, (lamA + 2muA) / rhoA))
dt = cfl / (sqrt(2) * vmax)

opt5 = Dict{String,Any}(
    "famousEquationType" => "2DsismoTimeIsoHeteroSingleForce",
    "Δ" => (1.0, 1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1,
    "pointsInSpace" => 5, "pointsInTime" => 3, "supplementaryOrder" => 2,
    "variationalForm" => :weak, "taylor_inverse_mode" => :weak_operator_optimized,
    "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=2.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=2.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1))
ENV["FLEXOPT_CPU_RECIPE"] = "1"
recipe = cachedRecipe(opt5, "elastic2D_OPT5")
scheme = flexOPT.CutCellScheme(opt5)
tm = recipe["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching

half = parse(Int, get(ENV, "IF_HALF", string(ceil(Int, Ri) + 9)))
xs = collect(Float64, -half:half); n = length(xs); shape = (n, n); Np = n * n
cx, cz = 0.37, 0.23
φf(r) = hypot(r[1] - cx, r[2] - cz) - Ri
CI = CartesianIndices(shape); LI = LinearIndices(shape)
isA = BitArray([φf((xs[I[1]], xs[I[2]])) <= 0 for I in CI])
s2 = dt^2
modelsOf(ρ, λ, μ) = [fill(ρ, shape), fill(λ * s2, shape), fill(μ * s2, shape)]
function volumeOf(models)
    family = (models = models, modelPoints = getModelPoints(models[1], 5, tm), Δ = (1.0, 1.0, 1.0), modelName = "ifEigen")
    prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe, "modelFam" => family,
        "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing, "boundaryConditions" => nothing,
        "representation" => "matrixfree"))["numOperators"]; free_surface_spacing = (1.0, 1.0))
end
pinned = [I for I in CI if I[1] <= 3 || I[1] > n - 3 || I[2] <= 3 || I[2] > n - 3]
res(f, lp) = (lp - 1) * 2 + f                 # residual row index of src systems
col(f, lp) = lp + (f - 1) * Np                # unknown column index of src systems

if naive
    mA, mB = modelsOf(rhoA, lamA, muA), modelsOf(rhoB, lamB, muB)
    models = [ifelse.(isA, mA[k], mB[k]) for k in 1:3]
    sysN = flexOPT.pinRows(volumeOf(models), pinned)
    Atot = sysN.A_unknown; Ltot = sysN.L_known
    label = "naive sharp materials"
else
    mA, mB = modelsOf(rhoA, lamA, muA), modelsOf(rhoB, lamB, muB)
    volA, volB = volumeOf(mA), volumeOf(mB)
    ls = flexOPT.levelSetFromFunction(φf, (xs, xs))
    geom = flexOPT.CutCellGeometry(ls; maxDegree = scheme.maxDegree)
    near = [I for I in CI if abs(φf((xs[I[1]], xs[I[2]]))) < 2.5 && !(I in pinned)]
    rowsA = flexOPT.cutCellRows(scheme, geom, near, mA, volA; side = :minus)
    rowsB = flexOPT.cutCellRows(scheme, geom, near, mB, volB; side = :plus)
    sysA = flexOPT.installRows(volA, rowsA); sysB = flexOPT.installRows(volB, rowsB)
    # zero the rows of side s for nodes whose test support holds none of side s
    function supportHas(I, sideA)
        for o in CartesianIndices((-1:0, -1:0))
            c = I + o
            checkbounds(Bool, geom.state, c) || continue
            st = geom.state[c]
            st == 2 && return true
            (st == 1) == sideA && return true      # state 1 = side "−" (A), 0 = "+"
        end
        return false
    end
    keepA = ones(2Np); keepB = ones(2Np)
    for I in CI, f in 1:2
        supportHas(I, true) || (keepA[res(f, LI[I])] = 0)
        supportHas(I, false) || (keepB[res(f, LI[I])] = 0)
    end
    # ---- ghost maps
    expo = [(a, d - a) for d in 0:q for a in d:-1:0]; nb = length(expo)
    mono(p, xb) = [(p[1] - xb[1])^e[1] * (p[2] - xb[2])^e[2] for e in expo]
    dmx(p, xb) = [e[1] == 0 ? 0.0 : e[1] * (p[1] - xb[1])^(e[1] - 1) * (p[2] - xb[2])^e[2] for e in expo]
    dmz(p, xb) = [e[2] == 0 ? 0.0 : e[2] * (p[1] - xb[1])^e[1] * (p[2] - xb[2])^(e[2] - 1) for e in expo]
    xy(I) = (xs[I[1]], xs[I[2]])
    "LS of a 2-component degree-q polynomial on nodes `pts` (coefficients [c_x; c_z] from values [u_x(pts); u_z(pts)])."
    function lsFit(pts, xb)
        V = reduce(vcat, [mono(xy(J), xb)' for J in pts])
        w = [exp(-(hypot(xy(J)[1] - xb[1], xy(J)[2] - xb[2]) / gSig)^2) for J in pts]
        Vb = [V zeros(size(V)); zeros(size(V)) V]; Wb = Diagonal(sqrt.(vcat(w, w)))
        return Vb, Wb
    end
    "rows: u_x(xb), u_z(xb), (σ·n)_x, (σ·n)_z as linear forms on the coefficient vector, materials (λ, μ)."
    function traceRows(xb, nn, λ, μ)
        m0, gx, gz = mono(xb, xb), dmx(xb, xb), dmz(xb, xb); Z = zeros(nb)
        r1 = vcat(m0, Z); r2 = vcat(Z, m0)
        r3 = vcat((λ + 2μ) * nn[1] .* gx .+ μ * nn[2] .* gz, λ * nn[1] .* gz .+ μ * nn[2] .* gx)
        r4 = vcat(μ * nn[1] .* gz .+ λ * nn[2] .* gx, μ * nn[1] .* gx .+ (λ + 2μ) * nn[2] .* gz)
        return [r1'; r2'; r3'; r4']
    end
    """
    Ghost map of side `sideA` (true = A) at the other-side nodes within 3 cells of Γ: dense rows of a
    2Np × 2Np matrix E (identity on own-side nodes).
    """
    function ghostMap(sideA)
        Ei, Ej, Ev = Int[], Int[], Float64[]
        own = sideA ? isA : .!isA
        λo, μo = sideA ? (lamA, muA) : (lamB, muB)
        λt, μt = sideA ? (lamB, muB) : (lamA, muA)
        for I in CI
            if own[I]
                for f in 1:2; push!(Ei, col(f, LI[I])); push!(Ej, col(f, LI[I])); push!(Ev, 1.0); end
                continue
            end
            xI = xy(I); rr = hypot(xI[1] - cx, xI[2] - cz); d = rr - Ri
            abs(d) > 3.0 && continue
            nn = ((xI[1] - cx) / rr, (xI[2] - cz) / rr); xb = (cx + Ri * nn[1], cz + Ri * nn[2])
            ptsO = [J for J in CI if own[J] && hypot(xy(J)[1] - xb[1], xy(J)[2] - xb[2]) <= gRad]
            ptsT = [J for J in CI if !own[J] && hypot(xy(J)[1] - xb[1], xy(J)[2] - xb[2]) <= gRad]
            if get(ENV, "IF_JUMP", "1") == "1"
                # immersed-interface correction: u_own^ext(x_I) = u_I + d (g_own − g_other), g = ∂u/∂n at x_b,
                # g_own from the traction continuity M_o g_o + N_o h = M_t g_t + N_t h (h = ∂u/∂t shared);
                # g_t, h from the LS gradient of the other side (where node I lives). Identity without contrast.
                VT, WT = lsFit(ptsT, xb); ST = pinv(WT * VT) * WT
                ix = findfirst(==((1, 0)), expo); iz = findfirst(==((0, 1)), expo)
                Gx = (ST[ix, :], ST[iz, :]); Gz = (ST[nb + ix, :], ST[nb + iz, :])     # rows of ∂x u_x, ∂z u_x / ∂x u_z, ∂z u_z
                tg = (-nn[2], nn[1])
                gR = [Gx[1] .* nn[1] .+ Gx[2] .* nn[2], Gz[1] .* nn[1] .+ Gz[2] .* nn[2]]    # g = G n
                hR = [Gx[1] .* tg[1] .+ Gx[2] .* tg[2], Gz[1] .* tg[1] .+ Gz[2] .* tg[2]]    # h = G t
                nv, tv = [nn[1], nn[2]], [tg[1], tg[2]]
                Mof(λ, μ) = λ * nv * nv' + μ * (Matrix{Float64}(I2) + nv * nv')
                Nof(λ, μ) = λ * nv * tv' + μ * tv * nv'
                Mo, Mt, No, Nt = Mof(λo, μo), Mof(λt, μt), Nof(λo, μo), Nof(λt, μt)
                P = Mo \ (Mt - Mo); Q = Mo \ (Nt - No)
                gmat = reduce(vcat, [r' for r in gR]); hmat = reduce(vcat, [r' for r in hR])
                Jmat = P * gmat + Q * hmat                    # 2 × (2 npT): jump [g] from other-side values
                dI = (xI[1] - xb[1]) * nn[1] + (xI[2] - xb[2]) * nn[2]
                npT = length(ptsT)
                for f in 1:2
                    push!(Ei, col(f, LI[I])); push!(Ej, col(f, LI[I])); push!(Ev, 1.0)
                    for k in 1:size(Jmat, 2)
                        J = ptsT[mod1(k, npT)]; fs = (k - 1) ÷ npT + 1
                        w = dI * Jmat[f, k]
                        abs(w) > 1e-14 && (push!(Ei, col(f, LI[I])); push!(Ej, col(fs, LI[J])); push!(Ev, w))
                    end
                end
                continue
            end
            VO, WO = lsFit(ptsO, xb); VT, WT = lsFit(ptsT, xb)
            if get(ENV, "IF_JOINT", "1") == "1"
                # joint fit of both sides' polynomials, constrained by [u] = 0, [σ·n] = 0 at x_b
                Vj = [VO zeros(size(VO, 1), size(VT, 2)); zeros(size(VT, 1), size(VO, 2)) VT]
                Wj = Diagonal(vcat(diag(WO), diag(WT)))
                Cj = [traceRows(xb, nn, λo, μo) -traceRows(xb, nn, λt, μt)]
                Zj = nullspace(Cj)
                Sj = Zj * pinv(Wj * Vj * Zj) * Wj              # [c_own; c_other] from [v_own; v_other]
                SO = Sj[1:2nb, 1:size(VO, 1)]; Dpart = Sj[1:2nb, size(VO, 1)+1:end]
                eIj = vcat(mono(xI, xb), zeros(nb)), vcat(zeros(nb), mono(xI, xb))
                npO, npT = length(ptsO), length(ptsT)
                for f in 1:2
                    wv = eIj[f]' * SO; wt = eIj[f]' * Dpart
                    for k in eachindex(wv)
                        J = ptsO[mod1(k, npO)]; fs = (k - 1) ÷ npO + 1
                        abs(wv[k]) > 1e-14 && (push!(Ei, col(f, LI[I])); push!(Ej, col(fs, LI[J])); push!(Ev, wv[k]))
                    end
                    for k in eachindex(wt)
                        J = ptsT[mod1(k, npT)]; fs = (k - 1) ÷ npT + 1
                        abs(wt[k]) > 1e-14 && (push!(Ei, col(f, LI[I])); push!(Ej, col(fs, LI[J])); push!(Ev, wt[k]))
                    end
                end
                continue
            end
            eI = vcat(mono(xI, xb), zeros(nb)), vcat(zeros(nb), mono(xI, xb))
            npO, npT = length(ptsO), length(ptsT)
            for f in 1:2
                e = eI[f]
                wv = e' * SO
                wt = e' * ((UniformScaling(1.0) - SO * VO) * Cp * D)
                for k in eachindex(wv)
                    J = ptsO[mod1(k, npO)]; fs = (k - 1) ÷ npO + 1
                    abs(wv[k]) > 1e-14 && (push!(Ei, col(f, LI[I])); push!(Ej, col(fs, LI[J])); push!(Ev, wv[k]))
                end
                for k in eachindex(wt)
                    J = ptsT[mod1(k, npT)]; fs = (k - 1) ÷ npT + 1
                    abs(wt[k]) > 1e-14 && (push!(Ei, col(f, LI[I])); push!(Ej, col(fs, LI[J])); push!(Ev, wt[k]))
                end
            end
        end
        return sparse(Ei, Ej, Ev, 2Np, 2Np)
    end
    EA, EB = ghostMap(true), ghostMap(false)
    blk(E) = blockdiag(E, E)                                     # L columns: two past levels
    Atot = Diagonal(keepA) * sysA.A_unknown * EA + Diagonal(keepB) * sysB.A_unknown * EB
    Ltot = Diagonal(keepA) * sysA.L_known * blk(EA) + Diagonal(keepB) * sysB.L_known * blk(EB)
    # pinned rim
    for I in pinned, f in 1:2
        r = res(f, LI[I]); Atot[r, :] .= 0; Atot[r, col(f, LI[I])] = 1; Ltot[r, :] .= 0
    end
    dropzeros!(Atot); dropzeros!(Ltot)
    label = "cut interface + ghosts (q = $q)"
end

Ad = Matrix(Atot); Ld = Matrix(Ltot)
N = 2Np; L1 = Ld[:, 1:N]; L2 = Ld[:, N+1:2N]
F = lu(Ad)
G = [zeros(N, N) Matrix(I, N, N); -(F \ L1) -(F \ L2)]
λs = eigvals(G); mags = sort(abs.(λs), rev = true)
@printf("inclusion R = %.1f cells, μ_A/μ_B = %.2f, ρ_A/ρ_B = %.2f, %s: largest |λ| %s; growth %.3e vs/Δx (%d modes > 1)\n",
    Ri, muFac, rhoFac, label, join([@sprintf("%.6f", m) for m in mags[1:4]], " "), log(mags[1]) / dt, count(>(1 + 1e-9), mags))
Kd = Ad .+ L1 .+ L2
@printf("K skew/|K| = %.2e\n", norm(Kd - Kd') / norm(Kd))
Tm = parse(Float64, get(ENV, "IF_MARCH", "0"))
if Tm > 0
    function marchLU(F, L1, L2, u0, nst, dt)
        um, uc = copy(u0), copy(u0)
        for k in 1:nst
            un = -(F \ (L1 * um .+ L2 * uc)); um, uc = uc, un
            (k % max(1, nst ÷ 10) == 0 || k == nst) && (@printf("   t = %7.1f Δx/vs   max|u| = %.4e\n", k * dt, maximum(abs, uc)); flush(stdout))
        end
    end
    u0 = zeros(N)
    for I in CI; u0[col(1, LI[I])] = exp(-((xs[I[1]] - cx)^2 + (xs[I[2]] - cz - Ri)^2) / 2); end
    marchLU(F, sparse(L1), sparse(L2), u0, ceil(Int, Tm / dt), dt)
end
