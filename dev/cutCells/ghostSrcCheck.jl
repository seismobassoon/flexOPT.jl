# dev/cutCells/ghostSrcCheck.jl -- checks of src/cutCells/ghostBoundaries.jl (ghost boundary conditions with
# exact normals, fluid–solid u–χ coupling), against the dev prototypes diskEigen.jl / interfaceUP.jl.
#   CHK_CASE = disk  : free elastic disk of radius CHK_R (14): growth 6.2e-4 vs/Δx in diskEigen (q = 2, transposed)
#              earth : free solid disk R3 with a fluid annulus R1 < r < R2 (outer core) around a solid inner core,
#                      CHK_R3, CHK_R2, CHK_R1 (20, 11, 4) cells; core c_f = CHK_CF (0.9 vs), ρ_f = CHK_RHOF (1.3)
#   CHK_EIG (1): eigenvalues of the one-step matrix; CHK_MARCH (Δx/vs, 0): exact LU march, pulse in the mantle
#   julia --project=. -t 8 dev/cutCells/ghostSrcCheck.jl
if !@isdefined(flexopt_root)
    flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
    import Pkg; Pkg.activate(flexopt_root; io=devnull)
end
include(joinpath(@__DIR__, "env.jl"))
using LinearAlgebra, SparseArrays, Printf

case = get(ENV, "CHK_CASE", "disk")
vp, vs, rhoS = sqrt(3.0), 1.0, 1.0
lam, mu = rhoS * (vp^2 - 2vs^2), rhoS * vs^2
cf = parse(Float64, get(ENV, "CHK_CF", "0.9")); rhoF = parse(Float64, get(ENV, "CHK_RHOF", "1.3"))
R3 = parse(Float64, get(ENV, "CHK_R3", case == "disk" ? get(ENV, "CHK_R", "14") : "20"))
R2 = parse(Float64, get(ENV, "CHK_R2", "11")); R1 = parse(Float64, get(ENV, "CHK_R1", "4"))
withFluid = case == "earth"
cfl = 0.3; dt = cfl / (sqrt(2) * max(vp, cf))
fit = flexOPT.GhostFit()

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

c0 = (0.37, 0.61 * 0.37)                       # centre off the grid symmetry
half = ceil(Int, R3) + 6
xs = collect(Float64, -half:half); n = length(xs); shape = (n, n); Np = n * n; axes2 = (xs, xs)
CI = CartesianIndices(shape); LI = LinearIndices(shape)
rad(p) = hypot(p[1] - c0[1], p[2] - c0[2])
φs(p) = withFluid ? max(rad(p) - R3, min(R2 - rad(p), rad(p) - R1)) : rad(p) - R3
φf(p) = max(R1 - rad(p), rad(p) - R2)
solid = BitArray([φs((xs[I[1]], xs[I[2]])) <= 0 for I in CI])
fluid = withFluid ? BitArray([φf((xs[I[1]], xs[I[2]])) <= 0 for I in CI]) : falses(shape)
circleFoot(p, R) = (r = rad(p); nn = ((p[1] - c0[1]) / r, (p[2] - c0[2]) / r); ((c0[1] + R * nn[1], c0[2] + R * nn[2]), nn, r - R))
function solidFoot(p)
    r = rad(p)
    r > R3 && return circleFoot(p, R3)
    withFluid || return nothing
    return abs(r - R1) < abs(r - R2) ? circleFoot(p, R1) : circleFoot(p, R2)
end
fluidFoot(p) = (r = rad(p); abs(r - R1) < abs(r - R2) ? circleFoot(p, R1) : circleFoot(p, R2))

tmE = recE["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
tmP = recP["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
function volumeOf(rec, tmx, models, label)
    family = (models = models, modelPoints = getModelPoints(models[1], 5, tmx), Δ = (1.0, 1.0, 1.0), modelName = label)
    prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec" => rec, "modelFam" => family,
        "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing, "boundaryConditions" => nothing,
        "representation" => "matrixfree"))["numOperators"]; free_surface_spacing = (1.0, 1.0))
end
mE = [fill(rhoS, shape), fill(lam * dt^2, shape), fill(mu * dt^2, shape)]
volE = volumeOf(recE, tmE, mE, "chkE"); volE0 = volumeOf(recE, tmE, [fill(rhoS, shape), zeros(shape), zeros(shape)], "chkE0")
farNode = LI[CartesianIndex(half + 1, half + 1 + round(Int, (R2 + R3) / 2))]
farNode = withFluid ? farNode : LI[CartesianIndex(half + 1, half + 1)]
cE, aE, bE = flexOPT.rowWeights(volE, volE0, 2, farNode; axes = axes2)
geomS = flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(φs, axes2); maxDegree = schE.maxDegree)
nearS = [I for I in CI if abs(φs((xs[I[1]], xs[I[2]]))) < 2.5]
sysE = flexOPT.installRows(volE, flexOPT.cutCellRows(schE, geomS, nearS, mE, volE; side = :minus))
t0 = time()
EE, solidIndex = flexOPT.ghostMapElastic(axes2, solid, solidFoot, _ -> (lam * dt^2, mu * dt^2); fit)
Ns = length(solidIndex)
redSolid = flexOPT.ghostReducedSystem(sysE, EE, flexOPT.supportRowMask(geomS; side = :minus), 2)
@printf("elastic: %d solid nodes, c_E = %.4f, weights (%.4f, %.4f); ghosts + reduction %.1f s\n", Ns, cE, aE, bE, time() - t0)

if withFluid
    mP = [fill(cf * dt, shape)]
    volP = volumeOf(recP, tmP, mP, "chkP"); volP0 = volumeOf(recP, tmP, [zeros(shape)], "chkP0")
    fluidNode = LI[CartesianIndex(half + 1 + round(Int, (R1 + R2) / 2), half + 1)]
    cP, aP, bP = flexOPT.rowWeights(volP, volP0, 1, fluidNode; axes = axes2)
    geomF = flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(φf, axes2); maxDegree = schP.maxDegree)
    nearF = [I for I in CI if abs(φf((xs[I[1]], xs[I[2]]))) < 2.5]
    sysP = flexOPT.installRows(volP, flexOPT.cutCellRows(schP, geomF, nearF, mP, volP; side = :minus))
    EP, fluidIndex = flexOPT.ghostMapScalar(axes2, fluid, fluidFoot; fit)
    Nf = length(fluidIndex)
    AP, LP1, LP2 = flexOPT.ghostReducedSystem(sysP, EP, flexOPT.supportRowMask(geomF; side = :minus), 1)
    q2, n2, d2 = flexOPT.circleQuadrature(c0, R2, 2880; outward = false)      # CMB: out of the mantle = inwards
    q1, n1, d1 = flexOPT.circleQuadrature(c0, R1, 1440; outward = true)       # ICB: out of the inner core = outwards
    Hn = flexOPT.interfaceHatMatrix(axes2, vcat(q2, q1), vcat(n2, n1), vcat(d2, d1))
    A, L1, L2 = flexOPT.uChiSystem(redSolid, (AP, LP1, LP2, aP, bP),
        [(Hn, EE, EP, cE, cP, fill(rhoF, Nf), fill(cf^2, Nf))]; dt)
    groups = [2Ns .+ (1:Nf)]
    @printf("fluid: %d nodes, c_P = %.4f, weights (%.4f, %.4f)\n", Nf, cP, aP, bP)
else
    A, L1, L2 = redSolid; Nf = 0; groups = Vector{Int}[]
end
N = size(A, 1)
@printf("case %s: R3 = %.1f%s, %d unknowns, Δt = %.4f\n", case, R3, withFluid ? @sprintf(", R2 = %.1f, R1 = %.1f", R2, R1) : "", N, dt)

if get(ENV, "CHK_EIG", "1") == "1"
    F = lu(Matrix(A))
    G = [zeros(N, N) Matrix(1.0I, N, N); -(F \ Matrix(L1)) -(F \ Matrix(L2))]
    Eg = eigen(G); λs = Eg.values; o = sortperm(abs.(λs), rev = true)
    for k in o[1:6]
        v = Eg.vectors[N+1:2N, k]; su = norm(v[1:2Ns])^2; sf = Nf > 0 ? norm(v[2Ns+1:end])^2 : 0.0
        @printf("   λ = %.6f %+.6fi  |λ| = %.6f  share u %.2f χ %.2f\n", real(λs[k]), imag(λs[k]), abs(λs[k]), su / (su + sf), sf / (su + sf))
    end
    mags = abs.(λs[o])
    osc = filter(k -> abs(imag(λs[k])) > 1e-6, o)
    @printf("largest |λ| %.6f (growth %.3e vs/Δx); largest oscillatory |λ| %.6f (growth %.3e vs/Δx)\n",
        mags[1], log(mags[1]) / dt, abs(λs[osc[1]]), log(abs(λs[osc[1]])) / dt)
end
Tm = parse(Float64, get(ENV, "CHK_MARCH", "0"))
if Tm > 0
    kJ = parse(Int, get(ENV, "CHK_JACOBI", "0"))       # > 0: explicit, predictor 2xⁿ − xⁿ⁻¹ + kJ Jacobi corrections
    As = sparse(A); L1s, L2s = sparse(L1), sparse(L2)
    F = kJ > 0 ? nothing : lu(As)
    dinv = 1 ./ Vector(diag(As))
    if kJ > 0
        # spectral radius of the Jacobi iteration I − D⁻¹A (power iteration)
        ρJ = let v = randn(N), r = 0.0
            for _ in 1:300; w = v .- dinv .* (As * v); r = norm(w) / norm(v); v = w ./ norm(w); end
            r
        end
        @printf("Jacobi iteration on A: spectral radius ≈ %.4f\n", ρJ)
    end
    solveA(b, xp) = kJ > 0 ? (x = copy(xp); for _ in 1:kJ; x .+= dinv .* (b .- As * x); end; x) : F \ b
    function marchCheck(F, L1s, L2s, nst)
        x0 = zeros(N)
        for (k, lp) in enumerate(solidIndex)
            I = CI[lp]; x0[k] = exp(-((xs[I[1]] - c0[1])^2 + (xs[I[2]] - c0[2] - (R3 - 4))^2) / 2)
        end
        xm, xc = copy(x0), copy(x0)
        for k in 1:nst
            xn = solveA(-(L1s * xm .+ L2s * xc), 2 .* xc .- xm)
            flexOPT.projectRegionMeans!(xc, xn, groups)
            if k % max(1, nst ÷ 10) == 0
                @printf("   t = %7.1f Δx/vs   max|u| = %.4e%s\n", k * dt, maximum(abs, xn[1:2Ns]),
                    Nf > 0 ? @sprintf("   max|Δ²χ|/Δt² = %.4e", maximum(abs, xn[2Ns+1:end] .- 2xc[2Ns+1:end] .+ xm[2Ns+1:end]) / dt^2) : "")
                flush(stdout)
            end
            xm, xc = xc, xn
        end
    end
    marchCheck(F, L1s, L2s, ceil(Int, Tm / dt))
end
