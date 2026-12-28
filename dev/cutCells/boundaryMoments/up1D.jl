# dev/cutCells/boundaryMoments/up1D.jl -- 1-D fluid pocket in a solid with the boundary-moment coupling terms:
#   solid A (x < a1) | fluid F (a1 < x < a2) | solid C (x > a2), OPT5 frequency rows, each region with its own
#   field (u in the solids, p in the fluid), its own cut rows and a plain LS continuation across its own ends.
#   solid :  −ω²ρ_s u − (M u')' = 0,          natural term ∮ W σ n,  σ n_s = −p n_s on Γ
#   fluid :  −ω² p/κ − (p'/ρ_f)' = 0,         natural term ∮ W (p'/ρ_f) n_f,  p'/ρ_f = ω² u on Γ
#   → rows of the solid:  r_s(u) + ∮ W p n_s = 0 ;  rows of the fluid:  r_f(p) − ω² ∮ W u n_f = 0,
#   the ∮ W (·) n built with the recipe's own value pieces and boundary (point) moments, transposed test side.
#   Exact solution by transfer of (u, σ) through the layers (in the fluid σ = −p, u = p'/(ρ_f ω²)).
#   ENV UP_CASE (water | air | soft), UP_ETA1, UP_ETA2 (interface positions in their cells), UP_Q (ghost degree 4)
if !@isdefined(flexopt_root)
    flexopt_root = normpath(joinpath(@__DIR__, "..", "..", ".."))
    import Pkg; Pkg.activate(flexopt_root; io = devnull)
end
include(joinpath(flexopt_root, "dev", "cutCells", "env.jl"))
include(joinpath(@__DIR__, "boundaryMoments.jl"))
using LinearAlgebra, SparseArrays, Printf, StaticArrays, Symbolics, UnPack

function bmEntry1D()
    X = flexOPT.x
    @variables a(X) b(X) u(X) f(X)
    Dx = flexOPT.∂x
    exprs = a * u - Dx(b * Dx(u))
    coordinates = (X)
    ∂, ∂² = flexOPT.usefulPartials(coordinates)
    return exprs, u, (a, b), f, f, 1, coordinates, ∂, ∂²
end
flexOPT.famousEquation(::Val{:eq_1DbmFreq}) = bmEntry1D()
P1 = Dict{String,Any}("famousEquationType" => "1DbmFreq", "Δ" => (1.0,), "orderBtime" => 1, "orderBspace" => 1,
    "pointsInSpace" => 5, "pointsInTime" => 1, "supplementaryOrder" => 2, "variationalForm" => :weak,
    "taylor_inverse_mode" => :weak_operator_optimized,
    "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=2.0, offsetTime=1, YorderBspace=-1, YorderBtime=1),
    "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=2.0, offsetTime=1, YorderBspace=-1, YorderBtime=1))
recipe = cachedRecipe(P1, "bm_1DbmFreq_pts5")
scheme = flexOPT.CutCellScheme(P1)
bVal = boundaryScheme(P1, :value)
pmax = max(bVal.maxDegree, scheme.maxDegree)

# materials (solid ρ = 1, M = 1 as units); fluid (ρ_f, κ) in the same units
case = get(ENV, "UP_CASE", "water")
ρf, κf = case == "water" ? (1000 / 2700, 2.2e9 / (2700 * 6000.0^2)) :      # water in granite
         case == "air"   ? (1.2 / 2700, 1.42e5 / (2700 * 6000.0^2)) :      # air in granite
                           (0.5, 0.2)                                       # soft: mild contrast
ρs, Ms = 1.0, 1.0
η1 = parse(Float64, get(ENV, "UP_ETA1", "0.37")); η2 = parse(Float64, get(ENV, "UP_ETA2", "0.71"))
qg = parse(Int, get(ENV, "UP_Q", "4"))

volume(models) = (fam = (models = models, modelPoints = size(models[1]), Δ = (1.0,), modelName = "up1D");
    prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe, "modelFam" => fam,
        "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing, "representation" => "matrixfree"))["numOperators"]))

"point moments of the interface at a (cell c0 = node left of a), carrying the normal sign `ns`"
function pointMoments(x, a, ns)
    c0 = searchsortedlast(x, a); sa = 2 * (a - x[c0]) - 1
    return c -> (c[1] == c0 ? [ns * sa^k for k in 0:pmax] : zeros(pmax + 1))
end

"cut rows of one region {φ ≤ 0} with materials (aval, bval), row mask, prepared operator"
function regionOps(x, CI, φ, aval, bval)
    n = length(x); models = [fill(aval, n), fill(bval, n)]; prep = volume(models)
    geom = flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(φ, (x,)); maxDegree = scheme.maxDegree)
    K = rowsToSparse(flexOPT.cutCellRows(scheme, geom, CI, models, prep; side = :minus).A, n)
    mask = [any(φ(SVector(xi + d)) <= 0 for d in (-1.0, 0.0, 1.0)) for xi in x]
    return (; K, prep, D = Diagonal(Float64.(mask)), n)
end
"∮ W (·) n rows of a region at the interface a with normal sign ns (unit material: value pieces only)"
valueRows(x, CI, R, a, ns) = (n = length(x);
    rowsToSparse(boundaryRows(bVal, pointMoments(x, a, ns), CI, [fill(1.0, n), fill(1.0, n)], R.prep), n))

"LS continuation of a field owned on `own` across each of its ends `ifaces` (degree q, q + 3 nearest own nodes)"
function extension1D(x, own, ifaces; q = qg, m = q + 3)
    n = length(x); idx = findall(own); rank = zeros(Int, n); rank[idx] .= 1:length(idx)
    Ii, Jj, Vv = Int[], Int[], Float64[]
    for (k, i) in enumerate(idx); push!(Ii, i); push!(Jj, k); push!(Vv, 1.0); end
    for i in 1:n
        own[i] && continue
        da = [abs(x[i] - a) for a in ifaces]; dmin, ia = findmin(da); dmin <= 4 || continue
        a = ifaces[ia]
        near = sort(idx; by = j -> abs(x[j] - a))[1:m]
        V = [(x[j] - a)^e for j in near, e in 0:q]
        r = [(x[i] - a)^e for e in 0:q]' * pinv(V)
        for (jj, j) in enumerate(near); push!(Ii, i); push!(Jj, rank[j]); push!(Vv, r[jj]); end
    end
    return sparse(Ii, Jj, Vv, n, length(idx)), idx
end

"exact (u, σ) by transfer from x = a1 with (u, σ) = (1, 0.7 Z_s): layers (ρ, stiffness) = solid, fluid, solid"
function exactState(x, a1, a2, ω)
    lay(xx) = xx < a1 ? (ρs, Ms) : xx < a2 ? (ρf, κf) : (ρs, Ms)
    prop(u0, σ0, ρ, b, d) = (k = ω * sqrt(ρ / b); Z = b * k; (u0 * cos(k * d) + σ0 / Z * sin(k * d), -Z * u0 * sin(k * d) + σ0 * cos(k * d)))
    Zs = Ms * ω * sqrt(ρs / Ms); u1, σ1 = 1.0, 0.7Zs
    u2, σ2 = prop(u1, σ1, ρf, κf, a2 - a1)
    # each region's field, continued analytically beyond its region
    uA = [prop(u1, σ1, ρs, Ms, xx - a1)[1] for xx in x]
    pF = [-prop(u1, σ1, ρf, κf, xx - a1)[2] for xx in x]
    uC = [prop(u2, σ2, ρs, Ms, xx - a2)[1] for xx in x]
    return uA, pF, uC
end

function pocketSystem(n, a1, a2, ω)
    x = collect(0.0:n-1); CI = [CartesianIndex(i) for i in 1:n]
    RA = regionOps(x, CI, p -> p[1] - a1, -ω^2 * ρs, Ms)
    RF = regionOps(x, CI, p -> max(a1 - p[1], p[1] - a2), -ω^2 / κf, 1 / ρf)
    RC = regionOps(x, CI, p -> a2 - p[1], -ω^2 * ρs, Ms)
    EA, iA = extension1D(x, x .<= a1, [a1]); EF, iF = extension1D(x, a1 .< x .<= a2, [a1, a2]); EC, iC = extension1D(x, x .> a2, [a2])
    # coupling: solid rows + ∮ W p n_s ; fluid rows − ω² ∮ W u n_f
    VA = valueRows(x, CI, RA, a1, +1.0); VC = valueRows(x, CI, RC, a2, -1.0)
    VF1 = valueRows(x, CI, RF, a1, -1.0); VF2 = valueRows(x, CI, RF, a2, +1.0)
    Z(A, B) = spzeros(size(A, 1), size(B, 2))
    Afull = [RA.D*RA.K*EA          RA.D*VA*EF        Z(EA, EC);
             -ω^2*RF.D*VF1*EA      RF.D*RF.K*EF      -ω^2*RF.D*VF2*EC;
             Z(EC, EA)             RC.D*VC*EF        RC.D*RC.K*EC]
    T = blockdiag(EA, EF, EC)'
    return (; A = T * Afull, Afull, x, iA, iF, iC, EA, EF, EC)
end

function solvePocket(n, a1, a2, ω; pin = 4)
    S = pocketSystem(n, a1, a2, ω); uA, pF, uC = exactState(S.x, a1, a2, ω)
    zex = vcat(uA[S.iA], pF[S.iF], uC[S.iC])
    nA, nF = length(S.iA), length(S.iF)
    known = falses(length(zex)); known[1:nA] .= S.x[S.iA] .< pin; known[nA+nF+1:end] .= S.x[S.iC] .> n - 1 - pin
    free = .!known
    # static residual of the exact fields (all rows) before solving
    res = S.Afull * zex
    z = copy(zex); z[free] .= Matrix(S.A[free, free]) \ (-(S.A[free, known] * zex[known]))
    eu = max(maximum(abs, (z.-zex)[1:nA][free[1:nA]]; init = 0.0), maximum(abs, (z.-zex)[nA+nF+1:end][free[nA+nF+1:end]]; init = 0.0)) / maximum(abs, vcat(uA[S.iA], uC[S.iC]))
    ep = maximum(abs, (z.-zex)[nA+1:nA+nF]) / maximum(abs, pF[S.iF])
    return eu, ep, res
end

vf = sqrt(κf / ρf); vs = sqrt(Ms / ρs)
@printf("fluid pocket (%s): ρ_f/ρ_s = %.3g, κ_f/M_s = %.3g, v_f/v_s = %.3g, Z_f/Z_s = %.3g, ghost degree %d, interfaces at %.2f / %.2f of a cell\n",
    case, ρf, κf, vf, sqrt(κf * ρf), qg, η1, η2)
# static consistency: ω small but nonzero is a dynamic test; ω → linear fields: use the exact fields at low ω
println(" ppw_fluid  ppw_solid   max err u (solid)   max err p (fluid)")
prev = nothing
for ppw in (6, 8, 12, 16, 24, 32)
    ω = 2π * vf / ppw
    Lf = 2.0 * ppw                                # pocket two fluid wavelengths thick
    Ls = max(2 * vs / vf * ppw, 30)               # solid on each side: ≥ 2 solid wavelengths, capped by 30 nodes min
    Ls = min(Ls, 2 * ppw * vs / vf); Ls = max(Ls, 30.0)
    n = ceil(Int, 2Ls + Lf) + 1
    a1 = floor(Ls) + η1; a2 = floor(Ls + Lf) + η2
    eu, ep, _ = solvePocket(n, a1, a2, ω)
    @printf("   %3d     %7.1f       %.3e%s     %.3e\n", ppw, ppw * vs / vf, eu,
        prev === nothing ? "        " : @sprintf(" (%.1f)", log(prev[1] / eu) / log(ppw / prev[3])), ep)
    global prev = (eu, ep, ppw)
end
