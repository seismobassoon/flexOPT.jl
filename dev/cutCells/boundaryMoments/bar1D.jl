# dev/cutCells/boundaryMoments/bar1D.jl -- 1-D test of the boundary-moment Γ terms (boundaryMoments.jl):
# a bar with two welded layers A (x < a) and B (x > a), OPT5 frequency rows  a u − (b u')' = 0  (a = −ω²ρ), each
# layer with its own field and its own cut rows, ghosts = plain LS extension, transposed test side, symmetric
# Nitsche terms from the boundary moments. Exact solution (continuity of u and b u' at a), pinned ends.
#   (1) static check: linear field with b_A u_A' = b_B u_B' → every row residual ~ round-off,
#   (2) convergence with points per wavelength, against the node-sampled single-field operator.
#   ENV BM_ETA (fractional position of a in its cell, 0.37), BM_BFAC (b_B/b_A, 3), BM_RFAC (ρ_B/ρ_A, 1.5),
#       BM_GAMMA (10), BM_SYM (1), BM_Q (ghost degree, 4)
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
bFlux = boundaryScheme(P1, :flux); bVal = boundaryScheme(P1, :value); bTG = boundaryScheme(P1, :testgrad)

η = parse(Float64, get(ENV, "BM_ETA", "0.37")); bFac = parse(Float64, get(ENV, "BM_BFAC", "3"))
rFac = parse(Float64, get(ENV, "BM_RFAC", "1.5")); γ = parse(Float64, get(ENV, "BM_GAMMA", "10"))
sym = get(ENV, "BM_SYM", "1") == "1"; qg = parse(Int, get(ENV, "BM_Q", "4"))

volume(models) = (fam = (models = models, modelPoints = size(models[1]), Δ = (1.0,), modelName = "bm1D");
    prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe, "modelFam" => fam,
        "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing, "representation" => "matrixfree"))["numOperators"]))

"the bar: n nodes x = 0..n-1, interface at a; returns the pieces needed for any ω"
function bar(n, a; bA = 1.0, ρA = 1.0)
    bB, ρB = bFac * bA, rFac * ρA
    x = collect(0.0:n-1)
    CI = [CartesianIndex(i) for i in 1:n]
    c0 = searchsortedlast(x, a); sa = 2 * (a - x[c0]) - 1
    p = max(bFlux.maxDegree, bVal.maxDegree, bTG.maxDegree, scheme.maxDegree)
    bmom(nsign) = c -> (c[1] == c0 ? [nsign * sa^k for k in 0:p] : zeros(p + 1))
    return (; n, a, x, CI, c0, sa, bmom, bA, ρA, bB, ρB)
end

"rows of one layer: cut volume rows (side of φ ≤ 0), plus the boundary blocks with that layer's materials"
function layerOps(B, φ, aval, bval)
    n = B.n
    models = [fill(aval, n), fill(bval, n)]
    prep = volume(models)
    geom = flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(φ, (B.x,)); maxDegree = scheme.maxDegree)
    K = rowsToSparse(flexOPT.cutCellRows(scheme, geom, B.CI, models, prep; side = :minus).A, n)
    mask = [any(φ(SVector(xi + d)) <= 0 for d in (-1.0, 0.0, 1.0)) for xi in B.x]   # support of W_G: ±1 cell
    F = rowsToSparse(boundaryRows(bFlux, B.bmom(1.0), B.CI, models, prep), n)          # ∮ W F n_A (n_A = +1)
    S = rowsToSparse(boundaryRows(bTG, B.bmom(1.0), B.CI, [fill(bval, n), fill(bval, n)], prep), n)   # ∮ b W' n_A u
    V = rowsToSparse(boundaryRows(bVal, B.bmom(1.0), B.CI, [fill(1.0, n), fill(1.0, n)], prep), n)   # ∮ W u
    return (; K, F, S, V, mask = vec(mask))
end

"LS extension of a field owned on `own` (BitVector) to the nodes within 4 of the interface: E (n × #own)"
function extension1D(x, own, a; q = qg, m = q + 3)
    n = length(x); idx = findall(own); rank = zeros(Int, n); rank[idx] .= 1:length(idx)
    Ii, Jj, Vv = Int[], Int[], Float64[]
    for (k, i) in enumerate(idx); push!(Ii, i); push!(Jj, k); push!(Vv, 1.0); end
    for i in 1:n
        own[i] && continue
        abs(x[i] - a) <= 4 || continue
        near = sort(idx; by = j -> abs(x[j] - a))[1:m]
        V = [(x[j] - a)^e for j in near, e in 0:q]
        r = [(x[i] - a)^e for e in 0:q]' * pinv(V)
        for (jj, j) in enumerate(near); push!(Ii, i); push!(Jj, rank[j]); push!(Vv, r[jj]); end
    end
    return sparse(Ii, Jj, Vv, n, length(idx)), idx
end

"assembled Nitsche system for ω (layers A: x ≤ a, B: x > a); returns (Afull, rows mask, fields maps)"
function nitscheSystem(B, ω)
    LA = layerOps(B, p -> p[1] - B.a, -ω^2 * B.ρA, B.bA)
    LB = layerOps(B, p -> B.a - p[1], -ω^2 * B.ρB, B.bB)
    ownA = B.x .<= B.a; ownB = .!ownA
    EA, iA = extension1D(B.x, ownA, B.a); EB, iB = extension1D(B.x, ownB, B.a)
    b̄ = max(B.bA, B.bB); s = sym ? 1.0 : 0.0
    # full-node operators: rows of A and rows of B acting on (u_A, u_B)
    AA = LA.K .- 0.5 .* LA.F .- 0.5s .* LA.S .+ γ * b̄ .* LA.V;  AB = -0.5 .* LB.F .+ 0.5s .* LA.S .- γ * b̄ .* LA.V
    BA = 0.5 .* LA.F .- 0.5s .* LB.S .- γ * b̄ .* LB.V;          BB = LB.K .+ 0.5 .* LB.F .+ 0.5s .* LB.S .+ γ * b̄ .* LB.V
    # LA.V == LB.V (unit material); LB.F uses B's b on u_B's reconstruction
    DA = Diagonal(Float64.(LA.mask)); DB = Diagonal(Float64.(LB.mask))
    Afull = [DA * AA * EA  DA * AB * EB; DB * BA * EA  DB * BB * EB]
    T = blockdiag(EA, EB)'                                  # transposed test side
    return (; A = T * Afull, Afull, EA, EB, iA, iB, LA, LB, AA, AB, BA, BB, DA, DB)
end

# ---- (1) static check: u_A = x − a, u_B = (b_A/b_B)(x − a); ω = 0
B = bar(40, 19 + η)
S0 = nitscheSystem(B, 0.0)
uA = B.x .- B.a; uB = (B.bA / B.bB) .* (B.x .- B.a)
rA = S0.DA * (S0.AA * uA .+ S0.AB * uB); rB = S0.DB * (S0.BA * uA .+ S0.BB * uB)
sc = maximum(abs, S0.LA.K) * maximum(abs, uA)
near = abs.(B.x .- B.a) .< 4
@printf("static linear field, b_B/b_A = %.1f, a at %.2f: max row residual / (|K||u|): rows A near Γ %.1e, rows B near Γ %.1e, elsewhere %.1e\n",
    bFac, η, maximum(abs, rA[near]) / sc, maximum(abs, rB[near]) / sc, max(maximum(abs, rA[.!near]), maximum(abs, rB[.!near])) / sc)
# the boundary term alone: rows of A with the full (exact) traction should cancel the cut rows' omission
rC = S0.DA * ((S0.LA.K .- S0.LA.F) * uA)
@printf("  single layer, cut rows − ∮ W F n (exact completion): rows A near Γ %.1e (cut rows alone %.1e)\n",
    maximum(abs, rC[near]) / sc, maximum(abs, (S0.DA * (S0.LA.K * uA))[near]) / sc)

# ---- (2) convergence: exact u_A = cos k_A(x−a) + sin k_A(x−a), u_B = cos k_B(x−a) + β sin k_B(x−a), β = b_A k_A/(b_B k_B)
function exactFields(B, ω)
    kA = ω * sqrt(B.ρA / B.bA); kB = ω * sqrt(B.ρB / B.bB); β = B.bA * kA / (B.bB * kB)
    uA = cos.(kA .* (B.x .- B.a)) .+ sin.(kA .* (B.x .- B.a))
    uB = cos.(kB .* (B.x .- B.a)) .+ β .* sin.(kB .* (B.x .- B.a))
    return uA, uB
end
"solve with the outer `pin` nodes of each side imposed; returns max error on the free nodes / max |u|"
function solveNitsche(B, ω; pin = 4)
    S = nitscheSystem(B, ω); uA, uB = exactFields(B, ω)
    zex = vcat(uA[S.iA], uB[S.iB])
    known = vcat(B.x[S.iA] .< pin, B.x[S.iB] .> B.n - 1 - pin)
    A = S.A; free = .!known
    z = copy(zex); z[free] .= A[free, free] \ (-(A[free, known] * zex[known]))
    return maximum(abs, z[free] .- zex[free]) / maximum(abs, zex)
end
function solveNodal(B, ω; pin = 4)
    aN = [xi <= B.a ? -ω^2 * B.ρA : -ω^2 * B.ρB for xi in B.x]; bN = [xi <= B.a ? B.bA : B.bB for xi in B.x]
    K = volume([aN, bN]).A_unknown
    uA, uB = exactFields(B, ω); uex = [xi <= B.a ? uA[i] : uB[i] for (i, xi) in enumerate(B.x)]
    known = (B.x .< pin) .| (B.x .> B.n - 1 - pin); free = .!known
    u = copy(uex); u[free] .= Matrix(K[free, free]) \ (-(K[free, known] * uex[known]))
    return maximum(abs, u[free] .- uex[free]) / maximum(abs, uex)
end
println("\nconvergence (b_B/b_A = $bFac, ρ_B/ρ_A = $rFac, interface at $(η) of a cell, γ = $γ, symmetric = $sym, ghost degree $qg)")
println(" ppw_A   Nitsche (boundary moments)   node-sampled")
prev = nothing
for ppw in (6, 8, 12, 16, 24, 32)
    kA = 2π / ppw; ω = kA                      # b_A = ρ_A = 1
    n = ceil(Int, 3ppw) + 9; Bc = bar(n, floor(Int, n / 2) + η)
    eN = solveNitsche(Bc, ω); eS = solveNodal(Bc, ω)
    @printf("  %3d     %.3e%s     %.3e\n", ppw, eN, prev === nothing ? "        " : @sprintf(" (order %.1f)", log(prev[1] / eN) / log(ppw / prev[2])), eS)
    global prev = (eN, ppw)
end
