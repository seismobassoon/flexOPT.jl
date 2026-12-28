# dev/famousReorg_dec2026/checks/nitscheBar1D.jl -- check of the Nitsche mirror (28 Dec 2026, Claude-authored)
#
# FLEXOPT_ROOT = famousReorgRoot (mirror: famousEquations with 1DelasticSHFreqHetero, cutCells with nitscheInterfaces).
#  (a) bit identity: the dev functions (dev/cutCells/boundaryMoments/boundaryMoments.jl) and the mirror's
#      flexOPT.nitsche* give the same boundary rows on the same bar;
#  (b) the 1-D two-layer bar of dev/cutCells/boundaryMoments/bar1D.jl rebuilt with flexOPT.nitsche* and the NEW entry
#      1DelasticSHFreqHetero (ρω² u − ∂x(μ ∂x u), the dev test entry 1DbmFreq is a u − (b u')'): static row
#      residuals and convergence, to compare with the README of boundaryMoments (order 4.6–5.2, 7e-5 at 32 ppw).
ROOT = ENV["FLEXOPT_ROOT"]
flexopt_root = ROOT
Sys.isapple() && (using Metal)
include(joinpath(ROOT, "src", "batchFiles", "batchGPU.jl")); include(joinpath(ROOT, "src", "commonBatchs.jl"))
include(joinpath(ROOT, "src", "flexOPT.jl"))
using .commonBatchs, .flexOPT
using .flexOPT: numericalOperatorConstruction, prepareLinearSystem
using LinearAlgebra, SparseArrays, Printf, StaticArrays, Symbolics, UnPack
const F = flexOPT
F.set_default_form!(:weak)
const W = normpath(joinpath(@__DIR__, "..", "..", ".."))
include(joinpath(W, "dev", "cutCells", "boundaryMoments", "boundaryMoments.jl"))     # dev versions (boundaryScheme, …)
const X = F.x
function bmEntry1D()
    @variables a(X) b(X) u(X) f(X)
    exprs = a * u - F.∂x(b * F.∂x(u)); coordinates = (X)
    ∂, ∂² = F.usefulPartials(coordinates)
    return exprs, u, (a, b), f, f, 1, coordinates, ∂, ∂²
end
F.famousEquation(::Val{:eq_1DbmFreq}) = bmEntry1D()

itp = (ptsSpace=1, ptsTime=1, offsetSpace=2.0, offsetTime=1, YorderBspace=-1, YorderBtime=1)
P(eq) = Dict{String,Any}("famousEquationType" => eq, "Δ" => (1.0,), "orderBtime" => 1, "orderBspace" => 1,
    "pointsInSpace" => 5, "pointsInTime" => 1, "supplementaryOrder" => 2, "variationalForm" => :weak,
    "taylor_inverse_mode" => :weak_operator_optimized, "fieldItpl" => itp, "materItpl" => itp, "recipe_backend" => :cpu)

η = 0.37; bFac = 3.0; rFac = 1.5; γ = 10.0; qg = 4

function setup(eq)
    p = P(eq); recipe = F.makeOPTsemiSymbolic(p)
    scheme = F.CutCellScheme(p)
    bF = F.nitscheBoundaryScheme(p, :flux); bV = F.nitscheBoundaryScheme(p, :value); bT = F.nitscheBoundaryScheme(p, :testgrad)
    return (; p, recipe, scheme, bF, bV, bT)
end
volume(Sx, models) = (fam = (models = models, modelPoints = size(models[1]), Δ = (1.0,), modelName = "bm1D");
    prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec" => Sx.recipe, "modelFam" => fam,
        "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing, "representation" => "matrixfree"))["numOperators"]))

function bar(Sx, n, a)
    x = collect(0.0:n-1); CI = [CartesianIndex(i) for i in 1:n]
    c0 = searchsortedlast(x, a); sa = 2 * (a - x[c0]) - 1
    pd = max(Sx.bF.maxDegree, Sx.bV.maxDegree, Sx.bT.maxDegree, Sx.scheme.maxDegree)
    return (; n, a, x, CI, c0, sa, bmom = F.nitschePointMoments1D(c0, sa, pd), bA = 1.0, ρA = 1.0, bB = bFac, ρB = rFac)
end
function layerOps(Sx, B, φ, aval, bval)
    n = B.n; models = [fill(aval, n), fill(bval, n)]; prep = volume(Sx, models)
    geom = F.CutCellGeometry(F.levelSetFromFunction(φ, (B.x,)); maxDegree = Sx.scheme.maxDegree)
    K = F.nitscheRowsToSparse(F.cutCellRows(Sx.scheme, geom, B.CI, models, prep; side = :minus).A, n)
    mask = [any(φ(SVector(xi + d)) <= 0 for d in (-1.0, 0.0, 1.0)) for xi in B.x]
    Fm = F.nitscheRowsToSparse(F.nitscheBoundaryRows(Sx.bF, B.bmom, B.CI, models, prep), n)
    S = F.nitscheRowsToSparse(F.nitscheBoundaryRows(Sx.bT, B.bmom, B.CI, [fill(bval, n), fill(bval, n)], prep), n)
    V = F.nitscheRowsToSparse(F.nitscheBoundaryRows(Sx.bV, B.bmom, B.CI, [fill(1.0, n), fill(1.0, n)], prep), n)
    return (; K, F = Fm, S, V, mask = vec(mask), prep, models)
end
function extension1D(x, own, a; q = qg, m = q + 3)
    n = length(x); idx = findall(own); rank = zeros(Int, n); rank[idx] .= 1:length(idx)
    Ii, Jj, Vv = Int[], Int[], Float64[]
    for (k, i) in enumerate(idx); push!(Ii, i); push!(Jj, k); push!(Vv, 1.0); end
    for i in 1:n
        own[i] && continue; abs(x[i] - a) <= 4 || continue
        near = sort(idx; by = j -> abs(x[j] - a))[1:m]
        V = [(x[j] - a)^e for j in near, e in 0:q]; r = [(x[i] - a)^e for e in 0:q]' * pinv(V)
        for (jj, j) in enumerate(near); push!(Ii, i); push!(Jj, rank[j]); push!(Vv, r[jj]); end
    end
    return sparse(Ii, Jj, Vv, n, length(idx)), idx
end
function system(Sx, B, ω)
    LA = layerOps(Sx, B, p -> p[1] - B.a, -ω^2 * B.ρA, B.bA); LB = layerOps(Sx, B, p -> B.a - p[1], -ω^2 * B.ρB, B.bB)
    EA, iA = extension1D(B.x, B.x .<= B.a, B.a); EB, iB = extension1D(B.x, B.x .> B.a, B.a)
    AA, AB, BA, BB = F.nitscheWeldedBlocks(LA, LB, γ, max(B.bA, B.bB); symmetric = true)
    DA = Diagonal(Float64.(LA.mask)); DB = Diagonal(Float64.(LB.mask))
    Afull = [DA * AA * EA  DA * AB * EB; DB * BA * EA  DB * BB * EB]
    return (; A = blockdiag(EA, EB)' * Afull, iA, iB, LA, LB, AA, AB, BA, BB, DA, DB)
end
function exactFields(B, ω)
    kA = ω * sqrt(B.ρA / B.bA); kB = ω * sqrt(B.ρB / B.bB); β = B.bA * kA / (B.bB * kB)
    (cos.(kA .* (B.x .- B.a)) .+ sin.(kA .* (B.x .- B.a)), cos.(kB .* (B.x .- B.a)) .+ β .* sin.(kB .* (B.x .- B.a)))
end
function solveN(Sx, B, ω; pin = 4)
    S = system(Sx, B, ω); uA, uB = exactFields(B, ω); zex = vcat(uA[S.iA], uB[S.iB])
    known = vcat(B.x[S.iA] .< pin, B.x[S.iB] .> B.n - 1 - pin); free = .!known
    z = copy(zex); z[free] .= S.A[free, free] \ (-(S.A[free, known] * zex[known]))
    maximum(abs, z[free] .- zex[free]) / maximum(abs, zex)
end

for eq in ("1DbmFreq", "1DelasticSHFreqHetero")
    Sx = setup(eq)
    B = bar(Sx, 40, 19 + η)
    # (a) dev functions vs mirror functions, same bar, same materials
    if eq == "1DbmFreq"
        L = layerOps(Sx, B, p -> p[1] - B.a, -0.3, 1.0)
        bFd = boundaryScheme(Sx.p, :flux)
        Fd = rowsToSparse(boundaryRows(bFd, B.bmom, B.CI, L.models, L.prep), B.n)
        @printf("(a) %s: dev boundaryRows vs flexOPT.nitscheBoundaryRows (flux block): identical %s, max |Δ| %.1e\n",
            eq, Fd == L.F, maximum(abs, Fd .- L.F))
    end
    S0 = system(Sx, B, 0.0)
    uA = B.x .- B.a; uB = (B.bA / B.bB) .* (B.x .- B.a)
    rA = S0.DA * (S0.AA * uA .+ S0.AB * uB); rB = S0.DB * (S0.BA * uA .+ S0.BB * uB)
    sc = maximum(abs, S0.LA.K) * maximum(abs, uA); near = abs.(B.x .- B.a) .< 4
    @printf("(b) %s static linear field: rows A near Γ %.1e, rows B near Γ %.1e, elsewhere %.1e\n", eq,
        maximum(abs, rA[near]) / sc, maximum(abs, rB[near]) / sc, max(maximum(abs, rA[.!near]), maximum(abs, rB[.!near])) / sc)
    prev = nothing
    for ppw in (6, 8, 12, 16, 24, 32)
        ω = 2π / ppw; n = ceil(Int, 3ppw) + 9; Bc = bar(Sx, n, floor(Int, n / 2) + η)
        e = solveN(Sx, Bc, ω)
        @printf("    %s ppw %2d: %.3e%s\n", eq, ppw, e, prev === nothing ? "" : @sprintf("  (order %.1f)", log(prev[1] / e) / log(ppw / prev[2])))
        prev = (e, ppw)
    end
    flush(stdout)
end
