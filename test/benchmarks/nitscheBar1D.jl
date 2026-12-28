# Welded interface between two media, between two grid nodes (Nitsche-OPT, OPT5, 1-D SH frequency domain).
# Exact solution of the two-layer bar; same setting as dev/famousReorg_dec2026/checks/nitscheBar1D.jl.
if !isdefined(flexOPT, :nitscheBoundaryScheme)
    skip("nitscheBar1D", "this version of src/ does not contain the Nitsche-OPT interfaces yet")
else
let F = flexOPT, fraction = 0.37, ρ = (1.0, 1.5), μ = (1.0, 3.0), γ = 10.0
    itpl = (ptsSpace=1, ptsTime=1, offsetSpace=2.0, offsetTime=1, YorderBspace=-1, YorderBtime=1)
    p = Dict{String,Any}("famousEquationType" => "1DelasticSHFreqHetero", "Δ" => (1.0,), "orderBtime" => 1, "orderBspace" => 1,
        "pointsInSpace" => 5, "pointsInTime" => 1, "supplementaryOrder" => 2, "variationalForm" => :weak,
        "taylor_inverse_mode" => :weak_operator_optimized, "fieldItpl" => itpl, "materItpl" => itpl, "recipe_backend" => KernelAbstractions.CPU())
    quiet(f) = redirect_stdout(f, devnull)
    recipe1D = quiet(() -> F.makeOPTsemiSymbolic(p)); scheme = quiet(() -> F.CutCellScheme(p))
    flux, value, testGradient = quiet(() -> map(q -> F.nitscheBoundaryScheme(p, q), (:flux, :value, :testgrad)))
    degree = maximum(s -> s.maxDegree, (scheme, flux, value, testGradient))

    "Blocks of one layer {φ <= 0} with mass m = -ω²ρ and rigidity b."
    function layer(x, a, φ, m, b)
        n = length(x); models = [fill(m, n), fill(b, n)]; all_ = [CartesianIndex(i) for i in 1:n]
        c = searchsortedlast(x, a); moments = F.nitschePointMoments1D(c, 2(a - x[c]) - 1, degree)
        family = (models=models, modelPoints=(n,), Δ=(1.0,), modelName="nitscheBar1D")
        volume = quiet(() -> prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe1D, "modelFam" => family,
            "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing, "representation" => "matrixfree"))["numOperators"]))
        geometry = F.CutCellGeometry(F.levelSetFromFunction(φ, (x,)); maxDegree=scheme.maxDegree)
        rows(s, m1, m2) = F.nitscheRowsToSparse(F.nitscheBoundaryRows(s, moments, all_, [fill(m1, n), fill(m2, n)], volume), n)
        return (K=F.nitscheRowsToSparse(F.cutCellRows(scheme, geometry, all_, models, volume; side=:minus).A, n),
            F=rows(flux, m, b), S=rows(testGradient, b, b), V=rows(value, 1.0, 1.0),
            mask=[any(φ((xi + d,)) <= 0 for d in (-1.0, 0.0, 1.0)) for xi in x])
    end
    "Extension of the field of one layer to the 4 nodes beyond the interface (polynomial of degree 4)."
    function extension(x, own, a; q=4, m=7)
        inside = findall(own); E = zeros(length(x), length(inside))
        for (k, i) in pairs(inside); E[i, k] = 1; end
        for i in findall(.!own)
            abs(x[i] - a) <= 4 || continue
            near = partialsortperm(abs.(x[inside] .- a), 1:m)
            E[i, near] = [(x[i] - a)^e for e in 0:q]' * pinv([(x[inside[j]] - a)^e for j in near, e in 0:q])
        end
        return E, inside
    end
    errors = Dict(pointsPerWavelength => begin
        ω = 2π / pointsPerWavelength; n = 3pointsPerWavelength + 9; x = collect(0.0:n-1); a = floor(n / 2) + fraction
        A = layer(x, a, r -> r[1] - a, -ω^2 * ρ[1], μ[1]); B = layer(x, a, r -> a - r[1], -ω^2 * ρ[2], μ[2])
        EA, iA = extension(x, x .<= a, a); EB, iB = extension(x, x .> a, a)
        AA, AB, BA, BB = F.nitscheWeldedBlocks(A, B, γ, maximum(μ); symmetric=true)
        DA, DB = Diagonal(Float64.(A.mask)), Diagonal(Float64.(B.mask))
        K = [EA zeros(n, length(iB)); zeros(n, length(iA)) EB]' * [DA*AA*EA DA*AB*EB; DB*BA*EA DB*BB*EB]
        k = ω .* sqrt.(ρ ./ μ); β = μ[1] * k[1] / (μ[2] * k[2]); s = x .- a
        u = [(cos.(k[1] .* s) .+ sin.(k[1] .* s))[iA]; (cos.(k[2] .* s) .+ β .* sin.(k[2] .* s))[iB]]
        imposed = [x[iA] .< 4; x[iB] .> n - 5]; free = .!imposed
        v = K[free, free] \ -(K[free, imposed] * u[imposed])
        maximum(abs, v .- u[free]) / maximum(abs, u)
    end for pointsPerWavelength in (16, 32))
    check("Nitsche bar OPT5, 32 points/wavelength", errors[32])
    checkOrder("Nitsche bar OPT5", order(errors[16], errors[32]), 4)
end
end
