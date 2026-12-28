# Complete chain in the time domain: recipe -> numerical operator on a grid -> time marching -> seismogram.
# 1-D elastic bar, point force, Ricker wavelet; the exact seismogram is u = F/(2ρc) S(t - |x|/c), S' = Ricker.
# Raw traces are compared, without any normalisation. Units: Δx = c = ρ = 1.
let pointsPerWavelength = 16, dt = 0.1, distances = (20, 60)
    itpl = (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1)
    parameters = Dict{String,Any}("famousEquationType" => "1DsismoTime", "Δ" => (1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1,
        "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => 2, "variationalForm" => :weak,
        "taylor_inverse_mode" => :weak_operator_optimized, "fieldItpl" => itpl, "materItpl" => itpl,
        "recipe_backend" => KernelAbstractions.CPU())
    f0 = 1 / pointsPerWavelength; t0 = 1.5 / f0
    ricker(t) = (a = (π * f0 * (t - t0))^2; (1 - 2a) * exp(-a))
    integral(t) = (t - t0) * exp(-(π * f0 * (t - t0))^2)
    duration = t0 + maximum(distances) + 1.2 / f0
    x = collect(-120.0:120.0); nx = length(x)                 # long enough: nothing comes back from the ends
    weights = exp.(-x .^ 2 ./ 2) .* (abs.(x) .<= 3); weights ./= sum(weights)
    steps = ceil(Int, duration / dt)
    run = redirect_stdout(devnull) do
        recipe1D = makeOPTsemiSymbolic(parameters)
        models = [ones(nx), fill(dt^2, nx)]                   # ρ and μ (Δt/Δx)² on the grid Δ = 1
        marching = recipe1D["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
        family = (models=models, modelPoints=getModelPoints(models[1], 3, marching), Δ=(1.0, 1.0), modelName="march1D")
        system = prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe1D, "modelFam" => family,
            "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing, "boundaryConditions" => nothing,
            "representation" => "matrixfree"))["numOperators"])
        past = system.timePointsUsedForOneStep - 1
        source = zeros(system.NforcePoints, system.NForceField, steps + past)
        for i in eachindex(x)
            source[i, 1, :] .= weights[i] .* dt^2 .* ricker.(((1-past):steps) .* dt)
        end
        propagateLinearSystem(system, steps, dt; sourceFull=source, output_stride=2, blowup_limit=1e8, solver_name="march1D", scheme=:direct)
    end
    @test !run.stopped_early
    for distance in distances
        i = findfirst(==(Float64(distance)), x)
        exactTrace = [sum(weights[j] * integral(t - abs(x[i] - x[j])) for j in eachindex(x)) / 2 for t in run.times]
        check("seismogram OPT3 at $distance Δx", norm(Float64.(run.history[i, 1, :]) .- exactTrace) / norm(exactTrace))
    end
end
