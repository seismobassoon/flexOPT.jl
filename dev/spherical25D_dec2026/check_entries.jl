# dev/spherical25D_dec2026/check_entries.jl -- load the draft 2.5-D entries, print them, build one OPT3 recipe.
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(flexopt_root, "dev", "cutCells", "env.jl"))
include(joinpath(@__DIR__, "lib", "spherical25DEquations.jl"))
for n in ("2p5DsphericalElasticTimeSingleForce_m0", "2p5DsphericalElasticFreqMomentTensor_m2",
          "2p5DsphericalAnelasticFreqSingleForce_m1", "2p5DsphericalViscoelasticTimeMomentTensor_m1", "2p5DsphericalAcousticTime_m1")
    e, ext = flexOPT.famousEquations(n)
    println("\n== ", n, ": fields ", e.fields, ", materials ", e.vars, ", sources ", ext.fields)
    for (k, ex) in enumerate(e.exprs); println("  residual $k: ", ex); end
end
ENV["FLEXOPT_CPU_RECIPE"] = "1"
base = Dict{String,Any}("Δ" => (1.0, 1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1,
    "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => 2,
    "variationalForm" => :weak, "taylor_inverse_mode" => :weak_operator_optimized,
    "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1))
for n in ("2p5DsphericalElasticTimeSingleForce_m1",)
    tt = @elapsed cachedRecipe(merge(base, Dict{String,Any}("famousEquationType" => n)), "sph25D_" * n * "_OPT3")
    println("OPT3 recipe ", n, ": ", round(tt, digits = 1), " s")
end
