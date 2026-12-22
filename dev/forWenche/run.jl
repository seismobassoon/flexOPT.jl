# dev/forWenche/run.jl -- SGTs from the filter, then voxel-integrated kernels A on the fly
#
#   julia --project=. -t auto dev/forWenche/run.jl w0 --config=my_config.jl         plan + solver matrices
#   julia --project=. -t auto dev/forWenche/run.jl w1 --config=my_config.jl         all the SGTs
#   julia --project=. -t auto dev/forWenche/run.jl w1 --config=my_config.jl --job=3 only the 3rd disk listed by w0
#   julia --project=. -t auto dev/forWenche/run.jl w2 --config=my_config.jl         A, all events
#   julia --project=. -t auto dev/forWenche/run.jl w2 --config=my_config.jl --job=3 only the 3rd event
#   julia --project=. -t auto dev/forWenche/run.jl w3                               test against brute force
# See README.md and the memos.
include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))
weArgs = @isdefined(DEV_ARGS) ? DEV_ARGS : ARGS
weOpt(name, default) = (i = findfirst(startswith("--$name="), weArgs); isnothing(i) ? default : split(weArgs[i], "="; limit=2)[2])
weStep = isempty(weArgs) || startswith(weArgs[1], "--") ? "w0" : weArgs[1]
weStep in ("w0", "w1", "w2", "w3") || error("unknown step $weStep")
DEV = (step=weStep, steps=[weStep], cases=String[], redo=Set{String}(), full=false, reload=false)
DEV_OUTPUT_DIR[] = joinpath(@__DIR__, "outputs"); DEV_STEP[] = weStep
weJob = parse(Int, weOpt("job", "0"))
CFG = include(abspath(weOpt("config", joinpath(@__DIR__, weStep == "w3" ? "config_test.jl" : "config_example.jl"))))
include(joinpath(@__DIR__, "stages", "env.jl"))
@time include(joinpath(@__DIR__, "stages", Dict("w0" => "w0_plan.jl", "w1" => "w1_sgt.jl", "w2" => "w2_A.jl", "w3" => "w3_test.jl")[weStep]))
