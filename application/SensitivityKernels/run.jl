# application/SensitivityKernels/run.jl -- finite-frequency sensitivity kernels in a 1-D Earth from strain Green's tensors (20 source-side, 10 station-side)
#
# From the repository root (on a cluster: inside srun / sbatch, never on the login node):
#   julia -t 4 --project=. application/SensitivityKernels/run.jl check                      # reciprocity, lateral scatterers, perturbed Earths
#   julia -t 4 --project=. application/SensitivityKernels/run.jl delay comp=T distance=60 azimuth=37 depth=150 t1=1040 t2=1170 period=50
#   julia -t 4 --project=. application/SensitivityKernels/run.jl waveforms data=application/SensitivityKernels/example events=1 period=50
# Options and file formats: README.md. Outputs: application/SensitivityKernels/outputs/<task>/ (or out=folder)

isdefined(Main, :systemsOf) || include(joinpath(@__DIR__, "env.jl"))
FLEXOPT_MODULES = Symbol[]                      # src/ is loaded by env.jl; the bootstrap only brings appArgs and appOutputDir
include(joinpath(@__DIR__, "..", "common", "appBootstrap.jl"))
include(joinpath(@__DIR__, "tasks.jl"))
include(joinpath(@__DIR__, "check.jl"))
SENS_ARGS = appArgs(@isdefined(APP_ARGS) ? APP_ARGS : ARGS; out="", period=50.0, model="prem", h=10.0, cell=5.0,
    lat=10.0, lon=140.0, depth=150.0, M=[0.3, 0.5, -0.8, 0.4, -0.6, 0.7], distance=60.0, azimuth=37.0, comp="T", t1=1040.0, t2=1170.0,
    data=joinpath(@__DIR__, "example"), events="all", every=6.0, part="all")
let task = isempty(SENS_ARGS.positional) ? "check" : SENS_ARGS.positional[1]
    haskey(Dict("check" => 1, "delay" => 1, "waveforms" => 1), task) || error("unknown task $task: check, delay or waveforms")
    println("SensitivityKernels: task=$task"); out = SENS_ARGS.out == "" ? appOutputDir(@__DIR__, task) : mkpath(SENS_ARGS.out)
    task == "check" ? taskCheck(SENS_ARGS) : task == "delay" ? taskDelay(SENS_ARGS, out) : taskWaveforms(SENS_ARGS, out)
end
