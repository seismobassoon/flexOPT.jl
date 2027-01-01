# Growth of the box with free surfaces at the top AND at the CMB (true lambda, flattened PREM, SH + P-SV noise from a random start, no sponge). stabCMB.jl steps
src = read(joinpath(@__DIR__, "box30.jl"), String); empty!(ARGS); push!(ARGS, "14"); ENV["CMB"] = "1"
src = replace(src[1:findfirst("F, H = march", src)[1]-1], "nx = ceil(Int, (xmax + 2pad) / h)" => "nx = 40", "ny = 2ceil(Int, half / h) + 1" => "ny = 32", "(get(ENV, \"CMB\", \"0\") == \"1\" ? 0.0 : f(:lam))" => "f(:lam)")
include_string(Main, src, joinpath(@__DIR__, "box30.jl")); F, H = marchFunctions("OPT3", Float32; degree=2), halfFunctions(Float32)
using Random; Random.seed!(1); u0 = randn(Float32, nx, ny, nz, 3); r = Base.invokelatest(layerMarch, F, H, mods, 10000; gaps, aniso, special, backend=KAM, P=(0, 0, 0, 0), init=(u0, u0), periodicXY=true, report=1000)
@printf("%d x %d x %d, 10000 steps, %.0f s: max|u| every 1000 steps: %s\n", nx, ny, nz, r.seconds, join((@sprintf("%.2f", a) for a in r.amps), " "))
