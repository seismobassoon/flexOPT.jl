# Small uniform boxes, Float64, CPU: which part of the PML grows? growth per step over the last third.   growPML.jl
include("layers.jl"); include("layerMarch.jl"); using Random; F, H = marchFunctions("OPT3", Float64; degree=2), halfFunctions(Float64); const ST = 3000
function test(nm, n, pml, zmax; lam=1.0, special=Int[], mu=1.0, gaps=Dict(), aniso=Dict())
    c = 0.09 / (lam + 2mu); mods = [fill(1.0, n), fill(lam * c, n), fill(mu * c, n)]; Random.seed!(1); u0 = randn(n..., 3)
    r = Base.invokelatest(layerMarch, F, H, mods, ST; P=(0, 0, 0, 0), special, init=(u0, u0), pml, zmax, report=ST ÷ 30, gaps, aniso); a = r.amps; m = length(a); @printf("%-46s zmax %.3f: max|u| %.1e %.1e %.1e, growth per step %.1e\n", nm, zmax, a[m÷3], a[2m÷3], a[end], log(a[end] / a[2m÷3]) / (ST / 3)); flush(stdout)
end
n = (26, 24, 12)
for z in (0.3,), (nm, p, sp, lam) in (("x layer, lam 0", (8, 0), [1, 12], 0.0), ("y layer", (0, 8), [1, 12], 1.0), ("x layer, free z", (8, 0), [1, 12], 1.0), ("x and y, free z", (8, 8), [1, 12], 1.0), ("x and y, free z, lam 0", (8, 8), [1, 12], 0.0)); test(nm, n, p, z; special=sp, lam); end
