# (a) SH or P-SV only (no y dependence, periodic in y); (b) thickness of the plate; (c) cut gaps. Growth per step.   growPML2.jl
include("layers.jl"); include("layerMarch.jl"); using Random; F, H = marchFunctions("OPT3", Float64; degree=2), halfFunctions(Float64)
function test(nm, n, pml, zmax; lam=1.0, mu=1.0, comp=1:3, per=true, gaps=Dict{Int,Any}(), aniso=Dict{Int,Any}(), special=[1, n[3]], ST=3000)
    c = 0.09 / (lam + 2mu); mods = [fill(1.0, n), fill(lam * c, n), fill(mu * c, n)]; Random.seed!(1); u0 = zeros(n..., 3); for q in comp; v = randn(n[1], 1, n[3]); u0[:, :, :, q] .= per ? v : randn(n); end
    r = Base.invokelatest(layerMarch, F, H, mods, ST; P=(0, 0, 0, 0), special, init=(u0, u0), pml, zmax, report=ST ÷ 30, gaps, aniso, periodicXY=per); a = r.amps; m = length(a); @printf("%-46s zmax %.3f: max|u| %.1e %.1e %.1e, growth per step %.1e\n", nm, zmax, a[m÷3], a[2m÷3], a[end], log(a[end] / a[2m÷3]) / (ST / 3)); flush(stdout)
end
for nz in (6, 12, 24); test("SH, nz $nz", (26, 4, nz), (8, 0), 0.3; comp=2:2); test("P-SV, nz $nz", (26, 4, nz), (8, 0), 0.3; comp=[1, 3]); test("P-SV lam 0, nz $nz", (26, 4, nz), (8, 0), 0.3; comp=[1, 3], lam=0.0); end
test("P-SV, nz 24, zmax/10", (26, 4, 24), (8, 0), 0.03; comp=[1, 3])
c = 0.09 / 3; q = [j <= 60 ? (1.0, 0.6, 0.6) : (0.8, 0.35, 0.35) for j in 1:100]; g, d = backus(q); sc = (1.0, c, c); G = Dict{Int,Any}(12 => g .* sc); An = Dict{Int,Any}(12 => scaleRest(d, sc))
for (nm, cc) in (("SH", 2:2), ("P-SV", [1, 3])); test("$nm, cut gap", (26, 4, 24), (8, 0), 0.3; comp=cc, gaps=G, aniso=An, special=[1, 12, 13, 24]); test("$nm, cut gap, zmax/10", (26, 4, 24), (8, 0), 0.03; comp=cc, gaps=G, aniso=An, special=[1, 12, 13, 24]); end
