# Why three components grow: small uniform block (free top and bottom), three components, layers on x only or on x and y, from noise. Growth per step from the second half.   corner3c.jl [steps]
include("layers.jl"); include("layerMarch.jl"); using Random, Printf
F, H = marchFunctions("OPT3", Float64; degree=2), halfFunctions(Float64); const ST = parse(Int, get(ARGS, 1, "3000")); const h = 14.0; const dt = 0.167
function one_(nz, L, z, al, mx, both; n=2L + 10, noY=false, init=(1, 2, 3), nu=0.25)
    Random.seed!(1); b = 4.5; a2 = b^2 * 2 * (1 - nu) / (1 - 2nu); sc = dt^2 / h^2; md = [fill(v, n, n, nz) for v in (1.0, sc * (a2 - 2b^2), sc * b^2)]; u0 = zeros(n, n, nz, 3); for c in init; u0[:, :, :, c] .= randn(n, n, nz); end
    r = Base.invokelatest(layerMarch, F, H, md, ST; special=[1, nz], backend=KA.CPU(), P=(0, 0, 0, 0), init=(u0, u0), pml=(L, both ? L : 0), zmax=z, shift=al, mix=mx, report=ST ÷ 10); a = r.amps; (log(a[end] / a[5]) / (ST / 2), a)
end
cs = [(nm, nz, z, al, mx, bo) for nz in (12, 40) for (nm, z, al, mx, bo) in (("x only, plain", 0.267, 0.0, 0.0, false), ("x only, shift+mix", 0.267, 0.00835, 0.003, false), ("x and y, shift", 0.267, 0.00835, 0.0, true), ("x and y, shift x 6 + mix", 0.267, 0.05, 0.003, true), ("x and y, shift+mix", 0.267, 0.00835, 0.003, true), ("x and y, shift+mix, zeta/4", 0.067, 0.00835, 0.003, true))]
if abspath(PROGRAM_FILE) == @__FILE__
    for (nm, nz, z, al, mx, bo) in cs; g, a = one_(nz, 8, z, al, mx, bo); @printf("%2d planes, %-28s growth %+.1e per step; max|u| %s\n", nz, nm, g, join((@sprintf("%.1e", x) for x in a), " ")); flush(stdout); end
end
