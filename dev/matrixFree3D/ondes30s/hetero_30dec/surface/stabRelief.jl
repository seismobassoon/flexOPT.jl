# 3-D march with the relief operator (relief.jl).   stabRelief.jl check | stab [steps]     ENV CPU=1: Float64 on the CPU
include("layers.jl"); include("layerMarch.jl"); include("relief.jl"); using Random, Printf, Metal
const cpu = get(ENV, "CPU", "0") == "1"; const TT = cpu ? Float64 : Float32; const B = cpu ? KA.CPU() : Metal.MetalBackend(); F, H = marchFunctions("OPT3", TT; degree=2), halfFunctions(TT); const h = 5.0; const dt = 0.3h / 8.2; const rho0 = 3.3; const sc = (1 / rho0, dt^2 / h^2 / rho0, dt^2 / h^2 / rho0)
el(r, a, b) = (r, r * (a^2 - 2b^2), r * b^2); const crust, mantle = el(2.9, 6.6, 3.7) .* sc, el(3.38, 8.08, 4.49) .* sc
"zs: floor in planes; crust 7 km below the floor, then mantle; sea level = plane top (km above: water)"
function go(zs, kb, nz, ST; sea=0.0, hs=0.0, per=(true, true), draped=true, kw...)
    nx, ny = size(zs); at_(i, j) = zs[per[1] ? mod1(round(Int, i), nx) : clamp(round(Int, i), 1, nx), per[2] ? mod1(round(Int, j), ny) : clamp(round(Int, j), 1, ny)]; mat(i, j, z) = draped && z < at_(i, j) - 1.4 ? mantle : crust
    s = sea > 0 ? seaLoads(max.(0.0, (sea .- zs) .* h .- hs), fill(hs, nx, ny); dt, h, rho0) : (load=nothing, osc=nothing, skin=nothing); RL = relief(zs, mat, kb, nz; theta=0.1, per, s.load, s.osc, s.skin); mods = [[(k >= kb && !draped ? crust : mantle)[v] for i in 1:nx, j in 1:ny, k in 1:nz] for v in 1:3]
    r = Base.invokelatest(layerMarch, F, H, mods, ST; special=[1, kb], relief=RL, backend=B, P=(0, 0, 0, 0), periodicXY=all(per), kw...); r, RL, mods
end
if ARGS[1] == "check"                                                # flat floor on plane 9: relief operator against the ordinary free surface, same start, homogeneous
    n, nz = (12, 10), 12; Random.seed!(1); u0 = randn(TT, n..., nz, 3); u0[:, :, 10:12, :] .= 0; ST = 40; r, _, _ = go(fill(9.0, n...), 6, nz, ST; draped=false, init=(u0, u0), keepField=true); md = [[(k >= 6 ? crust : mantle)[v] for i in 1:n[1], j in 1:n[2], k in 1:9] for v in 1:3]
    g = Dict(k => (k >= 6 ? crust : mantle) for k in 1:8); q = Base.invokelatest(layerMarch, F, H, md, ST; special=[1, 6, 9], gaps=Dict(6 => crust), backend=B, P=(0, 0, 0, 0), periodicXY=true, init=(u0[:, :, 1:9, :], u0[:, :, 1:9, :]), keepField=true)
    a, b = Float64.(r.field[:, :, 1:9, :]), Float64.(q.field); @printf("flat floor on a plane, relief / ordinary surface after %d steps from noise: difference %.1e (largest) of %.2f; empty planes %.1e\n", ST, maximum(abs, a - b), maximum(abs, b), maximum(abs, r.field[:, :, 10:12, :]))
elseif ARGS[1] == "pml"                                               # relief on an ellipsoid-like slope (0.39 cell each way), layers on the four sides, water and sediment, from noise. SHIFT 0.05 1/s, zeta 1.6 1/s, mix 0.003
    ST = parse(Int, get(ARGS, 2, "10000")); L = 8; nx, ny, nz, kb = 56, 50, 30, 20
    for (nm, zf) in (("slope of an ellipsoid alone", (i, j) -> 25 + 0.39 * (2i / nx - 1)), ("slope + random over 3.9 cells", (i, j) -> 25 + 0.39 * (2i / nx - 1) + 3.9 * (rand() - 0.5)), ("slope + cliff of 3.5 cells", (i, j) -> 25 + 0.39 * (2i / nx - 1) + (abs(i - 28) < 5 && abs(j - 25) < 5 ? 3.5 : 0.0)))
        Random.seed!(3); zs = taper([zf(i, j) for i in 1:nx, j in 1:ny], (L, L), 6); u0 = randn(TT, nx, ny, nz, 3); r, _, _ = go(zs, kb, nz, ST; sea=30.0, hs=0.5, per=(false, false), pml=(L, L), zmax=1.6dt, shift=0.05dt, mix=0.003, init=(u0, u0), report=ST ÷ 10)
        @printf("%-30s matched layers %d nodes, %d steps, 3 components: max|u| %s\n", nm, L, ST, join((@sprintf("%.1e", x) for x in r.amps), " ")); flush(stdout); end
else
    ST = parse(Int, get(ARGS, 2, "10000")); nx, ny, nz, kb = 24, 20, 30, 20
    for (nm, zf, kw) in (("random, 3.9 cells", (i, j) -> 25 + 3.9rand(), (;)), ("random + water, sediment", (i, j) -> 25 + 3.9rand(), (sea=30.0, hs=0.5)), ("cliffs of 3.5 cells + water", (i, j) -> i in 6:14 && j in 5:12 ? 28.7 : 25.2, (sea=30.0, hs=0.3)), ("ridge with half-cell steps", (i, j) -> 25.3 + 0.5min(6, abs(i - 12) ÷ 2), (;)))
        Random.seed!(3); zs = [zf(i, j) for i in 1:nx, j in 1:ny]; u0 = randn(TT, nx, ny, nz, 3); r, RL, _ = go(zs, kb, nz, ST; init=(u0, u0), report=ST ÷ 10, kw...); @printf("%-28s %d steps, 3 components, %d tied nodes: max|u| %s\n", nm, ST, count(>(0), RL.ext), join((@sprintf("%.2f", x) for x in r.amps), " ")); flush(stdout); end
end
