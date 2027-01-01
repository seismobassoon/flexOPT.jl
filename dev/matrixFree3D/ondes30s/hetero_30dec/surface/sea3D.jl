# 3-D body waves under a sea: no water / mass load / oscillator, flat seafloor (4.5 km) and a ridge (2.5 km of water at the top), same solid in the three runs.
# h = 5 km, point force at 200 km depth, Ricker of peak period 15 s, seafloor receivers along x (Z, R = x, T = y).   sea3D.jl [stab | cost]
# Water effects are differences between runs with the same oceanic crust (0.5 km sediment, 7 km crust, uniform mantle), not against PREM.
include("layers.jl"); include("layerMarch.jl"); using Metal, Serialization; const KAM = Metal.MetalBackend()
md(r, a, b) = (r, r * (a^2 - 2b^2), r * b^2); const mantle, sed, oc = md(3.38, 8.08, 4.49), md(1.9, 1.9, 0.5), md(2.9, 6.6, 3.7); const h, rho0, top = 5.0, 3.38, 4.5; dt = 0.3h / 8.2; const sc = (1 / rho0, dt^2 / h^2 / rho0, dt^2 / h^2 / rho0)
stab = "stab" in ARGS; cost = "cost" in ARGS; P0 = parse(Float64, get(ENV, "P0", "0.08")); println("oscillator resonance with nominal slowness p0 = $P0 s/km (ENV P0; 0 = vertical)"); nx, ny, nz = stab ? (48, 40, 24) : (170, 150, 66)
Hflat = fill(4.5, nx, ny); Hridge = [4.5 - 2exp(-((i - 0.55nx)^2 + 0.3(j - 0.5ny)^2) * h^2 / (2 * 25.0^2)) for i in 1:nx, j in 1:ny]
at(H, z) = -z < H + 0.5 ? sed : -z < H + 7.5 ? oc : mantle; z(k) = -top + (k - nz) * h
function solid(H)
    mods = [[(k == nz ? sed : at(H[i, j], z(k)))[v] * sc[v] for i in 1:nx, j in 1:ny, k in 1:nz] for v in 1:3]; gaps = Dict{Int,Any}(); aniso = Dict{Int,Any}()
    for k in nz-2:nz-1; G = [(zt = k == nz - 1 ? -H[i, j] : z(k + 1); backus([at(H[i, j], z(k) + (zt - z(k)) * (q - 0.5) / 400) for q in 1:400], (zt - z(k)) / h)) for i in 1:nx, j in 1:ny]
        gaps[k] = ntuple(v -> [g[1][v] * sc[v] for g in G], 3); D = [scaleRest(g[2], sc) for g in G]; aniso[k] = ntuple(v -> [d[v] for d in D], 12); end
    mods, gaps, aniso, [nz - 2, nz - 1, nz]
end
F, H_ = marchFunctions("OPT3", Float32; degree=2), halfFunctions(Float32); steps = cost ? 600 : stab ? 10000 : ceil(Int, 230 / dt); vals = [ricker((s - 3 + k) * dt, 1 / 15, 30.0) for s in 1:steps, k in 1:3]
sx, sy = 45, ny ÷ 2; dist = 0:50:400; recs = [CartesianIndex(sx + round(Int, d / h), sy, nz) for d in dist if sx + d / h <= nx - 28]; src = stab ? (nodes=[CartesianIndex(20, 20, 12) => (1.0, 0.5, 0.7)], values=vals) : (nodes=[CartesianIndex(sx, sy, nz - 39) => (1.0, 0.5, 0.7)], values=vals)
out = Dict{Any,Any}()
for (nm, H) in (("flat", Hflat), ("ridge", Hridge)); mods, gaps, aniso, special = solid(H); @printf("%s: water %.1f to %.1f km, top gap %.2f to %.2f h\n", nm, extrema(H)..., extrema((-(H .- top) .+ h) ./ h)...)
    for m in (cost ? (:none, :osc, :mass, :none2, :osc, :mass, :none2, :osc, :mass) : (:none, :mass, :osc, :none2)); m == :none2 && stab && continue; load, osc = water(m == :none2 ? :none : m, H; dt, h, rho0, p0=P0)
        r = Base.invokelatest(layerMarch, F, H_, mods, steps; gaps, aniso, special, load, osc, backend=KAM, P=stab ? (0, 0, 0, 0) : (25, 25, 25, 0), damping=0.15dt, source=src, receivers=stab ? CartesianIndex{3}[] : recs, report=steps ÷ 10, periodicXY=stab)
        out[(nm, m)] = r.traces; @printf("  %-6s %.2f ms/step%s\n", m == :none2 ? "none (again)" : m, 1e3r.seconds / (steps - 5), stab ? ", max|u| every 1000 steps: " * join((@sprintf("%.1e", a) for a in r.amps), " ") : ""); flush(stdout); end
    (stab || cost) && continue
    a = Float64.(out[(nm, :none)]); lag(x, y) = (c = [sum(x[max(1, 1 + n):min(end, end + n)] .* y[max(1, 1 - n):min(end, end - n)]) for n in -20:20]; q = clamp(argmax(c), 2, 40); (q - 21 + 0.5 * (c[q-1] - c[q+1]) / (c[q-1] - 2c[q] + c[q+1])) * dt)
    for (j, I) in enumerate(recs), (c, C) in ((3, "Z"), (1, "R"), (2, "T")); norm(a[c, j, :]) < 1e-3 * norm(a[:, j, :]) && continue; @printf("  %3d km %s:", (I[1] - sx) * h, C)
        o = Float64.(out[(nm, :osc)])[c, j, :]; for m in (:mass, :osc); x = Float64.(out[(nm, m)])[c, j, :]; @printf("  %s - none %5.1f %% (%+.2f s)", m, 100norm(x - a[c, j, :]) / norm(a[c, j, :]), lag(x, a[c, j, :])); end; y = Float64.(out[(nm, :mass)])[c, j, :]; @printf("  mass - osc %5.1f %%\n", 100norm(y - o) / norm(o)); end
end
(stab || cost) || serialize(joinpath(@__DIR__, "outputs", "sea3D.jls"), (; out, dt, recs, sx, h, p0=P0))
