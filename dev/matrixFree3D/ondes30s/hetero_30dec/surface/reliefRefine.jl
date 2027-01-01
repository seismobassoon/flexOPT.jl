# Seafloor relief: grid refinement (no reference exists for a relief). Same Earth (smooth hill or steep step, 4.5 km high, crust to 7 km below the floor, mantle, water to sea level) on h = 5, 10/3, 2.5 km; point force at depth, seafloor motion and
# error against the finest grid, T >= 15 s.   reliefRefine.jl     Model: uniform mantle 8.08/4.49 km/s, crust 6.6/3.7 km/s, no sediment, water 1.5 km/s; not PREM.
ARGS_ = copy(ARGS); empty!(ARGS); push!(ARGS, "none"); src = read(joinpath(@__DIR__, "stabRelief.jl"), String); include_string(Main, replace(src[1:findfirst("const h = 5.0", src)[1]-1]), joinpath(@__DIR__, "stabRelief.jl")); using LinearAlgebra
const rho0 = 3.3; el(r, a, b) = (r, r * (a^2 - 2b^2), r * b^2); const LX, LY, LZ = 300.0, 240.0, 180.0; ricker(t, T) = (a = (pi * (t - 1.5T) / T)^2; (1 - 2a) * exp(-a))
floorz(kind, x, y) = kind == :hill ? -5.0 + 4.0 * exp(-(x^2 + y^2) / 2 / 25^2) : kind == :step ? -5.0 + 4.0 / (1 + exp(-(30 - hypot(x, y)) / 1.5)) : -5.0      # km; sea level 0
function run(kind, h; T=20.0, tmax=110.0, crustOn=true)
    dt = 0.3h / 8.2; sc = (1 / rho0, dt^2 / h^2 / rho0, dt^2 / h^2 / rho0); cr, ma = el(2.9, 6.6, 3.7) .* sc, el(3.38, 8.08, 4.49) .* sc; nx, ny = round(Int, LX / h) + 1, round(Int, LY / h) + 1; ic, jc = (nx + 1) ÷ 2, (ny + 1) ÷ 2; kb = round(Int, (LZ - 15) / h) + 1; nz = kb + ceil(Int, 15 / h); z0 = -LZ
    F0(x, y) = floorz(kind, x, y); zs = [(F0((i - ic) * h, (j - jc) * h) - z0) / h + 1 for i in 1:nx, j in 1:ny]; mat(i, j, z) = (zk = (z - 1) * h + z0; zk > F0((i - ic) * h, (j - jc) * h) - 7 ? cr : ma)
    s = seaLoads(-(zs .- 1) .* h .- z0, zeros(nx, ny); dt, h, rho0); RL = relief(zs, mat, kb, nz; theta=0.1, per=(true, true), s.load, s.osc); md = [[ma[v] for i in 1:nx, j in 1:ny, k in 1:nz] for v in 1:3]; ST = ceil(Int, tmax / dt)
    ks = round(Int, (LZ - 60) / h) + 1; A = dt^2 / (rho0 * h^3) * 1e3; vals = [ricker((q - 3 + k) * dt, T) for q in 1:ST, k in 1:3]; pts = [(0, 0), (20, 0), (30, 0), (40, 20), (80, 0)]; rc = CartesianIndex{3}[]; wt = Float64[]
    for (x, y) in pts; i, j = ic + round(Int, x / h), jc + round(Int, y / h); l, f, _, _ = RL.sea[i, j]; push!(rc, CartesianIndex(i, j, kb + l - 1), CartesianIndex(i, j, kb + l)); push!(wt, f); end
    r = Base.invokelatest(layerMarch, F, H, md, ST; special=[1, kb], relief=RL, backend=B, P=(0, 0, 0, 0), periodicXY=true, source=(nodes=[CartesianIndex(ic - round(Int, 40 / h), jc, ks) => (0.5A, 0.3A, A)], values=vals), receivers=rc); tr = [(1 - wt[p]) .* Float64.(r.traces[c, 2p-1, :]) .+ wt[p] .* Float64.(r.traces[c, 2p, :]) for c in 1:3, p in eachindex(pts)]
    t = 0:0.5:tmax-1; at(x, s) = (q = s / dt; n = floor(Int, q); f = q - n; g(m) = 1 <= m <= ST ? x[m] : 0.0; g(n) * (1 - f) + g(n + 1) * f); [at(tr[c, p], s) for s in t, c in 1:3, p in eachindex(pts)], r.seconds, nx * ny * nz / 1e6
end
if ARGS_ == ["run"]; println("model: uniform mantle, 7 km crust, water; T = 20 s Ricker; sides periodic (identical in all runs)"); out = Dict()
    for kind in (:flat, :hill, :step), h in (10 / 3 * 3 / 2, 10 / 3, 2.5); out[kind, h] = run(kind, h); end; hs = (5.0, 10 / 3, 2.5)
    for kind in (:flat, :hill, :step); f = out[kind, 2.5][1]; for h in hs[1:2]; a = out[kind, h][1]; @printf("%-5s h %.2f against 2.50 km: rms error Z %.2f %%, X %.2f %%, Y %.2f %% (5 seafloor points; %.1f M nodes, %.0f s)\n", kind, h, (100norm(a[:, c, :] - f[:, c, :]) / norm(f[:, c, :]) for c in (3, 1, 2))..., out[kind, h][3], out[kind, h][2]); end; end
    for kind in (:hill, :step), h in hs; d = out[kind, h][1] - out[:flat, h][1]; f = out[kind, 2.5][1] - out[:flat, 2.5][1]; @printf("effect of the %-5s (minus flat) h %.2f: %.1f %% of the trace; error of the effect %.1f %%\n", kind, h, 100norm(d) / norm(out[:flat, h][1]), 100norm(d - f) / norm(f)); end
end
