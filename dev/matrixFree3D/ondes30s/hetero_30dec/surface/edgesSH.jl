# Same section and same layers as edgesPSV.jl, in SH: error made by the edges in the ScS window (920-1150 s, T >= 30 s), % of the ScS trace, against a box so wide that nothing returns. PREM filled (no ocean), elastic, flattened, 14 km.   edgesSH.jl
src = read(joinpath(@__DIR__, "box30.jl"), String); empty!(ARGS); push!(ARGS, "14"); ENV["CMB"] = "1"; src = replace(src[1:findfirst("F, H = march", src)[1]-1], "(get(ENV, \"CMB\", \"0\") == \"1\" ? 0.0 : f(:lam))" => "f(:lam)", "ny = 2ceil(Int, half / h) + 1" => "ny = 5", "nx = ceil(Int, (xmax + 2pad) / h)" => "nx = 5")
include_string(Main, src, joinpath(@__DIR__, "box30.jl")); F, H = marchFunctions("OPT3", Float32; degree=2), halfFunctions(Float32); using LinearAlgebra
T = parse(Float64, get(ENV, "T", "1200")); steps = ceil(Int, T / dt); vals = [ricker((s - 3 + k) * dt, 1 / 40, 80.0) for s in 1:steps, k in 1:3]; kz = nz - round(Int, ref.zf / h); A = 1e3 * dt^2 / (rho0 * h^3)
function run(pad, L, zr, (al, m); sponge=false)
    ix = ceil(Int, pad / h); nx = ceil(Int, xmax / h) + 2ix; md = [[node[k][v] * sc[v] for i in 1:nx, j in 1:5, k in 1:nz] for v in 1:3]; np = round(Int, L / h); recs = [CartesianIndex(ix + round(Int, d * pi / 180 * R / h), 3, nz) for d in ref.deg]
    r = Base.invokelatest(layerMarch, F, H, md, steps; gaps, aniso, special, backend=KAM, P=sponge ? (np, 0, 0, 0) : (0, 0, 0, 0), damping=0.15dt, pml=sponge ? (0, 0) : (np, 0), zmax=zr * dt, shift=al * dt, mix=m, periodicXY=true, source=(nodes=[CartesianIndex(ix, j, kz) => (0.0, A, 0.0) for j in 1:5], values=vals), receivers=recs)
    Float64.(r.traces), r.seconds, nx
end
t = (1:steps) .* dt; fr = 0:1/(4T):1/20; hf = [f < 1 / 30 ? 1.0 : f < 1 / 24 ? cos((f * 30 - 1) / 0.25 * pi / 2)^2 : 0.0 for f in fr]; E = [cis(-2pi * f * s) for s in t, f in fr]; lp(x) = 2 .* real.(conj.(E) * (hf .* (transpose(E) * x))) .* (fr[2] * dt)
filt(tr) = [lp(tr[c, j, :]) for c in (2,), j in 1:4]; fw = joinpath(@__DIR__, "outputs", "edgesSH_wide_T$(round(Int, T)).jls"); (isfile(fw) || serialize(fw, run(15000.0, 14.0, 0.0, (0.0, 0.0)))); x, s0, n0 = deserialize(fw); ref0 = filt(x);     # the wide box is kept
w = findall(s -> 920 < s < 1150, t); v = findall(s -> 400 < s < 920, t)
for (al, m) in ((0.0, 0.0), (0.05, 0.0), (0.0, 0.001), (0.05, 0.001), (0.05, 0.003), (0.02, 0.001), (0.02, 0.003), (0.01, 0.001))
    y, s1, n1 = run(700.0, 600.0, 0.8, (al, m)); f = filt(y); q(W) = [100norm(f[1, j][W] - ref0[1, j][W]) / norm(ref0[1, j][W]) for j in 1:4]
    @printf("PML 600 km, zeta 0.8, alpha %.2f 1/s, mix %.3f: ScS window %s %%, 400-920 s %s %% (8, 12, 16, 20 deg; %.0f s)\n", al, m, join((@sprintf("%5.2f", x) for x in q(w)), " "), join((@sprintf("%5.2f", x) for x in q(v)), " "), s1); flush(stdout)
end
