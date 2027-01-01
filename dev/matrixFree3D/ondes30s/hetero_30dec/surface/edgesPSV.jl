# Edges in P-SV: x, z section of the 14 km box down to the CMB (periodic in y), true lambda, free surface at the top AND at the CMB (no liquid core: a test of the edges, not of the Earth), against a box so wide that nothing returns.
# Line force (1, 0, 1) at 138.6 km, Ricker 40 s, traces at 8, 12, 16, 20 deg low-passed at 30 s. ENV T (s).   edgesPSV.jl
src = read(joinpath(@__DIR__, "box30.jl"), String); empty!(ARGS); push!(ARGS, "14"); ENV["CMB"] = "1"; src = replace(src[1:findfirst("F, H = march", src)[1]-1], "(get(ENV, \"CMB\", \"0\") == \"1\" ? 0.0 : f(:lam))" => "f(:lam)", "ny = 2ceil(Int, half / h) + 1" => "ny = 5", "nx = ceil(Int, (xmax + 2pad) / h)" => "nx = 5")
include_string(Main, src, joinpath(@__DIR__, "box30.jl")); F, H = marchFunctions("OPT3", Float32; degree=2), halfFunctions(Float32); using LinearAlgebra
T = parse(Float64, get(ENV, "T", "1200")); steps = ceil(Int, T / dt); vals = [ricker((s - 3 + k) * dt, 1 / 40, 80.0) for s in 1:steps, k in 1:3]; kz = nz - round(Int, ref.zf / h); A = 1e3 * dt^2 / (rho0 * h^3)
function run(pad, L, zr, (al, m); sponge=false)
    ix = ceil(Int, pad / h); nx = ceil(Int, xmax / h) + 2ix; md = [[node[k][v] * sc[v] for i in 1:nx, j in 1:5, k in 1:nz] for v in 1:3]; np = round(Int, L / h); recs = [CartesianIndex(ix + round(Int, d * pi / 180 * R / h), 3, nz) for d in ref.deg]
    r = Base.invokelatest(layerMarch, F, H, md, steps; gaps, aniso, special, backend=KAM, P=sponge ? (np, 0, 0, 0) : (0, 0, 0, 0), damping=0.15dt, pml=sponge ? (0, 0) : (np, 0), zmax=zr * dt, shift=al * dt, mix=m, periodicXY=true, source=(nodes=[CartesianIndex(ix, j, kz) => (A, 0.0, A) for j in 1:5], values=vals), receivers=recs)
    Float64.(r.traces), r.seconds, nx
end
t = (1:steps) .* dt; fr = 0:1/(4T):1/20; hf = [f < 1 / 30 ? 1.0 : f < 1 / 24 ? cos((f * 30 - 1) / 0.25 * pi / 2)^2 : 0.0 for f in fr]; E = [cis(-2pi * f * s) for s in t, f in fr]; lp(x) = 2 .* real.(conj.(E) * (hf .* (transpose(E) * x))) .* (fr[2] * dt)
filt(tr) = [lp(tr[c, j, :]) for c in (1, 3), j in 1:4]; fw = joinpath(@__DIR__, "outputs", "edgesPSV_wide_T$(round(Int, T)).jls"); (isfile(fw) || serialize(fw, run(15000.0, 14.0, 0.0, (0.0, 0.0)))); x, s0, n0 = deserialize(fw); ref0 = filt(x);     # the wide box is kept
 @printf("wide box: %d columns, %.0f s\n", n0, s0); win = [("80-500", 80, 500), ("500-900", 500, 900), ("900-$(round(Int, T))", 900, T)]
for (nm, L, zr, m, sp) in [[("PML $(round(Int, L)), al $al mix $m", L, zr, (al, m), false) for (L, zr, al, m) in ((600.0, 0.8, 0.05, 0.003), (600.0, 0.8, 0.05, 0.01), (600.0, 0.8, 0.1, 0.003), (300.0, 1.6, 0.05, 0.003))]; [("PML 600, plain", 600.0, 0.8, (0.0, 0.0), false)]]
    x, s, n = run(L + 100, L, zr, m; sponge=sp); y = filt(x); @printf("%-26s %4d columns %4.0f s; ", nm, n, s)
    for (w, a, b) in win; q = findall(z -> a < z <= b, t); print("| $w s: ", join((@sprintf("%5.2f", 100maximum(maximum(abs, (y[c, j]-ref0[c, j])[q]) for c in 1:2) / maximum(maximum(abs, ref0[c, j]) for c in 1:2)) for j in 1:4), " "), " (", join((@sprintf("%5.1f", 100sqrt(sum(norm((y[c, j]-ref0[c, j])[q])^2 for c in 1:2) / sum(norm(ref0[c, j][q])^2 for c in 1:2))) for j in 1:4), " "), ") "); end; println(); flush(stdout)
end
println("per window: largest error in % of the largest value of the trace (rms error in % of the window), at 8, 12, 16, 20 deg")
