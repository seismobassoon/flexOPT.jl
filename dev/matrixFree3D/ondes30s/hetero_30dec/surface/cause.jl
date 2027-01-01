# Which wave grows in the PML? Its frequency and growth, against the backward Lamb wave of the plate (group and phase velocity opposed): first order, growth per step = - zeta dt cg/cp.   cause.jl plate | prem
include("layers.jl"); include("layerMarch.jl"); using Random
function pick(tr)                                                   # frequency (rad/step) and growth of the last part of a trace
    x = tr[end-min(length(tr) ÷ 3, 9000)+1:end]; n = length(x); m = 2; best = (0.0, 0.0); w = range(1e-4, 0.4, 8000); g = 0.5 * log(sum(abs2, x[n÷2+1:end]) / sum(abs2, x[1:n÷2])) / (n / 2); y = x .* exp.(-g .* (1:n)); y .-= sum(y) / n; h = 0.5 .- 0.5cos.(2pi .* (1:n) ./ n)
    a = [abs(sum(y .* h .* cis.(-v .* (1:n)))) for v in w]; w[argmax(a)], g
end
if ARGS[1] == "plate"
    F, H = marchFunctions("OPT3", Float64; degree=2), halfFunctions(Float64)
    for (lam, name, wH) in ((1.0, "nu 0.25", 5.224), (1.5, "nu 0.30", 5.574), (9.0, "nu 0.45", 0.0)), nz in (6, 12, 24)
        c = 0.09 / (lam + 2); n = (26, 4, nz); Random.seed!(1); u0 = zeros(n..., 3); for q in (1, 3); u0[:, :, :, q] .= randn(n[1], 1, nz); end; ST = 6000
        r = Base.invokelatest(layerMarch, F, H, [fill(1.0, n), fill(lam * c, n), fill(c, n)], ST; P=(0, 0, 0, 0), special=[1, nz], init=(u0, u0), pml=(8, 0), zmax=0.3, mix=0.0, receivers=[CartesianIndex(13, 2, nz)], periodicXY=true, report=ST)
        w, g = pick(Float64.(r.traces[1, 1, :])); @printf("plate %s, %2d planes: growth %+.1e per step at w = %.4f rad/step; backward Lamb wave at w = %.4f\n", name, nz, g, w, wH * sqrt(c) / (nz - 1)); flush(stdout)
    end
end

if ARGS[1] == "mix"                                                  # smallest damping mix * zeta that stops it, plate
    F, H = marchFunctions("OPT3", Float64; degree=2), halfFunctions(Float64)
    for (lam, name) in ((1.0, "nu 0.25"), (1.5, "nu 0.30")), nz in (6, 24), (L, Z) in ((8, 0.3), (21, 0.3), (21, 0.13)), mix in (0.02, 0.05, 0.1, 0.2)
        c = 0.09 / (lam + 2); n = (2L + 10, 4, nz); Random.seed!(1); u0 = zeros(n..., 3); for q in (1, 3); u0[:, :, :, q] .= randn(n[1], 1, nz); end; ST = 9000
        r = Base.invokelatest(layerMarch, F, H, [fill(1.0, n), fill(lam * c, n), fill(c, n)], ST; P=(0, 0, 0, 0), special=[1, nz], init=(u0, u0), pml=(L, 0), zmax=Z, mix, periodicXY=true, report=ST ÷ 6)
        @printf("plate %s, %2d planes, %2d nodes, zeta dt %.2f, mix %.2f: max|u| %s\n", name, nz, L, Z, mix, join((@sprintf("%.1e", a) for a in r.amps), " ")); flush(stdout)
    end
end

if ARGS[1] == "shift"                                                # the plates that diverged, layer with frequency shift al and damping mix (pml.jl). Their backward wave lies inside the band: mix far above the 0.003 of PREM. cause.jl shift steps
    F, H = marchFunctions("OPT3", Float64; degree=2), halfFunctions(Float64); ST = parse(Int, get(ARGS, 2, "30000"))
    for (lam, name) in ((1.0, "nu 0.25"), (1.5, "nu 0.30")), nz in (6, 12, 24), (L, Z) in ((8, 0.3), (21, 0.13)), (al, m) in ((0.0, 0.0), (0.1, 0.06), (0.1, 0.1))
        al == 0 && L == 21 && continue; c = 0.09 / (lam + 2); n = (2L + 10, 4, nz); Random.seed!(1); u0 = zeros(n..., 3); for q in (1, 3); u0[:, :, :, q] .= randn(n[1], 1, nz); end
        r = Base.invokelatest(layerMarch, F, H, [fill(1.0, n), fill(lam * c, n), fill(c, n)], ST; P=(0, 0, 0, 0), special=[1, nz], init=(u0, u0), pml=(L, 0), zmax=Z, shift=al, mix=m, periodicXY=true, report=ST ÷ 6, receivers=[CartesianIndex(L + 5, 2, nz)]); w, gr = pick(Float64.(r.traces[1, 1, :]))
        @printf("plate %s, %2d planes, %2d nodes, zeta dt %.2f, al dt %.2f, mix %.2f, %d steps: growth %+.1e; max|u| %s\n", name, nz, L, Z, al, m, ST, gr, join((@sprintf("%.1e", a) for a in r.amps), " ")); flush(stdout)
    end
end
