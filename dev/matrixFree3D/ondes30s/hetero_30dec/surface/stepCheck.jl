# March (layerMarch) against the one-step matrix of pmlStep.jl from the same start: relative difference after 1, 2, 5, 50 steps.   stepCheck.jl
include("layers.jl"); include("layerMarch.jl"); include("pmlStep.jl"); using Random
F, H = marchFunctions("OPT3", Float64; degree=2), halfFunctions(Float64)
for (Z, al, m) in ((0.0, 0.0, 0.0), (0.3, 0.0, 0.0), (0.3, 0.1, 0.05)); nz, L, lam = 6, 8, 1.0; g = setup(2L + 10, nz, L, Z, lam); n = (2L + 10, 4, nz); Random.seed!(1); u0 = zeros(n..., 3); for q in (1, 3); u0[:, :, :, q] .= randn(n[1], 1, nz); end
    A = stepMatrix(g, al, m); st = zeros(size(A, 1)); v = vcat([vec(permutedims(u0[:, 1, :, q])) for q in (1, 3)]...); N = length(v); st[1:N] = v; st[N+1:2N] = v; k = 0
    for ST in (1, 2, 5, 50); while k < ST; st = A * st; k += 1; end
        r = Base.invokelatest(layerMarch, F, H, [fill(1.0, n), fill(g.l, n), fill(g.mu, n)], ST; P=(0, 0, 0, 0), special=[1, nz], init=(u0, u0), pml=(L, 0), zmax=Z, shift=al, mix=m, periodicXY=true, keepField=true)
        w = vcat([vec(permutedims(Float64.(r.field[:, 1, :, q]))) for q in (1, 3)]...); d = reshape(abs.(w .- st[1:N]), nz, :, 2) ./ maximum(abs, st[1:N])
        @printf("zeta dt %.2f al dt %.2f mix %.2f step %2d: difference %.1e; per x node %s\n", Z, al, m, ST, maximum(d), join((@sprintf("%.0e", maximum(d[:, i, :])) for i in 1:13), " ")); end; end
