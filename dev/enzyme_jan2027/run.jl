# dev/enzyme_jan2027/run.jl -- Enzyme with the OPT3 recipes: water entering a slope (Richards), values, times, gradient.
#   julia --project=. -t4 dev/enzyme_jan2027/run.jl
try; @eval using flexOPT; catch; @eval using flexOPT; end
using Printf, Random, LinearAlgebra, SparseArrays, StaticArrays, JLD2
import ADTypes, DifferentiationInterface as DI
using SparseMatrixColorings: GreedyColoringAlgorithm
flexOPT.commonBatchs.CACHE_ENABLED[] = false
for f in ("stencil", "richards", "jacobians", "newton"); include(joinpath(@__DIR__, "lib", f * ".jl")); end
best(f, n=7) = (f(); minimum(@elapsed(f()) for _ in 1:n))
println("Julia ", VERSION, ", Enzyme ", pkgversion(Enzyme), ", threads ", Threads.nthreads())

tab1 = poissonTables(1); tab2 = poissonTables(2)
@printf("tables: 1-D %d products, 2-D %d products; ΣΓ = %.15g, %.15g\n", length(tab1.w), length(tab2.w), sum(tab1.Γ), sum(tab2.Γ))

println("\n== 1. steady infiltration, exact solution (Gardner soil): K = q + (Ks - q) exp(-αz)")
function steadyError(n; L=2.0, q=0.3)
    soil = Gardner(0.1, 0.4, 2.0); p = Problem(tab1, soil, (n,), L / (n - 1); rain=_ -> q, hbottom=0.0)
    J, pos = pattern(p); h = fill(-0.2, n); Ks = ones(n)
    for dt in (0.1, 1.0, 1e2, 1e6, 1e10); step!(h, copy(h), Ks, p, dt, J, pos, jacTablesEnzyme!; tol=1e-9 / p.Δ); end
    exact = log.(q .+ (1 - q) .* exp.(-2.0 .* p.z)) ./ 2.0
    return norm(h - exact, Inf)
end
es = [(n, steadyError(n)) for n in (11, 21, 41, 81)]
for (k, (n, e)) in pairs(es); @printf("   n = %3d  max error %.3e m%s\n", n, e, k == 1 ? "" : @sprintf("   order %.2f", log2(es[k-1][2] / e))); end

println("\n== 2. vertical section of a slope, rain on the upper wall: Jacobian by several ways")
function section(nx, nz; Lz=4.0, seed=1)
    Δ = Lz / (nz - 1); Lx = (nx - 1) * Δ
    p = Problem(tab2, VanGenuchten(0.075, 0.287, 2.0, 2.5), (nx, nz), Δ; rain=x -> 0.25 * exp(-((x[1] - 0.35Lx) / (0.18Lx))^2), hbottom=0.0)
    Ks = vec([0.5 * exp(-2.3 * exp(-(((i - 1) * Δ - 0.45Lx) / (0.2Lx))^2 - (((k - 1) * Δ - 2.4) / 0.25)^2)) for i in 1:nx, k in 1:nz])
    return p, Ks, max.(-p.z, -1.0), Lx                          # Ks in m/h, a less permeable lens; dry above 1 m
end
ENV["RICHARDS_BIG"] = get(ENV, "RICHARDS_BIG", "201")
let nx = parse(Int, ENV["RICHARDS_BIG"]), nz = nx
    p, Ks, h0, _ = section(nx, nz); J, pos = pattern(p); dt = 0.05; N = length(h0)
    Random.seed!(1); h = h0 .+ 0.05 .* randn(N)
    jacHand!(J, pos, h, h0, Ks, p, dt); ref = copy(nonzeros(J)); scale = norm(ref, Inf)
    R = zeros(N); K = zeros(N); d = zeros(N)
    @printf("   %d x %d = %d unknowns, %d nonzeros; residual (1 thread) %.2f ms\n", nx, nz, N, nnz(J), 1e3best(() -> residual!(R, h, h0, Ks, K, d, p, dt)))
    for (name, jac!) in ("by hand, OPT tables" => jacHand!, "OPT tables + Enzyme on the soil laws" => jacTablesEnzyme!,
            "Enzyme reverse on the local residual" => jacLocalEnzyme!, "ForwardDiff on the local residual" => jacLocalForwardDiff!)
        t = best(() -> jac!(J, pos, h, h0, Ks, p, dt))
        @printf("   %-44s %8.2f ms   max difference %.1e\n", name, 1e3t, norm(nonzeros(J) - ref, Inf) / scale)
    end
    # present route of flexOPT for non-linear problems (sparseJacobian.jl): coloring of the whole residual, ForwardDiff; then Enzyme in its place
    global_res!(R, h) = (T = eltype(h); residual!(R, h, h0, Ks, Vector{T}(undef, N), Vector{T}(undef, N), p, dt))
    S = SparseMatrixCSC(N, N, J.colptr, J.rowval, ones(Bool, nnz(J))); R = zeros(N)
    cache = flexOPT.SparseJacobianCache(S); Jc = flexOPT.sparseJacobianMatrix(S)
    Jref = SparseMatrixCSC(N, N, J.colptr, J.rowval, ref)
    flexOPT.sparseJacobian!(Jc, global_res!, R, h, cache)
    t = best(() -> flexOPT.sparseJacobian!(Jc, global_res!, R, h, cache))
    @printf("   %-44s %8.2f ms   max difference %.1e\n", "flexOPT sparseJacobian! (ForwardDiff, colors)", 1e3t, norm(Jc - Jref, Inf) / scale)
    try
        global_K!(R, h, K, d) = residual!(R, h, h0, Ks, K, d, p, dt)
        b = ADTypes.AutoSparse(ADTypes.AutoEnzyme(mode=Enzyme.set_runtime_activity(Enzyme.Forward), function_annotation=Enzyme.Const);
            sparsity_detector=ADTypes.KnownJacobianSparsityDetector(S), coloring_algorithm=GreedyColoringAlgorithm())
        c = (DI.Cache(zeros(N)), DI.Cache(zeros(N)))
        prep = DI.prepare_jacobian(global_K!, R, b, h, c...)
        t = best(() -> DI.jacobian!(global_K!, R, Jc, prep, b, h, c...))
        @printf("   %-44s %8.2f ms   max difference %.1e\n", "same colors, Enzyme in place of ForwardDiff", 1e3t, norm(Jc - Jref, Inf) / scale)
    catch e; println("   Enzyme with colors failed: ", first(split(sprint(showerror, e), '\n'))); end
    t = best(() -> lu(Jref), 3); @printf("   %-44s %8.2f ms\n", "for comparison: sparse LU of J", 1e3t)
end

println("\n== 3. Newton (Enzyme) and Picard: same rain, same steps")
p, Ks, h0, Lx = section(61, 61); J, pos = pattern(p); dt = 0.1; nt = 40
for (name, jac!, steps, dts, kw) in (("Newton, tables + Enzyme", jacTablesEnzyme!, nt, dt, (;)), ("Newton, by hand", jacHand!, nt, dt, (;)),
        ("Picard, line search", jacPicard!, nt, dt, (; maxit=500)), ("Picard", jacPicard!, nt, dt, (; maxit=500, linesearch=false)),
        ("Picard, steps / 5", jacPicard!, 5nt, dt / 5, (; maxit=500, linesearch=false)), ("Newton, steps / 5", jacTablesEnzyme!, 5nt, dt / 5, (;)))
    for tol in (1e-10, 1e-4)
        try
            march(h0, Ks, p, dts, 1, J, pos, jac!; kw..., tol)
            t = @elapsed (out = march(h0, Ks, p, dts, steps, J, pos, jac!; kw..., tol))
            @printf("   %-26s tol %.0e  %5d iterations for %d steps, %.2f s
", name, tol, out[2], steps, t)
        catch e; println("   ", name, " tol ", tol, ": ", first(split(sprint(showerror, e), '
'))); end
    end
end
H, _ = march(h0, Ks, p, dt, nt, J, pos, jacTablesEnzyme!)
let th(h) = reshape(θ.(Ref(p.soil), h), p.shape)
    wx = [i in (1, p.shape[1]) ? 0.5 : 1.0 for i in 1:p.shape[1]]; wz = [k in (1, p.shape[2]) ? 0.5 : 1.0 for k in 1:p.shape[2]]
    stored = sum(wx .* wz' .* (th(H[:, end]) - th(H[:, 1]))) * p.Δ^2
    rain = nt * dt * sum(wx .* [0.25 * exp(-(((i - 1) * p.Δ - 0.35Lx) / (0.18Lx))^2) for i in 1:p.shape[1]]) * p.Δ
    # flow through the bottom = reaction of the Dirichlet rows
    bottom = 0.0; R = zeros(length(h0)); K = similar(R); d = similar(R); free = Problem{2,typeof(p.soil),9,length(p.w)}(p.soil, p.shape, p.Δ, p.nbr, p.m, p.j, p.w, p.Γ, p.z, p.load, zero(p.fixed), p.hfixed)
    for n in 1:nt
        residual!(R, H[:, n+1], H[:, n], Ks, K, d, free, dt); bottom += dt * sum(wx .* reshape(R, p.shape)[:, 1]) * p.Δ^2 / 2
    end
    @printf("   water balance [m²]: rain %.5f, stored %.5f, through the bottom %.5f, difference %.1e of the rain\n", rain, stored, -bottom, (rain - stored + bottom) / rain)
end

println("\n== 4. gradient with respect to log Ks at every node")
LI = LinearIndices(p.shape); sensors = [LI[i, k] for i in (15, 22, 30, 38) for k in (25, 40, 50)]
data = H[sensors, 2:end]; Ks0 = fill(0.5, length(Ks))             # data with the lens, start without
H0, _ = march(h0, Ks0, p, dt, nt, J, pos, jacTablesEnzyme!)
g = gradientAdjoint(H0, data, sensors, Ks0, p, dt, J, pos, jacTablesEnzyme!)
tf = best(() -> march(h0, Ks0, p, dt, nt, J, pos, jacTablesEnzyme!), 3)
tg = best(() -> gradientAdjoint(H0, data, sensors, Ks0, p, dt, J, pos, jacTablesEnzyme!), 3)
cost(m) = misfit(march(h0, exp.(m), p, dt, nt, J, pos, jacTablesEnzyme!)[1], data, sensors)
m0 = log.(Ks0); Random.seed!(3)
for (name, v) in (("random direction", randn(length(m0))), ("one node", Float64.(1:length(m0) .== LI[24, 45])), ("the lens", log.(Ks) .- m0))
    for ε in (1e-3, 1e-4)
        s = ε / norm(v, Inf); fd = (cost(m0 .+ s .* v) - cost(m0 .- s .* v)) / 2s
        @printf("   %-17s ε = %.0e   adjoint %.10e   finite differences %.10e   ratio - 1 = %.1e\n", name, ε, dot(g, v), fd, dot(g, v) / fd - 1)
    end
end
@printf("   forward %.2f s, gradient for %d parameters %.2f s (finite differences: about %.0f s)\n", tf, length(g), tg, tf * length(g))
jldsave(joinpath(@__DIR__, "out.jld2"); H, H0, g, Ks, shape=p.shape, Δ=p.Δ, sensors, dt, soil=(p.soil.θr, p.soil.θs, p.soil.α, p.soil.n))
