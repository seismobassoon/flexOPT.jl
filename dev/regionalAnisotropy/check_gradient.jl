# Derivatives of aᵀ S u with respect to the materials, against finite differences of the whole operator.
# One medium with a tilted interface and a tilted free surface, variable and viscoelastic. usage: julia check_gradient.jl [points]
include(joinpath(@__DIR__, "env.jl")); include(joinpath(@__DIR__, "cases.jl"))
points = length(ARGS) > 0 ? parse(Int, ARGS[1]) : 3
k = kernels(points); G = 8.0; λ = exp(im * ω * 0.3 * (Vs / G) / Vp)
b = build(k, G; visco=true, variable=true, surface=true, size_=0.5)
sys = b.sys; sh = size(sys.owner); Random.seed!(2); s = b.s
u = randn(ComplexF64, size(sys.X, 2)); a = zeros(ComplexF64, size(sys.X, 2)); a[b.free] .= randn(ComplexF64, length(b.free))
t = @elapsed h = harmonicGradient(sys, λ, a, u); @printf("gradient of every node: %.1f s\n", t)
bump = [exp(-sum(abs2, Tuple(I) .- (sh .+ 1) ./ 2 .- (1, -2, 0.5)) / 8) for I in CartesianIndices(sh)]     # localised change
zeroY = (A=0.0, C=0.0, F=0.0, L=0.0, N=0.0); none(r) = materialChange(sh, r.axis; yields=[zeroY, zeroY])
function value(R)                                # the same number from an operator rebuilt for the materials R
    q = regionalSystem(k, R, sys.surfaces, sys.rates; opt=sys.opt, imposed=b.imposed, modulus=sys.modulus, verbose=false)
    S, Sx = harmonicOperator(q, λ, b.free)
    return transpose(a[b.free]) * (S * u[b.free] + Sx * u[b.fixed])
end
_, _, X, K = harmonicOperator(sys, λ, Int[]); direct = transpose(sys.X * a) * (K * (X * u))
@printf("rebuilt operator, same value: %.1e\n", abs(value(sys.regions) - direct) / abs(direct))
changes = [("L, upper region, local", 1, (L=s .* bump,)), ("A and F, lower region, whole", 2, (A=s, F=0.4s)), ("ρ, upper region, local", 1, (ρ=bump,)),
    ("yields of L, lower region", 2, (yields=[(; zeroY..., L=s), zeroY],))]
for (name, r, kw) in changes
    d = [none(upper), none(lower)]; kw = haskey(kw, :yields) ? kw : (; kw..., yields=[zeroY, zeroY])
    d[r] = materialChange(sh, (upper, lower)[r].axis; kw...)
    t = @elapsed g = directional(h, d); ε = 1e-4
    move(t) = [Region(R.C .+ t .* D.C, [R.D[l] .+ t .* D.D[l] for l in 1:2], R.ρ .+ t .* D.ρ) for (R, D) in zip(sys.regions, d)]
    fd = (value(move(ε)) - value(move(-ε))) / 2ε
    volume = sum(sum(h.C[q][:, :, I] .* d[q].C[I]) for q in 1:2 for I in CartesianIndices(sh)) + sum(sum(h.ρ[q] .* d[q].ρ) for q in 1:2) +
        sum(sum(h.D[l][q][:, :, I] .* d[q].D[l][I]) for l in 1:2 for q in 1:2 for I in CartesianIndices(sh))
    @printf("%-32s relative difference %.1e (without the continuation part %.1e), %.1f s\n", name, abs(g - fd) / abs(fd), abs(volume - fd) / abs(fd), t); flush(stdout)
end
