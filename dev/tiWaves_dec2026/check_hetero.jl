# Variable medium AND symmetry vector turning in space: manufactured solution, Dirichlet box, 2-D and 2.5-D
# frequency-domain entries. Then the isotropic limit against the existing 2DsismoFreqIsoHetero.
include(joinpath(@__DIR__, "env.jl"))
using ForwardDiff
const base = (A=9.0, C=6.0, F=1.8, L=1.6, N=2.6)
bump(X) = 1 + 0.2sin(2.1X[1] + 0.4) * cos(1.7X[2])
tilt(X) = 0.5 + 0.6sin(1.3X[1]) + 0.4X[2]                       # rad: from about 0 to 85 degrees
stiff(X) = tiVoigt((M * bump(X) for M in base)..., (sin(tilt(X)), 0.0, cos(tilt(X))))
const m0 = -30.0; const ky = 2.5
uex(X) = [sin(3X[1] + 1) * cos(2X[2]), cos(2X[1]) * sin(3X[2] + 0.5), cos(4X[1] - X[2])]   # (u_x, u_y/i, u_z)
const V = [1 6 5; 6 2 4; 5 4 3]
"Physical stress (complex) of u e^{iky}; written from the definition, not from the gallery."
function stress(X, k)
    J = ForwardDiff.jacobian(uex, X); v = uex(X); ph = (1, im, 1)
    grad(q, l) = l == 1 ? ph[q] * J[q, 1] : l == 3 ? ph[q] * J[q, 2] : im * k * ph[q] * v[q]
    c = stiff(X)
    [sum(c[V[i, j], V[q, l]] * grad(q, l) for q in 1:3, l in 1:3) for i in 1:3, j in 1:3]
end
function force(X, k)
    s = stress(X, k)
    d(f, a) = ForwardDiff.derivative(e -> f([X[1] + (a == 1) * e, X[2] + (a == 2) * e]), 0.0)
    ph = (1, im, 1); v = uex(X)
    [real((m0 * ph[i] * v[i] - (d(Y -> real(stress(Y, k)[i, 1]), 1) + im * d(Y -> imag(stress(Y, k)[i, 1]), 1)) -
        im * k * s[i, 2] - (d(Y -> real(stress(Y, k)[i, 3]), 2) + im * d(Y -> imag(stress(Y, k)[i, 3]), 2))) / ph[i]) for i in 1:3]
end
for (eqn, comps, k) in (("2DelasticPSVFreqAnisoHetero", [1, 3], 0.0), ("2p5DelasticFreqAnisoHetero", [1, 2, 3], ky))
    rec, ch = tiRecipe(eqn); errs = Float64[]
    for N in (16, 32, 64)
        h = 1 / N; n = N + 1; X = [[(i - 1) * h, (j - 1) * h] for i in 1:n, j in 1:n]
        models = anisotropicModels(ch.vars, [stiff(x) ./ h^2 for x in X], fill(m0, n, n); k=k * h)
        lin = tiAssemble(rec, models)
        U = [uex(x) for x in X]; F = [force(x, k) for x in X]
        ue = vcat((vec(getindex.(U, c)) for c in comps)...); fv = vcat((vec(getindex.(F, c)) for c in comps)...)
        nf = length(comps); np = n^2; A = copy(lin.A_unknown); b = lin.R_force * fv
        edge = [i == 1 || i == n || j == 1 || j == n for i in 1:n, j in 1:n]
        keep = ones(nf * np); I0 = Int[]; J0 = Int[]
        for p in 1:np, c in 1:nf
            edge[p] || continue
            r = (p - 1) * nf + c; keep[r] = 0; push!(I0, r); push!(J0, p + (c - 1) * np); b[r] = ue[p+(c-1)*np]
        end
        A = Diagonal(keep) * A + sparse(I0, J0, 1.0, nf * np, nf * np)
        push!(errs, norm(A \ b - ue) / norm(ue))
    end
    @printf("%s: relative error N=16,32,64: %.2e %.2e %.2e  order %.2f %.2f\n", eqn, errs..., log2(errs[1] / errs[2]), log2(errs[2] / errs[3])); flush(stdout)
end
n = 11; λ = [2 + 0.3sin(i) for i in 1:n, j in 1:n]; μ = [1 + 0.2cos(j) for i in 1:n, j in 1:n]; ms = fill(-0.3, n, n)
r1, c1 = tiRecipe("2DsismoFreqIsoHetero"); a1 = tiAssemble(r1, [ms, λ, μ]).A_unknown
r2, c2 = tiRecipe("2DelasticPSVFreqAnisoHetero")
a2 = tiAssemble(r2, tiModels(c2.vars; A=λ .+ 2μ, C=λ .+ 2μ, F=λ, L=μ, N=μ, axis=(0.3, 0, 0.7), inertia=ms)).A_unknown
@printf("isotropic limit: |A_aniso - A_iso| / |A_iso| = %.1e\n", norm(a1 - a2) / norm(a1))
