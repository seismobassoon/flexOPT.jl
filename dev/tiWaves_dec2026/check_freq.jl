# Frequency-domain checks: a plane wave of the exact anisotropic (viscoelastic) medium put in the
# assembled operator. Residual |A u - R f| / |ω² M u| must fall as (points per wavelength)^-2 at least.
# usage: julia check_freq.jl <equation> [points]
include(joinpath(@__DIR__, "env.jl"))
eqn = ARGS[1]; pts = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 3
tRec = @elapsed (rec, ch) = tiRecipe(eqn; points=pts)
dim = length(ch.coordinates); is2p5 = startswith(eqn, "2p5"); is2 = startswith(eqn, "2D")
general = occursin("General", eqn)
# olivine-like / shale-like strong anisotropy, ρ = 1
base = (A=9.0, C=6.0, F=1.8, L=1.6, N=2.6)
axes = is2 ? [(0, 0, 1.0), (sind(20), 0, cosd(20)), (sind(45), 0, cosd(45))] :
       (is2p5 && !general) ? [(0, 0, 1.0), (sind(20), 0, cosd(20)), (0, 1.0, 0)] :
       [(0, 0, 1.0), (sind(20), 0, cosd(20)), (0.3, 0.5, 0.81)]
# relaxation constants that are NOT proportional to the stiffness (a common factor would test nothing)
rates = [0.5, 3.0]
relax = [(A=0.25, C=0.40, F=0.05, L=0.12, N=0.10), (A=0.45, C=0.20, F=0.02, L=0.08, N=0.20)]
n = dim == 3 ? (pts == 5 ? 9 : 7) : 13
dir = is2 ? [sind(35), 0, cosd(35)] : [0.52, 0.45, 0.0]; is2 || (dir[3] = sqrt(1 - sum(abs2, dir)))
assembleC(cs, m, k) = begin                     # linear in the materials: real and imaginary parts apart
    Np = ntuple(_ -> n, dim)
    f(g) = tiAssemble(rec, anisotropicModels(ch.vars, fill(g.(cs), Np), fill(g(m), Np); k))
    a, b = f(real), f(imag)
    a.A_unknown + im * b.A_unknown, a
end
@printf("%s OPT%d: recipe %.1f s, %d materials, %d unknowns per node\n", eqn, pts, tRec, length(ch.vars), length(ch.fields))
for ax in axes, visco in (false, true)
    out = Float64[]
    for G in (8, 16, 32)
        κ = 2π / G; p = κ .* dir
        w = 1.0                                # reference frequency for the relaxation only
        mod = visco ? map((M, d1, d2) -> complexModulus(M, (d1, d2), rates, w), base, relax...) : map(complex, base)
        cs = tiVoigt(mod..., ax)
        Γ = christoffel(cs, p)
        comps = is2 ? [1, 3] : [1, 2, 3]
        ev = eigen(Γ[comps, comps])
        worst = 0.0
        for m in eachindex(comps)
            λ, g = ev.values[m], ev.vectors[:, m]       # ω² = λ, m = -λ
            I = CartesianIndices(ntuple(_ -> n, dim))
            ph = [exp(-im * (dim == 3 ? p[1]*c[1] + p[2]*c[2] + p[3]*c[3] : p[1]*c[1] + p[3]*c[2])) for c in I]
            # convention e^{iωt - ip·x}: along y e^{iky} with k = -p_y  => assemble with -p_y
            A, lin = assembleC(cs, -λ, -p[2])
            U = [g[q] .* ph for q in eachindex(comps)]
            is2p5 && (U[2] = U[2] ./ im)
            if general      # a + ib = v and a - ib = 0: also valid when the constants are complex
                vecU = vcat((vec(q ./ 2) for q in U)..., (vec(q ./ 2im) for q in U)...)
            else
                vecU = vcat(vec.(U)...)
            end
            rA = A * vecU
            nf = length(ch.fields); mid = LinearIndices(I)[CartesianIndex(ntuple(_ -> n ÷ 2 + 1, dim))]
            worst = max(worst, norm(rA[(mid-1)*nf+1:mid*nf]) / (abs(λ) * norm(g)))
        end
        push!(out, worst)
    end
    @printf("  axis (%.2f, %.2f, %.2f) %-12s residual G=8,16,32: %.2e %.2e %.2e   order %.2f %.2f\n",
        ax..., visco ? "viscoelastic" : "elastic", out..., log2(out[1] / out[2]), log2(out[2] / out[3]))
    flush(stdout)
end
