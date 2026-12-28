# Every time-domain entry: forced plane wave u = g e^{i(ωt - p·x)}, w^l = ω_l/(iω+ω_l) u, F = (-ω² + Γ(p,ω)) g e^{...}
# with a different relaxation for each of A, C, F, L, N. Residual of the assembled rows, refined in space and time.
# usage: julia check_visco_residual.jl <equation> ...
include(joinpath(@__DIR__, "env.jl"))
const base = (A=9.0, C=6.0, F=1.8, L=1.6, N=2.6)
const relaxAll = [(A=0.25, C=0.40, F=0.05, L=0.12, N=0.10), (A=0.45, C=0.20, F=0.02, L=0.08, N=0.20), (A=0.1, C=0.1, F=0.0, L=0.05, N=0.02)]
const ratesAll = [0.2, 0.6, 1.8]          # relative to ω = 1
for eqn in ARGS
    tRec = @elapsed (rec, ch) = tiRecipe(eqn)
    m = match(r"AnisoL(\d)|GeneralL(\d)", eqn); Lq = m === nothing ? 0 : parse(Int, something(m[1], m[2]))
    is2 = startswith(eqn, "2D"); is25 = startswith(eqn, "2p5"); general = occursin("General", eqn)
    ax = is2 ? (sind(35), 0, cosd(35)) : (is25 && !general) ? (sind(35), 0, cosd(35)) : (0.3, 0.5, 0.81)
    comps = is2 ? [1, 3] : [1, 2, 3]; sd = length(ch.coordinates) - 1; n = 5
    errs = Float64[]; tA = 0.0
    for G in (8, 16, 32)
        κ = 2π / G; p = κ .* (is2 ? [sind(35), 0, cosd(35)] : [0.52, 0.45, sqrt(1 - 0.52^2 - 0.45^2)])
        c2 = 0.05                                      # (Δt/h)²: CFL about 0.7 on Vp
        ω = κ * sqrt(3.0 * c2); w0 = ω .* ratesAll[1:Lq]
        Np = ntuple(_ -> n, sd); arr(M) = fill(M * c2, Np)
        kw = Lq > 0 ? (yields=[map(arr, d) for d in relaxAll[1:Lq]], rates=w0) : (;)
        models = tiModels(ch.vars; map(arr, base)..., axis=ax, inertia=ones(Np), k=-p[2], kw...)
        tA = @elapsed lin = tiAssemble(rec, models)
        D = [tiVoigt((c2 * M for M in relaxAll[l])..., ax) for l in 1:Lq]
        c = complex(tiVoigt((c2 * M for M in base)..., ax))
        for l in 1:Lq; c -= D[l] .* (w0[l] / (im * ω + w0[l])); end
        Γ = christoffel(c, p)[comps, comps]
        g = normalize(is2 ? [0.6, 0.8] : [0.5, 0.6, -0.4]); f = (-ω^2 .* g) .+ Γ * g
        I = CartesianIndices(Np)
        ph = [exp(-im * (sd == 3 ? p[1]*q[1] + p[2]*q[2] + p[3]*q[3] : p[1]*q[1] + p[3]*q[2])) for q in I]
        st(v) = begin                                   # components -> unknowns of the entry
            a = [v[q] .* vec(ph) ./ (is25 && q == 2 ? im : 1) for q in eachindex(v)]
            general ? vcat((q ./ 2 for q in a)..., (q ./ 2im for q in a)...) : vcat(a...)
        end
        full(k) = vcat(st(g), (st(g .* w0[l] / (im * ω + w0[l])) for l in 1:Lq)...) .* exp(im * ω * k)
        r = lin.A_unknown * full(1) + lin.L_known * vcat(full(-1), full(0)) -
            lin.R_force * vcat((st(f) .* exp(im * ω * k) for k in -1:1)...)
        nf = lin.NField; mid = LinearIndices(I)[CartesianIndex(ntuple(_ -> n ÷ 2 + 1, sd))]
        push!(errs, norm(r[(mid-1)*nf+1:mid*nf]) / ω^2)
    end
    @printf("%-40s recipe %6.1f s, %2d materials, %2d unknowns, residual %.1e %.1e %.1e, order %.2f %.2f\n",
        eqn, tRec, length(ch.vars), length(ch.fields), errs..., log2(errs[1] / errs[2]), log2(errs[2] / errs[3])); flush(stdout)
end
