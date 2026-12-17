# dev/spherical1Delastic/stages/p8b_banded.jl (Claude-authored, 16 Dec 2026)
# Banded in-place solver (lib/bandedSolve1D.jl) vs the sparse LU of pointSourceSynthetics:
#   1. solutions of single (ω, l) systems (P-SV, SH; elastic and with Q),
#   2. spectra of the p8 benchmark (fmax reduced to 0.02 Hz) with both solvers,
#   3. CPU time of the spectra loop on this many threads.
#     julia --project=. -t 1 dev/spherical1Delastic/run.jl p8b
p8bRecipes = Dict{Any,Any}()
prem = planet1D.getSet1Dmodel!(:PREM)
Rprem = prem.averagedPlanetRadiusInKilometer
p8bGamma = Dict(c.name => sourceGammaStencils(c; verbose=false)
                for c in filter(c -> c.name in ("OPT3", "OPT5"), shConfigs))
# SPH_P8B_PROFILE=1: only the cost split of one banded solve (OPT5, h = 5 km, P-SV)
if get(ENV, "SPH_P8B_PROFILE", "0") == "1"
    let psv = elasticGlobalSystem(:PSV, prem, elasticRadialGrid(prem; h=5.0, region=:all); scheme="OPT5",
                                  configs=shConfigs, recipes=p8bRecipes, label="OPT5 h=5", nearRows=:clippedFamily)
        B = BandedSystem(psv); L = complex.(randn(B.n, 4)); ws = bandedWorkspace(B, 4)
        Ω = (0.05 - 1e-3im) * Rprem
        c = _operatorCoefficients(nothing, Ω, 0.05, 200)
        bandedSolve!(ws, B, c, L)
        N = 2000
        tAll = @elapsed for _ in 1:N; bandedSolve!(ws, B, c, L); end
        AB0 = copy(ws.AB)
        tF = @elapsed for _ in 1:N; copyto!(ws.AB, AB0); LAPACK.gbtrf!(B.kl, B.ku, B.n, ws.AB); end
        tC = @elapsed for _ in 1:N; copyto!(ws.AB, AB0); end
        tB = @elapsed for _ in 1:N; fill!(ws.AB, 0); _fillBand!(ws.AB, B.V, B.bandIndex, c); end
        AB1 = copy(ws.AB); _, ipiv = LAPACK.gbtrf!(B.kl, B.ku, B.n, AB1); X = copy(L)
        tS = @elapsed for _ in 1:N; copyto!(X, L); LAPACK.gbtrs!('N', B.kl, B.ku, B.n, AB1, ipiv, X); end
        @printf("fill %.3f ms, gbtrs (4 rhs) %.3f ms\n", 1e3tB / N, 1e3tS / N)
        @printf("n=%d kl=%d ku=%d nnz=%d terms=%d: total %.3f ms, gbtrf %.3f ms, copy %.3f ms\n", B.n, B.kl, B.ku,
                length(B.bandIndex), length(B.values), 1e3tAll / N, 1e3(tF - tC) / N, 1e3tC / N)
    end
end
for (scheme, h) in (get(ENV, "SPH_P8B_PROFILE", "0") == "1" ? () : (("DSMconv", 10.0), ("OPT5", 5.0)))
    nr = scheme == "DSMconv" ? :fallback : :clippedFamily
    kw = (scheme=scheme, configs=shConfigs, recipes=p8bRecipes, label="$(scheme) h=$(h)", nearRows=nr)
    psv = elasticGlobalSystem(:PSV, prem, elasticRadialGrid(prem; h=h, region=:all); kw...)
    sh = elasticGlobalSystem(:SH, prem, elasticRadialGrid(prem; h=h, region=:outerSolid); kw...)
    for (name, sys) in (("P-SV", psv), ("SH", sh))
        L = complex.(randn(size(sys.T, 1), 3))
        c = bandedSelfCheck(sys, nothing, L; R=Rprem)
        @printf("%-8s h=%4.1f %-4s n=%5d kl=%2d ku=%2d   max rel diff banded vs LU %.1e\n",
                scheme, h, name, c.n, c.kl, c.ku, c.err)
    end
    radial = scheme == "DSMconv" ? (method=:lagrange, p=2) :
             (method=:gamma, p=sourceOrderOf(scheme), gamma=p8bGamma[scheme])
    run(solver) = pointSourceSynthetics(psv, sh, Rprem; rs_km=Rprem - 500.0,
        sources=Dict("MT" => pointSource(M=(1.0, 0.6, -0.8, -0.3, 0.4, -0.7))), radial=radial,
        receiversθdeg=10:10:170, φr=π / 2, tlen=3276.8, fmax=0.02, omegaiTlen=1e-4,
        lmaxOf=ω -> ceil(Int, ω * Rprem / 2.5) + 250, verbose=false, solver=solver)
    run(:lu); run(:banded)                      # compilation
    tl = @elapsed a = run(:lu)
    tb = @elapsed b = run(:banded)
    d = maximum(maximum(abs, getfield(b["MT"], f) .- getfield(a["MT"], f)) / maximum(abs, getfield(a["MT"], f))
                for f in (:ur, :uθ, :uφ))
    @printf("%-8s h=%4.1f spectra (f ≤ 0.02 Hz, %d threads): LU %.2f s, banded %.2f s (× %.1f), max rel diff %.1e\n",
            scheme, h, Threads.nthreads(), tl, tb, tl / tb, d)
end
