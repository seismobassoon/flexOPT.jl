# dev/famousReorg_dec2026/checks/spherical1Dsystem.jl -- the 1-D spherical reference with the new entries (28 Dec 2026,
# Claude-authored). FLEXOPT_ROOT = famousReorgRoot (mirror src); the dev library dev/spherical1Delastic/lib is read from
# this worktree (it redefines the old dev entries 1DsphericalSH_TI_Freq, … over their aliases: same content).
# The full global system of dev/spherical1Delastic (OPT5, near-boundary family :clippedFamily, PREM, SH and P-SV with
# fluid core) is built twice: with the old dev entries, and with the new ones (1DsphericalElasticSHFreqTIHetero,
# 1DsphericalElasticPSVFreqTIHetero, 1DsphericalAcousticFreqHetero), whose materials are filled as R1/R2 say:
# the ω slot removed, the mass slot of the Ω² set negated (ρω²r² = −Ω² ρr²). Expected: T, H0, Hk, HΛ all negated.
# The G&O coupling Cpl is numerical (not an entry) and the source load −(1/R)X(ξs) changes sign with R2, so
# K_new = −K_old and the solution is unchanged.
ROOT = ENV["FLEXOPT_ROOT"]; WT = normpath(joinpath(@__DIR__, "..", "..", ".."))
Sys.isapple() && (using Metal)
include(joinpath(ROOT, "src", "batchFiles", "batchGPU.jl")); include(joinpath(ROOT, "src", "commonBatchs.jl"))
include(joinpath(WT, "src", "planet1D.jl")); planet1D.configure_input!()   # planet1D: not mirrored (needs dataInput)
include(joinpath(ROOT, "src", "flexOPT.jl"))
using .commonBatchs, .planet1D, .flexOPT, Symbolics, LinearAlgebra, Random, SparseArrays, Printf
isdefined(commonBatchs, :CACHE_ENABLED) && (commonBatchs.CACHE_ENABLED[] = false)
L = joinpath(WT, "dev", "spherical1Delastic", "lib")
for f in ("sphericalTI_SH.jl", "sphericalTI_SH_step2.jl", "sphericalTI_SH_step3.jl", "sphericalTI_SH_step3b.jl",
          "sphericalTI_PSV.jl", "elastic1D.jl", "elastic1D_checks.jl", "sources1D.jl", "nearBoundary1D.jl")
    include(joinpath(L, f))
end
include(joinpath(WT, "dev", "spherical1Delastic", "stages", "configs.jl"))
const NEW = Dict(:SH => "1DsphericalElasticSHFreqTIHetero", :PSV => "1DsphericalElasticPSVFreqTIHetero",
                 :fluid => "1DsphericalAcousticFreqHetero")
for v in values(NEW); EQUATION_REVISIONS[v] = "v1"; end
const USE_NEW = Ref(false)
const _oldEquationOf = _equationOf
_equationOf(kind) = USE_NEW[] ? NEW[kind] : (kind === :SH ? SH_EQUATION : kind === :PSV ? PSV_EQUATION : FLUID_EQUATION)
# a renamed copy of the dev zoneModelSets (read from elastic1D.jl), so that the wrapper below can call it
let t = read(joinpath(L, "elastic1D.jl"), String)
    i = findfirst("function zoneModelSets(", t); j = findnext("error(\"kind must be :SH, :PSV or :fluid\")\nend", t, last(i))
    include_string(Main, replace(t[first(i):last(j)], "function zoneModelSets(" => "function _origZoneModelSets("))
end
function zoneModelSets(kind::Symbol, model, seg; materials = elasticMaterials)
    sets, fi = _origZoneModelSets(kind, model, seg; materials = materials)
    USE_NEW[] || return sets, fi
    massSlot = kind === :fluid ? 2 : 1
    tr(m, neg) = isnothing(m) ? nothing : Any[(neg && i == massSlot ? -1 : 1) .* m[i] for i in 1:length(m)-1]
    return (T = tr(sets.T, true), H0 = tr(sets.H0, false), Hk = tr(sets.Hk, false), HΛ = tr(sets.HΛ, false)), fi
end
prem = planet1D.getSet1Dmodel!(:PREM)
h = parse(Float64, get(ENV, "SPH_H", "100.0"))
for (kind, region) in ((:SH, :outerSolid), (:PSV, :all))
    grid = elasticRadialGrid(prem; h = h, region = region)
    sys = Dict{Bool,Any}()
    for un in (false, true)
        USE_NEW[] = un
        t = @elapsed sys[un] = elasticGlobalSystem(kind, prem, grid; scheme = "OPT5", configs = shConfigs,
                                                    recipes = Dict{Any,Any}(), nearRows = :clippedFamily)
        @printf("%s %s entries: %d dofs, built in %.1f s\n", kind, un ? "new" : "old", size(sys[un].T, 1), t)
    end
    for key in (:T, :H0, :Hk, :HΛ)
        A = getfield(sys[false], key); B = getfield(sys[true], key)
        nA = norm(A); r = nA == 0 ? norm(B) : norm(A + B) / nA
        @printf("  %s %-3s: |new + old|/|old| = %.1e  (|old| = %.2e)\n", kind, key, r, nA)
    end
    # one solve: K_old x = b and K_new x' = −b (R2 source sign), same x
    Ω = 2π * 0.02 * prem.averagedPlanetRadiusInKilometer / 1.0   # nondimensional as in elastic1D (km, s): only a test value
    Ω = 0.3 + 0.01im; l = 20
    K0 = elasticOperator(sys[false], Ω, l); K1 = Ω^2 .* sys[true].T .+ sys[true].H0 .+ sqrt(l * (l + 1)) .* sys[true].Hk .+
        l * (l + 1) .* sys[true].HΛ .- Ω .* sys[true].Cpl
    b = randn(MersenneTwister(1), size(K0, 1))
    x0 = K0 \ b; x1 = K1 \ (-b)
    @printf("  %s solve (Ω = %s, l = %d): |x_new − x_old|/|x_old| = %.1e\n", kind, Ω, l, norm(x1 - x0) / norm(x0))
end
