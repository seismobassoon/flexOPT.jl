# dev/famousReorg_dec2026/checks/recipes.jl -- check 1/2/3 of the reorganisation (28 Dec 2026, Claude-authored)
#
# Builds the OPT recipes (lhs A, rhs Γ) of the cases below with flexOPT loaded from FLEXOPT_ROOT, using for each
# case the OLD name (RECIPE_SIDE=old, FLEXOPT_ROOT = repository src) or the NEW name (RECIPE_SIDE=new, FLEXOPT_ROOT =
# famousReorgRoot with the mirror), and serializes them to RECIPE_OUT, with the build time and the element types.
# compareRecipes.jl compares the two files (machine identity with the substitution ρω² = −ω²ρ and the sign, bit
# identity for renamed entries, affine form of the new ones).
using Serialization
ROOT = ENV["FLEXOPT_ROOT"]; OUT = ENV["RECIPE_OUT"]; SIDE = ENV["RECIPE_SIDE"]
Sys.isapple() && (using Metal)
include(joinpath(ROOT, "src", "batchFiles", "batchGPU.jl"))
include(joinpath(ROOT, "src", "commonBatchs.jl"))
include(joinpath(ROOT, "src", "flexOPT.jl"))
using .commonBatchs, .flexOPT, Symbolics
const F = flexOPT
using LinearAlgebra, Random, SparseArrays, Printf
const W = normpath(joinpath(@__DIR__, "..", "..", ".."))
if SIDE == "old"     # the 1-D spherical entries live in dev on the old side
    include(joinpath(W, "dev/spherical1Delastic/lib/sphericalTI_SH.jl"))
    include(joinpath(W, "dev/spherical1Delastic/lib/sphericalTI_PSV.jl"))
    # the _src entry of dev/spherical1Delastic/lib/sources1D.jl (copied: sources1D.jl needs the whole elastic1D.jl)
    @eval function flexOPT.famousEquation(::Val{:eq_1DsphericalSH_TI_Freq_src})
        x = flexOPT.x; ∂x = flexOPT.∂x
        @variables ω
        @variables W(x) ρr²(x) Lr²(x) Lr(x) Nₗ(x) fr²(x) gr²(x)
        expr = ∂x(Lr² * ∂x(W)) - ∂x(Lr * W) + Lr * ∂x(W) + ω^2 * ρr² * W - Nₗ * W
        coordinates = (x,)
        ∂, ∂² = flexOPT.usefulPartials(coordinates)
        return expr, W, (ρr², Lr², Lr, Nₗ, ω), fr² - ∂x(gr²), (fr², gr²), fr², coordinates, ∂, ∂²
    end
else                 # test of the generic Homo: homogenized 1-D SH vs the hand-written Homo
    F.famousEquation(::Val{:eq_testHomogenized1DelasticSHFreq}) = F.homogenizedEntry(F.famousEquation(Val(:eq_1DelasticSHFreqHetero)))
    # hypothesis test: the legacy Poisson entries pass their expression through mySimplify (expand_derivatives),
    # i.e. κ'T' + κT'' instead of the divergence form; with the same expansion the new sign must match exactly
    @eval function flexOPT.famousEquation(::Val{:eq_testPoissonSimplified1D})
        e = flexOPT.famousEquation(Val(:eq_1DpoissonStaticHetero))
        return (flexOPT.mySimplify(e[1]), Base.tail(e)...)
    end
end

itpl(off) = (ptsSpace=1, ptsTime=1, offsetSpace=off, offsetTime=1, YorderBspace=-1, YorderBtime=1)
function params(eq, dim, pts; extra...)
    off = pts == 3 ? 1.0 : 2.0
    p = Dict{String,Any}("famousEquationType" => eq, "Δ" => dim == 1 ? 1.0 : ntuple(_ -> 1.0, dim), "orderBtime" => 1,
        "orderBspace" => 1, "pointsInSpace" => pts, "pointsInTime" => 1, "supplementaryOrder" => 2,
        "variationalForm" => :weak, "recipe_backend" => :cpu, "fieldItpl" => itpl(off), "materItpl" => itpl(off))
    dim > 1 && (p["taylor_inverse_mode"] = :weak_operator_optimized)
    for (k, v) in extra; p[string(k)] = v; end
    return p
end

# case => (old name, new name, dimension, points, kind); kind: :negated (A_new = −A_old with ρω² = −ω²ρ),
# :renamed (bit-identical), :buildonly (new entry, no old counterpart with the same operator)
CASES = Dict{String,Any}()
for pts in (3, 5), geo in (:centre, :all)
    g = geo === :all ? (; nuGeometryMode = :all) : (;)
    t = "OPT$(pts)_$(geo)"
    CASES["SH1Dhetero_$t"] = ("1DsismoFreqHetero", "1DelasticSHFreqHetero", 1, pts, :negated, g)
    CASES["SH1Dhomo_$t"] = ("1DsismoFreqHomo", "1DelasticSHFreqHomo", 1, pts, :negated, g)
    CASES["poisson1D_$t"] = ("1DpoissonHetero", "1DpoissonStaticHetero", 1, pts, :negated, g)
end
for geo in (:centre, :all)
    g = geo === :all ? (; nuGeometryMode = :all) : (;)
    CASES["sphSH_OPT5_$(geo)"] = ("1DsphericalSH_TI_Freq", "1DsphericalElasticSHFreqTIHetero", 1, 5, :negated, g)
    CASES["sphSHsrc_OPT5_$(geo)"] = ("1DsphericalSH_TI_Freq_src", "1DsphericalElasticSHFreqTIHeteroSrc", 1, 5, :negated, g)
    CASES["sphPSV_OPT5_$(geo)"] = ("1DsphericalPSV_TI_Freq", "1DsphericalElasticPSVFreqTIHetero", 1, 5, :negated, g)
    CASES["sphFluid_OPT5_$(geo)"] = ("1DsphericalFluidQ_Freq", "1DsphericalAcousticFreqHetero", 1, 5, :negated, g)
end
CASES["poisson1Dsimpl_OPT5_all"] = ("1DpoissonHetero", "testPoissonSimplified1D", 1, 5, :negated, (; nuGeometryMode = :all))
CASES["poisson2D_OPT3"] = ("2DpoissonHetero", "2DpoissonStaticHetero", 2, 3, :negated, (;))
CASES["ert25D_OPT3"] = ("2p5DresistivityERT", "2p5DresistivityStaticHetero", 2, 3, :negated, (;))
CASES["psv2Dfreq_OPT3"] = ("2DsismoFreqIsoHetero", "2DelasticPSVFreqIsoHetero", 2, 3, :renamed, (;))
CASES["acoustic2Dfreq_OPT3"] = ("2DacousticFreq", "2DacousticFreqHetero", 2, 3, :renamed, (;))
CASES["radar2Dfreq_OPT3"] = ("2DradarTMFreq", "2DradarTMFreqHetero", 2, 3, :renamed, (;))
CASES["sph25DMTm2_OPT5"] = ("2p5DsphericalElasticFreqMomentTensor_m2", "2p5DsphericalElasticFreqIsoHeteroMomentTensor_m2", 2, 5, :renamed, (;))
CASES["sh2Dfreq_OPT3"] = ("", "2DelasticSHFreqHetero", 2, 3, :buildonly, (;))
CASES["sh2DfreqHomo_OPT3"] = ("", "2DelasticSHFreqHomo", 2, 3, :buildonly, (;))
CASES["psv2DfreqHomo_OPT3"] = ("", "2DelasticPSVFreqIsoHomo", 2, 3, :buildonly, (;))
CASES["homogenizedSH1D_OPT5"] = ("", "testHomogenized1DelasticSHFreq", 1, 5, :buildonly, (;))

only_ = get(ENV, "RECIPE_CASES", "")
names = isempty(only_) ? sort(collect(keys(CASES))) : split(only_, ",")
res = Dict{String,Any}()
for c in names
    old, new, dim, pts, kind, g = CASES[c]
    eq = SIDE == "old" ? old : new
    isempty(eq) && continue
    p = params(eq, dim, pts; g...)
    t = @elapsed r = try F.makeOPTsemiSymbolic(p)["recette"] catch e; (err = first(sprint(showerror, e), 300),) end
    if hasproperty(r, :err)
        println("RECIPE $c $eq: ERROR $(r.err)")
        res[c] = r
    else
        tl = unique(typeof.(vec(r.lhs.Ajiννᶜ)))
        res[c] = (lhs = r.lhs.Ajiννᶜ, rhs = r.rhs.Γjiννᶜ, time = t, eq = eq, kind = kind)
        @printf("RECIPE %s %s: ok %.1f s, lhs types %s\n", c, eq, t, join(string.(tl[1:min(end, 3)]), ", "))
    end
    flush(stdout)
end
serialize(OUT, res)
