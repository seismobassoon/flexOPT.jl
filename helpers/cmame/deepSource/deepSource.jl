#!/usr/bin/env julia
# helpers/cmame/deepSource/deepSource.jl   (Claude-authored, 16 Dec 2026; no src/ change)
#
# Deep source and the l-truncation of the Tokyo DSM codes (Kawai et al. 2006).
#   PREM, elastic, moment tensor at 590 km depth (r = 5781 km: inside the 400-600 km
#   zone, 10 km above the 600 km discontinuity; OPT5's 5-point source stencil at
#   h = 2.5 km spans 585-595 km), stations θ = 10..170°, φ = 90°,
#   tlen = 3276.8 s, f ≤ 0.05 Hz, ω_I·tlen = ln 10⁴, zero frequency included.
# flexOPT OPT5 (h = 2.5 km, near-boundary family, own Γ source), receivers at
# depths 0, 300 and 500 km, three l-truncations computed in the same pass:
#   ref   : lmax = ωR/2.5 + ln(1e10)/ln(r_r/r_s)  (evanescent decay between source and
#           receiver radii, very safe margin), cap LCAP
#   dsm   : the rule of tish/tipsv (calamp): per ω, stop when the SURFACE amplitude of
#           every (l,m) term is below ratl·max for > 20 consecutive (l,m) after
#           lsuf = int(ωR/vs_surface - 0.5) + 1; ratl = 1e-5 (code default)
#   depth : the depth-aware economy: lmax = ωR/2.5 + ln(1e6)/ln(r_r/r_s)
# The classic codes (patched tish/tipsv with i = 0, ratl = 1e-5 and 1e-12, dsmti) are
# read from tmp/classicDSM_out/deep590 (surface receivers only: the codes have no
# receiver at depth).
# Run: julia --project=. -t 8 helpers/cmame/deepSource/deepSource.jl

include(joinpath(@__DIR__, "..", "..", "..", "dev", "common", "devBootstrap.jl"))
DEV = (reload=false, redo=String[], full=false)
include(joinpath(flexopt_root, "dev", "spherical1Delastic", "stages", "env.jl"))
include(joinpath(flexopt_root, "dev", "spherical1Delastic", "stages", "configs.jl"))
using JLD2, Printf, LinearAlgebra

const OUT = joinpath(@__DIR__)
const DEPTH_S = parse(Float64, get(ENV, "DS_DEPTH", "635"))
const RDEPTHS = [0.0, 300.0, 500.0]
const H = parse(Float64, get(ENV, "DS_H", "2.5"))
const LCAP = 3200
const θdeg = 10:10:170
const SRC = pointSource(M=(1.0, -0.3, -0.7, 0.6, -0.8, 0.4))   # (Mrr, Mθθ, Mφφ, Mrθ, Mrφ, Mθφ)
const RATL = 1e-5
const VS_SURF = 3.2

prem = planet1D.getSet1Dmodel!(:PREM)
R = prem.averagedPlanetRadiusInKilometer
rs = R - DEPTH_S
cfg = only(filter(c -> c.name == "OPT5", shConfigs))
gamma = sourceGammaStencils(cfg)
recipes = Dict{Any,Any}()
kw = (scheme="OPT5", configs=shConfigs, recipes=recipes, label="OPT5 h=$(H)", nearRows=:clippedFamily)
tsys = @elapsed begin
    psv = elasticGlobalSystem(:PSV, prem, elasticRadialGrid(prem; h=H, region=:all); kw...)
    sh = elasticGlobalSystem(:SH, prem, elasticRadialGrid(prem; h=H, region=:outerSolid); kw...)
end
println("systems: ", round(tsys, digits=1), " s, dofs P-SV ", size(psv.T, 1), ", SH ", size(sh.T, 1))

"dofs of the node nearest to depth d (upper zone on a discontinuity) and its depth"
function dofsAtDepth(sys, d)
    r = R - d; best = (Inf, 0, 0)
    for (iz, seg) in enumerate(sys.segments)
        seg.fluid && continue
        for (j, ξ) in enumerate(seg.ξ)
            δ = abs(ξ * R - r)
            δ <= best[1] + 1e-9 && (best = (δ, iz, j))
        end
    end
    _, iz, j = best
    return Tuple(sys.dofmap[iz][:, j]), R - sys.segments[iz].ξ[j] * R
end
recP = [dofsAtDepth(psv, d) for d in RDEPTHS]; recS = [dofsAtDepth(sh, d) for d in RDEPTHS]
println("receiver depths (grid nodes): ", [round(x[2], digits=3) for x in recP])

rad = get(ENV, "DS_SRC", "gamma") == "gamma" ? (method=:gamma, p=sourceOrderOf("OPT5"), gamma=gamma) :
    (method=:lagrange, p=parse(Int, get(ENV, "DS_SRC_P", "2")), gamma=nothing)
const TAG = get(ENV, "DS_TAG", "")
wP = sourceRadialWeights(psv, rs; rad...); ξs = wP.ξs
LP = complex.(-(1 / R) .* hcat(wP.B0[:, 1], wP.B1[:, 1], wP.B0[:, 2], wP.B1[:, 2]))
wS = sourceRadialWeights(sh, rs; rad...)
LS = complex.(-(1 / R) .* hcat(wS.B0[:, 1], wS.B1[:, 1]))

tlen = 3276.8; fmax = parse(Float64, get(ENV, "DS_FMAX", "0.05")); ωI = -log(1e-4) / tlen
ωs = [2π * k / tlen for k in 0:floor(Int, fmax * tlen)]; nω = length(ωs)
θr = deg2rad.(collect(θdeg)); nr = length(θr)
recTabs = [normalisedLegendre(LCAP, 2, θ) for θ in θr]
# source coefficients and harmonics per (l, m)
srcP = Dict{Tuple{Int,Int},NTuple{4,ComplexF64}}(); srcS = Dict{Tuple{Int,Int},NTuple{2,ComplexF64}}()
harm = Dict{Tuple{Int,Int},Any}()
for l in 0:LCAP, m in -min(l, 2):min(l, 2)
    c = poleSourceCoefficients(l, m, SRC)
    srcP[(l, m)] = (c.P[1] + c.P[3] / (R * ξs), c.P[2] / R, c.B[1] + c.B[3] / (R * ξs), c.B[2] / R)
    srcS[(l, m)] = (c.C[1] + c.C[3] / (R * ξs), c.C[2] / R)
    harm[(l, m)] = [vectorHarmonics(tab, l, m, π / 2) for tab in recTabs]
end
lmaxDepth(ω, d, ε) = d == DEPTH_S ? LCAP :
    min(LCAP, ceil(Int, ω * R / 2.5) + ceil(Int, log(1 / ε) / abs(log((R - d) / rs))))

rules = (:ref, :dsm, :depth)
nd = length(RDEPTHS)
mk() = Dict((r, id, p) => (ur=zeros(ComplexF64, nω, nr), uθ=zeros(ComplexF64, nω, nr), uφ=zeros(ComplexF64, nω, nr))
            for r in rules, id in 1:nd, p in (:psv, :sh))
OUTS = mk()
LUSED = Dict((r, id, p) => zeros(Int, nω) for r in rules, id in 1:nd, p in (:psv, :sh))
Threads.nthreads() > 1 && LinearAlgebra.BLAS.set_num_threads(1)
ndone = Threads.Atomic{Int}(0); t0 = time()
Threads.@threads :dynamic for iω in 1:nω
    ω = ωs[iω]; Ωc = (ω - im * ωI) * R
    Lref = [lmaxDepth(ω, d, 1e-10) for d in RDEPTHS]; Ldep = [lmaxDepth(ω, d, 1e-6) for d in RDEPTHS]
    lsuf = floor(Int, ω * R / VS_SURF - 0.5) + 1
    Lall = maximum(Lref)
    for part in (:psv, :sh)
        acc = [(ur=zeros(ComplexF64, nr), uθ=zeros(ComplexF64, nr), uφ=zeros(ComplexF64, nr)) for _ in 1:nd]
        snap!(rule, id, l) = begin
            o = OUTS[(rule, id, part)]
            o.ur[iω, :] .= acc[id].ur; o.uθ[iω, :] .= acc[id].uθ; o.uφ[iω, :] .= acc[id].uφ
            LUSED[(rule, id, part)][iω] = l
        end
        maxamp = -1.0; ismall = 0; dsmDone = false
        for l in 0:Lall
            # DSM test at the top of its l-loop: terms l' < l are kept
            if !dsmDone && ismall > 20
                for id in 1:nd; snap!(:dsm, id, l - 1); end
                dsmDone = true
            end
            for id in 1:nd
                l == Lref[id] + 1 && snap!(:ref, id, l - 1)
                l == Ldep[id] + 1 && snap!(:depth, id, l - 1)
            end
            (part === :sh && l == 0) && continue
            if part === :psv
                G = lu(anelasticOperator(psv, nothing, Ωc, ω, l)) \ LP
            else
                G = lu(anelasticOperator(sh, nothing, Ωc, ω, l)) \ LS
            end
            for m in -min(l, 2):min(l, 2)
                (part === :sh && m == 0) && continue
                if part === :psv
                    s = srcP[(l, m)]
                    gs = [sum(G[recP[id][1][f], j] * s[j] for j in 1:4) for id in 1:nd, f in 1:2]
                    amp = sqrt(abs2(gs[1, 1]) + abs2(gs[1, 2]))      # tipsv: |(U, V)| at the surface
                else
                    s = srcS[(l, m)]
                    gs = [sum(G[recS[id][1][1], j] * s[j] for j in 1:2) for id in 1:nd, f in 1:1]
                    amp = abs(gs[1, 1])                                # tish: |W| at the surface
                end
                amp > maxamp && (maxamp = amp)
                ratio = (amp != 0 && maxamp != 0) ? amp / maxamp : 0.0
                ismall = (ratio < RATL && l >= lsuf) ? ismall + 1 : 0
                hs = harm[(l, m)]
                for id in 1:nd, ir in 1:nr
                    Y, Bθ, Bφ, Cθ, Cφ = hs[ir]
                    if part === :psv
                        acc[id].ur[ir] += gs[id, 1] * Y; acc[id].uθ[ir] += gs[id, 2] * Bθ; acc[id].uφ[ir] += gs[id, 2] * Bφ
                    else
                        acc[id].uθ[ir] += gs[id, 1] * Cθ; acc[id].uφ[ir] += gs[id, 1] * Cφ
                    end
                end
            end
        end
        for id in 1:nd
            Lref[id] >= Lall && snap!(:ref, id, Lall)
            Ldep[id] >= Lall && snap!(:depth, id, Lall)
        end
        dsmDone || for id in 1:nd; snap!(:dsm, id, Lall); end
    end
    k = Threads.atomic_add!(ndone, 1) + 1
    (k % 10 == 0 || k == nω) && @printf("  %d/%d frequencies, %.0f s\n", k, nω, time() - t0)
end
tspec = time() - t0
spec(o) = (ω=ωs, ωI=ωI, tlen=tlen, θdeg=collect(θdeg), ur=o.ur, uθ=o.uθ, uφ=o.uφ)
tot(r, id) = (a = OUTS[(r, id, :psv)]; b = OUTS[(r, id, :sh)];
    spec((ur=a.ur .+ b.ur, uθ=a.uθ .+ b.uθ, uφ=a.uφ .+ b.uφ)))
res = Dict{String,Any}("RDEPTHS" => RDEPTHS, "recDepths" => [x[2] for x in recP], "H" => H,
    "tspec" => tspec, "tsys" => tsys, "nthreads" => Threads.nthreads())
for r in rules, id in 1:nd
    res["$(r)_$(id)"] = tot(r, id)
    res["$(r)_$(id)_psv"] = spec(OUTS[(r, id, :psv)]); res["$(r)_$(id)_sh"] = spec(OUTS[(r, id, :sh)])
    res["L_$(r)_$(id)_psv"] = LUSED[(r, id, :psv)]; res["L_$(r)_$(id)_sh"] = LUSED[(r, id, :sh)]
end
mkpath(joinpath(flexopt_root, "data", "deepSource"))
jldsave(joinpath(flexopt_root, "data", "deepSource", "deep$(round(Int, DEPTH_S))_OPT5_h$(H)$(TAG).jld2"); res)
println("spectra: ", round(tspec, digits=1), " s on ", Threads.nthreads(), " threads; saved")
