#!/usr/bin/env julia
#
# helpers/cmame/paper_figures/sphericalData.jl   (Claude-authored, Dec 2026; nothing is recomputed)
#
# Collects, for fig_spherical1D_illustration (make_illustrations.jl), what already exists on disk
# from the IPGP-ERI workshop runs of dev/spherical1Delastic (Oct 2026):
#   * the cached p8 spectra of flexOPT (PREM, moment tensor at 500 km, f <= 0.05 Hz), in the main
#     checkout data/dev/spherical1Delastic/p8_spectra_*.jld2 (the cache file holds no parameters:
#     each file is identified by its P-SV misfit against tipsv re = 1e-5, as printed in p8.log);
#   * the classic DSM spectra (tipsv + tish, zero frequency included) of tmp/classicDSM_out/conv500;
#   * the same classic codes without / with the zero frequency (tmp/classicDSM_out/elastic vs
#     dc_elastic, source at 590 km), for the omega = 0 illustration;
#   * PREM (tmp/classicDSM_out/inputs/PREM.psv.model, DSM polynomial format).
# Time series exactly as shTimeSeries in dev/spherical1Delastic/lib/sphericalTI_SH_step3b.jl
# (np = 4096, cosine taper over the top 20 % of the band, exp(omega_I t) undone).
#
# Usage (repository root):  julia --project=. helpers/cmame/paper_figures/sphericalData.jl
# ENV FLEXOPT_MAIN: checkout holding data/ and tmp/ (default: the main checkout of this worktree).
# Output: helpers/cmame/paper_figures/data/spherical/spherical_traces.jld2

import Pkg
Pkg.activate(normpath(joinpath(@__DIR__, "..", "..", "..")))
using JLD2, Printf, LinearAlgebra

root = normpath(joinpath(@__DIR__, "..", "..", ".."))
MAIN = get(ENV, "FLEXOPT_MAIN", occursin("/.claude/worktrees/", root) ? normpath(joinpath(root, "..", "..", "..")) : root)
CACHE = joinpath(MAIN, "data", "dev", "spherical1Delastic")
CLASSIC = joinpath(MAIN, "tmp", "classicDSM_out")
θdeg = collect(10:10:170)

function readClassicSpc(path)
    L = readlines(path)
    tlen = parse(Float64, strip(L[2])); ωI = parse(Float64, split(L[4])[1])
    idx = Int[]; rows = Vector{ComplexF64}[]
    k = 6
    while k + 2 <= length(L) && !isempty(strip(L[k]))
        a = split(L[k]); b = split(L[k+1]); c = split(L[k+2])
        push!(idx, parse(Int, a[1]))
        push!(rows, [complex(parse(Float64, a[2]), parse(Float64, a[3])),
                     complex(parse(Float64, b[1]), parse(Float64, b[2])),
                     complex(parse(Float64, c[1]), parse(Float64, c[2]))])
        k += 3
    end
    (tlen=tlen, ωI=ωI, idx=idx, u=permutedims(reduce(hcat, rows)))
end
function classicSpectra(dir, θdeg, parts)
    s1 = readClassicSpc(joinpath(dir, @sprintf("%s_%03d.spc", parts[1], θdeg[1])))
    nω = length(s1.idx); nr = length(θdeg)
    ur = zeros(ComplexF64, nω, nr); uθ = zeros(ComplexF64, nω, nr); uφ = zeros(ComplexF64, nω, nr)
    for (ir, θ) in enumerate(θdeg), part in parts
        s = readClassicSpc(joinpath(dir, @sprintf("%s_%03d.spc", part, θ)))
        ur[:, ir] .+= s.u[:, 1]; uθ[:, ir] .+= s.u[:, 2]; uφ[:, ir] .+= s.u[:, 3]
    end
    (ω=2π .* s1.idx ./ s1.tlen, ωI=s1.ωI, tlen=s1.tlen, ur=ur, uθ=uθ, uφ=uφ)
end
function misfit(A, B)
    num = 0.0; den = 0.0
    for c in (:ur, :uθ, :uφ)
        a = getfield(A, c); b = getfield(B, c); n = min(size(a, 1), size(b, 1))
        num += sum(abs2, a[1:n, :] .- b[1:n, :]); den += sum(abs2, b[1:n, :])
    end
    sqrt(num / den)
end
function timeSeries(spec, component; np=4096, taper=0.2)
    U = getfield(spec, component); nω = length(spec.ω)
    w = ones(nω)
    k0 = floor(Int, (1 - taper) * (nω - 1))
    for k in k0:nω-1
        w[k+1] = 0.5 * (1 + cos(π * (k - k0) / max(1, nω - 1 - k0)))
    end
    dt = spec.tlen / np; t = collect(0:np-1) .* dt; Δω = 2π / spec.tlen
    tr = zeros(np, size(U, 2))
    for ir in 1:size(U, 2), (it, tt) in enumerate(t)
        acc = 0.5 * real(w[1] * U[1, ir])
        for k in 2:nω
            acc += real(w[k] * U[k, ir] * cis(spec.ω[k] * tt))
        end
        tr[it, ir] = acc * Δω / π * exp(spec.ωI * tt)
    end
    (t=t, traces=tr)
end
traces3(spec) = Dict("Z" => timeSeries(spec, :ur), "R" => timeSeries(spec, :uθ), "T" => timeSeries(spec, :uφ))
total(p, s) = (ω=p.ω, ωI=p.ωI, tlen=p.tlen, ur=p.ur .+ s.ur, uθ=p.uθ .+ s.uθ, uφ=p.uφ .+ s.uφ)

# ---- classic DSM, zero frequency included (P-SV: tipsv, SH: tish)
cl = Dict(re => (psv=classicSpectra(joinpath(CLASSIC, "conv500", "re_$(re)_psv"), θdeg, ("psv",)),
                 sh=classicSpectra(joinpath(CLASSIC, "conv500", "re_$(re)_sh"), θdeg, ("sh",)))
          for re in ("1e-3", "1e-5"))
gridClassic = Dict(re => (psv=parse(Float64, strip(read(joinpath(CLASSIC, "conv500", "re_$(re)_psv", "grid.txt"), String))),
                         sh=parse(Float64, strip(read(joinpath(CLASSIC, "conv500", "re_$(re)_sh", "grid.txt"), String))))
                   for re in ("1e-3", "1e-5"))

# ---- flexOPT p8 caches, identified by their P-SV misfit vs tipsv re = 1e-5 (p8.log)
p8log = Dict(("DSMconv", 20.0) => 4.226e-01, ("DSMconv", 10.0) => 2.342e-01, ("DSMconv", 5.0) => 6.890e-02,
             ("OPT3", 20.0) => 4.402e-01, ("OPT3", 10.0) => 2.437e-01, ("OPT3", 5.0) => 7.186e-02,
             ("OPT5", 20.0) => 1.882e-02, ("OPT5", 10.0) => 5.842e-03, ("OPT5", 5.0) => 4.720e-04,
             ("OPT5", 2.5) => 4.417e-05)
ours = Dict{Tuple{String,Float64},Any}()
for f in filter(x -> startswith(x, "p8_spectra_"), readdir(CACHE))
    d = load(joinpath(CACHE, f))
    e = misfit(d["psv"], cl["1e-5"].psv)
    key, val = argmin(kv -> abs(log(e / kv[2])), collect(p8log))
    abs(log(e / val)) < 0.01 || (println("  ", f, ": misfit ", e, " matches nothing in p8.log"); continue)
    ours[key] = (psv=d["psv"], sh=d["sh"], nd_psv=d["nd_psv"], nd_sh=d["nd_sh"], file=f)
    @printf("  %-26s -> %-7s h = %4.1f km  (P-SV misfit %.3e, log %.3e, %d / %d dofs)\n",
            f, key[1], key[2], e, val, d["nd_psv"], d["nd_sh"])
end
haskey(ours, ("OPT5", 10.0)) || error("OPT5 h = 10 km spectra not found in $CACHE")

out = Dict{String,Any}("θdeg" => θdeg, "source" => "Mxx... = (1, 0.6, -0.8, -0.3, 0.4, -0.7), depth 500 km",
    "classic_re1e-3" => traces3(total(cl["1e-3"].psv, cl["1e-3"].sh)),
    "classic_re1e-5" => traces3(total(cl["1e-5"].psv, cl["1e-5"].sh)),
    "grid_classic" => Dict(k => Dict("psv" => v.psv, "sh" => v.sh) for (k, v) in gridClassic))
for (sc, h) in (("OPT5", 10.0), ("OPT5", 5.0), ("OPT3", 10.0), ("DSMconv", 10.0))
    haskey(ours, (sc, h)) || continue
    o = ours[(sc, h)]
    out["$(sc)_h$(h)"] = traces3(total(o.psv, o.sh))
    out["misfit_$(sc)_h$(h)"] = Dict("psv" => misfit(o.psv, cl["1e-5"].psv), "sh_vs_OPT5_2.5" =>
        haskey(ours, ("OPT5", 2.5)) ? misfit(o.sh, ours[("OPT5", 2.5)].sh) : NaN)
end
out["misfit_classic_re1e-3"] = Dict("psv" => misfit(cl["1e-3"].psv, cl["1e-5"].psv),
    "sh_vs_OPT5_2.5" => haskey(ours, ("OPT5", 2.5)) ? misfit(cl["1e-3"].sh, ours[("OPT5", 2.5)].sh) : NaN)

# ---- zero frequency: classic codes as distributed (i = 0 skipped) vs with i = 0 (source 590 km)
zf = Dict{String,Any}()
for (tag, dir) in (("without", "elastic"), ("with", "dc_elastic"))
    s = classicSpectra(joinpath(CLASSIC, dir), θdeg, ("psv", "sh"))
    zf[tag] = traces3(s)
end
out["zeroFrequency"] = zf

# ---- PREM (DSM polynomial format, x = r / 6371 km)
function readPREM(path)
    L = [l for l in readlines(path) if !startswith(strip(l), "#") && !isempty(strip(l))]
    nz = parse(Int, split(L[1])[1]); zones = NamedTuple[]
    k = 2
    for _ in 1:nz
        a = parse.(Float64, split(L[k]))
        rb, rt = a[1], a[2]; ρ = a[3:6]
        c = [parse.(Float64, split(L[k+j]))[1:4] for j in 1:5]
        push!(zones, (rb=rb, rt=rt, ρ=ρ, vpv=c[1], vph=c[2], vsv=c[3], vsh=c[4]))
        k += 6
    end
    zones
end
prem = readPREM(joinpath(CLASSIC, "inputs", "PREM.psv.model"))
poly(c, x) = c[1] + c[2] * x + c[3] * x^2 + c[4] * x^3
r = Float64[]; vp = Float64[]; vs = Float64[]; ρ = Float64[]
for zn in prem, rr in range(zn.rb, zn.rt; length=60)
    x = rr / 6371.0
    push!(r, rr); push!(vp, poly(zn.vpv, x)); push!(vs, poly(zn.vsv, x)); push!(ρ, poly(zn.ρ, x))
end
# radial nodes of flexOPT's grid (elasticRadialGrid in dev/spherical1Delastic/lib/elastic1D.jl:
# every zone split into max(ceil(thickness / h), 12) equal intervals)
gridNodes(h) = sort(unique(vcat([collect(range(zn.rb, zn.rt; length=max(ceil(Int, (zn.rt - zn.rb) / h), 12) + 1))
                                 for zn in prem]...)))
out["prem"] = Dict("r" => r, "vp" => vp, "vs" => vs, "rho" => ρ,
    "discontinuities" => unique(vcat([zn.rb for zn in prem], [zn.rt for zn in prem])),
    "nodes_h10" => gridNodes(10.0), "nodes_h5" => gridNodes(5.0))

mkpath(joinpath(@__DIR__, "data", "spherical"))
jldsave(joinpath(@__DIR__, "data", "spherical", "spherical_traces.jld2"); data=out)
println("-> ", joinpath(@__DIR__, "data", "spherical", "spherical_traces.jld2"))
