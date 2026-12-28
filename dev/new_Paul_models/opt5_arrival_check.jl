# dev/new_Paul_models/opt5_arrival_check.jl -- arrival times of the OPT5 (surface = :ghost) PREM synthetics against
# PREM ray theory (τ–p, dev/raytheory; in a disk with v(r) the rays and travel times are those of the sphere's
# great-circle plane), and the same picks on the FD3 run for reference. Not a stage.
#   julia --project=. dev/new_Paul_models/opt5_arrival_check.jl
# Picks (ground velocity, own trace): onset = first time |v| > 10 % of the maximum of |v| in [T − 20, T + 70] s,
# peak = time of that maximum; reported minus the PREM time T (the source moment rate is a Gaussian centred at
# t0 = 1.5 × period = 45 s of half width period/π ≈ 9.5 s, so a perfect record gives onset − T ≈ 25–35 s, peak − T ≈ 45–55 s
# in 2-D (cylindrical tail); compare codes through the same pick).
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
import Pkg; Pkg.activate(flexopt_root; io = devnull)
using JLD2, Printf
include(joinpath(flexopt_root, "dev", "raytheory", "lib", "rayTheory.jl"))
prem = readDSMModel(joinpath(flexopt_root, "dataInput", "model", "earth", "PREM.psv.model"))
dirs = [joinpath(flexopt_root, "data", "dev", "new_Paul_models"), "/Users/nobuaki/Documents/Github/flexOPT/data/dev/new_Paul_models"]
runs = Tuple{String,Dict}[]
for d in dirs, f in readdir(d)
    (startswith(f, "opt5_PREM_north_") || startswith(f, "fd3_PREM_north_")) && endswith(f, ".jld2") || continue
    r = JLD2.load(joinpath(d, f)); haskey(r, "time") || continue
    lab = startswith(f, "fd3") ? "FD3 dx $(round(Int, get(r, "dx", 10e3) / 1e3)) km" :
        "OPT5 $(get(r, "surface", "?")) dx $(round(Int, get(r, "dx", 0) / 1e3)) km"
    any(x -> x[1] == lab, runs) && continue
    push!(runs, (lab, r))
end
Δgrid = 10.0:2.0:96.0
phases = ["P", "S", "PcP", "ScS"]
T = Dict(ph => Float64[] for ph in phases)
for ph in phases, Δ in Δgrid
    arr = try taupArrivals(prem, ph, 200.0, Δ) catch; [] end
    push!(T[ph], isempty(arr) ? NaN : arr[1].time)
end
stationOf(Δ) = round(Int, Δ / 2) + 1                        # φ = 0, 2, 4, … (north source at φ = 0)
function picks(v, t, Tp)
    idx = findall(x -> Tp - 20 <= x <= Tp + 70, t); isempty(idx) && return (NaN, NaN)
    a = abs.(v[idx]); m, k = findmax(a); m > 0 || return (NaN, NaN)
    j = findfirst(>(0.1m), a)
    return (t[idx[j]] - Tp, t[idx[k]] - Tp)
end
for (ph, comp) in (("P", "uVert"), ("S", "uHoriz"), ("PcP", "uVert"), ("ScS", "uHoriz"))
    @printf("\n%s (%s): onset − T / peak − T in s, by distance\n", ph, comp)
    for (lab, r) in sort(runs, by = first)
        t = r["time"]; u = r[comp]; dt = t[2] - t[1]
        print(rpad(lab, 22))
        on = Float64[]; pk = Float64[]
        for (i, Δ) in enumerate(Δgrid)
            Tp = T[ph][i]; isfinite(Tp) || continue
            (ph in ("PcP", "ScS")) && Δ > 40 && continue          # core reflections: only where they are separated
            Tp + 70 > t[end] && continue
            v = diff(u[:, stationOf(Δ)]) ./ dt; tv = t[1:end-1] .+ dt / 2
            o, p = picks(v, tv, Tp); push!(on, o); push!(pk, p)
        end
        med(x) = (y = sort(filter(isfinite, x)); isempty(y) ? NaN : y[cld(length(y), 2)])
        @printf(" median onset %+6.1f  peak %+6.1f  (%d stations)\n", med(on), med(pk), count(isfinite, on))
    end
end
