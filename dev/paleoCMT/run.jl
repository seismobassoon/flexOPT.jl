# dev/paleoCMT/run.jl — CMT / double-couple inversion of paleo-seismograms with RSGT Green's functions
#
#   cd ~/Documents/Github/flexOPT
#   julia --project=. -t auto dev/paleoCMT/run.jl dev/paleoCMT/events/bulnay1905.toml --model=PREM
#   options: --model=PREM|iasp  --out=DIR  --data=DIR  --quick (one half-duration, coarse DCs)
#
# Needs only JLD2 + CairoMakie (+ stdlib) and the RSGT reader dev/moonRSGT/lib/moonSynthetics.jl;
# no solver is run.  The RSGT catalogue comes from digitisation/rsgt_mongolia.jl (build step).

include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))       # repo root + Pkg.activate
include(joinpath(@__DIR__, "lib", "paleoData.jl"))
include(joinpath(@__DIR__, "lib", "paleoGreen.jl"))
include(joinpath(@__DIR__, "lib", "paleoInversion.jl"))
include(joinpath(@__DIR__, "lib", "paleoPlots.jl"))
using Printf, TOML

pos = filter(a -> !startswith(a, "--"), ARGS)
opt = Dict(begin kv = split(a[3:end], '='; limit=2); kv[1] => (length(kv) == 2 ? kv[2] : "true") end for a in ARGS if startswith(a, "--"))
evfile = isempty(pos) ? joinpath(@__DIR__, "events", "bulnay1905.toml") : pos[1]
model = get(opt, "model", "PREM")

cfg, traces, dataDir = loadEvent(evfile; dataDir=get(opt, "data", nothing))
if haskey(opt, "quick")
    cfg["source"]["half_durations"] = [cfg["source"]["half_durations"][1]]
    cfg["mechanisms"] = Dict("dstrike" => 30, "ddip" => 20, "drake" => 45, "dipmin" => 30)
end
catfile = expanduser(replace(cfg["paths"]["rsgt"], "{model}" => model))
outdir = expanduser(get(opt, "out", joinpath(cfg["paths"]["out_dir"], model)))
mkpath(outdir)
println("paleoCMT: ", cfg["event"]["name"], ", model ", model, ", ", length(traces), " traces: ", join([t.name for t in traces], ", "))
println("RSGT catalogue: ", catfile)
cat = loadRSGT(catfile)
println("catalogue depths (km): ", cat.depths)

res = runGrid(cat, cfg, traces)
b = res.best
@printf("\nBEST: lat %.2f lon %.2f depth %g km, half-duration %g s, DC %g/%g/%g, misfit %.3f\n",
        b.lat, b.lon, b.depth, b.halfDuration, b.strike, b.dip, b.rake, b.misfit)
for (tr, c, l) in zip(traces, b.cc, b.lags)
    @printf("   %-14s cc %.2f  shift %+4d s\n", tr.name, c, l)
end
if !isnothing(res.linear.M)
    M0, Mw = momentMagnitude(res.linear.M)
    @printf("linear MT (%s, %d calibrated traces): Mw %.2f, variance reduction %.2f\n",
            cfg["source"]["deviatoric"] ? "deviatoric" : "full", res.linear.n, Mw, res.linear.varred)
end

# ---------------------------------------------------------------- outputs
open(joinpath(outdir, "result.toml"), "w") do io
    d = Dict("model" => model, "event" => cfg["event"]["name"], "catalogue" => catfile,
             "best" => Dict("lat" => b.lat, "lon" => b.lon, "depth_km" => b.depth, "half_duration_s" => b.halfDuration,
                            "strike" => b.strike, "dip" => b.dip, "rake" => b.rake, "misfit" => b.misfit,
                            "cc" => Dict(t.name => c for (t, c) in zip(traces, b.cc)),
                            "shift_s" => Dict(t.name => l for (t, l) in zip(traces, b.lags))))
    if !isnothing(res.linear.M)
        M0, Mw = momentMagnitude(res.linear.M)
        d["linear_MT"] = Dict("order" => "Mrr,Mrtheta,Mrphi,Mthetatheta,Mthetaphi,Mphiphi (N.m)", "M" => collect(res.linear.M),
                              "M0" => M0, "Mw" => Mw, "variance_reduction" => res.linear.varred)
    end
    TOML.print(io, d)
end
open(joinpath(outdir, "misfit_cube.csv"), "w") do io
    println(io, "half_duration_s,depth_km,lat,lon,misfit,strike,dip,rake")
    for (ih, hd) in enumerate(res.halfDurations), (id, z) in enumerate(res.depths), (ia, la) in enumerate(res.lats), (io_, lo) in enumerate(res.lons)
        m = res.mech[id, ia, io_, ih, :]
        @printf(io, "%g,%g,%g,%g,%.5f,%g,%g,%g\n", hd, z, la, lo, res.misfit[id, ia, io_, ih], m...)
    end
end
ttl = "$(cfg["event"]["name"]) — RSGT $model"
plotMisfitMaps(res, joinpath(outdir, "misfit_maps.png"); title=ttl * @sprintf(", demi-durée %g s", b.halfDuration))
plotFits(res, traces, joinpath(outdir, "fits.png"); title=ttl * @sprintf(" — %g/%g/%g à %.2f°N %.2f°E, %g km", b.strike, b.dip, b.rake, b.lat, b.lon, b.depth))
println("outputs in ", outdir)
