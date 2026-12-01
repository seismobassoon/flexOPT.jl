# dev/rawil_dec2026/bridge/toFlexOPT.jl -- netCDF -> raw binary, run in the ValaisRawilWaves environment
#
# flexOPT has no netCDF reader and must not get one only for this benchmark, and
# the VRW environment must not get flexOPT (benchmark/AGENTS.md: two environments
# that exchange files). This script, run with VRW's environment, writes
#   <rawdir>/x.f64 y.f64 z.f64          grid (km), column vectors
#   <rawdir>/vp.f32 vs.f32 rho.f32 qp.f32 qs.f32 phase.i8   (x, y, z) Julia order
#   <rawdir>/shape.txt                  "nx ny nz"
#   <rawdir>/source.csv stf.csv stations.csv   copied as they are
#   <rawdir>/reference/<run>/{time.f64, velocity.f64, names.txt, shape.txt}
#        for every benchmark/reference/*.nc (velocity (time, component, station), m/s)
#
#   cd ~/Documents/Github/ValaisRawilWaves
#   julia +1.13 --project=. ../flexOPT/dev/rawil_dec2026/bridge/toFlexOPT.jl output/export_2km output/flexopt_raw_2km
using NCDatasets

length(ARGS) == 2 || error("usage: toFlexOPT.jl <exportdir> <rawdir>  (run with --project=<ValaisRawilWaves>)")
exportdir, rawdir = ARGS
vrw = dirname(Base.active_project())
isfile(joinpath(vrw, "benchmark", "compare.jl")) || error("run with --project=<ValaisRawilWaves> (active: $vrw)")
mkpath(rawdir)
numeric(a, T) = T.(coalesce.(Array(a), T(NaN)))

NCDataset(joinpath(exportdir, "model.nc")) do ds
    for v in ("x", "y", "z")
        write(joinpath(rawdir, "$v.f64"), numeric(ds[v], Float64))
    end
    for v in ("vp", "vs", "rho", "qp", "qs")
        write(joinpath(rawdir, "$v.f32"), numeric(ds[v], Float32))
    end
    phase = Int8.(coalesce.(Array(ds["phase"]), Int8(0)))
    write(joinpath(rawdir, "phase.i8"), phase)
    open(io -> println(io, join(size(phase), " ")), joinpath(rawdir, "shape.txt"), "w")
    println("model ", join(size(phase), " × "), " -> ", rawdir)
end
for f in ("source.csv", "stf.csv", "stations.csv")
    cp(joinpath(exportdir, f), joinpath(rawdir, f); force=true)
end

for file in sort(filter(endswith(".nc"), readdir(joinpath(vrw, "benchmark", "reference"))))
    run = splitext(file)[1]
    out = joinpath(rawdir, "reference", run)
    mkpath(out)
    NCDataset(joinpath(vrw, "benchmark", "reference", file)) do ds
        t = numeric(ds["time"], Float64)
        v = numeric(ds["velocity"], Float64)            # (time, component, station)
        names = [String(n) for n in ds["station_name"][:]]
        haskey(ds, "component_name") && @assert String.(ds["component_name"][:]) == ["x", "y", "z"]
        write(joinpath(out, "time.f64"), t)
        write(joinpath(out, "velocity.f64"), v)
        open(io -> foreach(n -> println(io, n), names), joinpath(out, "names.txt"), "w")
        open(io -> println(io, join(size(v), " ")), joinpath(out, "shape.txt"), "w")
        println("reference ", run, ": ", join(size(v), " × "))
    end
end
