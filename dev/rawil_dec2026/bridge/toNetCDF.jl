# dev/rawil_dec2026/bridge/toNetCDF.jl -- flexOPT traces (raw binary) -> netCDF for benchmark/compare.jl
#
# Reads <tracesdir>/{time.f64, velocity.f64, names.txt, shape.txt} written by
# step3 of dev/rawil_dec2026 and writes the layout of benchmark/reference/*.nc:
# time(time) [s], station_name(station), component_name(component) = x y z,
# velocity(time, component, station) [m/s]. Run in the ValaisRawilWaves environment:
#
#   cd ~/Documents/Github/ValaisRawilWaves
#   julia +1.13 --project=. ../flexOPT/dev/rawil_dec2026/bridge/toNetCDF.jl <tracesdir> output/flexopt_2km.nc
using NCDatasets

length(ARGS) == 2 || error("usage: toNetCDF.jl <tracesdir> <out.nc>")
dir, outfile = ARGS
nt, nc, ns = parse.(Int, split(readline(joinpath(dir, "shape.txt"))))
t = read!(joinpath(dir, "time.f64"), zeros(nt))
v = read!(joinpath(dir, "velocity.f64"), zeros(nt, nc, ns))
names = filter(!isempty, readlines(joinpath(dir, "names.txt")))
@assert nc == 3 && length(names) == ns
isfile(outfile) && rm(outfile)
NCDataset(outfile, "c") do ds
    ds.attrib["title"] = "flexOPT.jl OPT3 run of the Rawil benchmark ($(basename(dir)))"
    defVar(ds, "time", t, ("time",); attrib=["units" => "s"])
    defVar(ds, "station_name", names, ("station",))
    defVar(ds, "component_name", ["x", "y", "z"], ("component",))
    defVar(ds, "velocity", v, ("time", "component", "station");
        attrib=["units" => "m/s", "long_name" => "ground velocity, x east, y north, z up"])
end
println("traces ", nt, " × ", nc, " × ", ns, " -> ", outfile)
