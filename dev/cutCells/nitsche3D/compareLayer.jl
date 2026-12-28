# dev/cutCells/nitsche3D/compareLayer.jl <run logs...>: raw misfits of layer3D runs (set ph) against SPECFEM3D 0.5 km (Claude, 21 Dec 2026)
# relative L2 over the three components, mean over the nine receivers of a line, window of helpers/cmame/paper_figures/make_ph3D.jl
ENV["CMAME_3D_SET"] = "ph"
src = read(joinpath(@__DIR__, "..", "..", "..", "helpers", "cmame", "paper_figures", "make_ph3D.jl"), String)
helpersPart = replace(split(split(src, "function windowEnd")[2], "sfTag(el, np)")[1], r"^" => "function windowEnd"; count=1)
import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."); io=devnull)
using JLD2, Printf, Statistics
include(joinpath(@__DIR__, "..", "geometryCases3D.jl")); include_string(Main, helpersPart)
R = load(joinpath(@__DIR__, "..", "outputs", "references", "specfem3d_layer3D_el500m_np8_ph.jld2"))
for f in ARGS
    m = match(r"-> (\S+run3D_[0-9a-f]+\.jld2)", read(f, String)); m === nothing && (println(basename(f), ": no result"); continue)
    d = load(m[1]); d = haskey(d, "traces") ? d : first(values(d)); e = lineErrors("layer3D", d, R)
    @printf("%-42s deep (4 km) %.2f %%   shallow (1 km) %.2f %%\n", basename(f), 100e["deep"], 100e["shallow"])
end
