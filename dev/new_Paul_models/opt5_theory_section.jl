# dev/new_Paul_models/opt5_theory_section.jl -- record section of an OPT5 PREM run (raw wiggles, one gain per
# component, no normalisation) with the PREM ray-theory times of P, PcP, S, ScS (τ–p, dev/raytheory) on top,
# for Nobu to judge the fit by eye.
#   julia --project=. dev/new_Paul_models/opt5_theory_section.jl [run.jld2]   (default: the dx 10 km ghost run)
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
import Pkg; Pkg.activate(flexopt_root; io = devnull)
using JLD2, Printf, CairoMakie
include(joinpath(flexopt_root, "dev", "raytheory", "lib", "rayTheory.jl"))
prem = readDSMModel(joinpath(flexopt_root, "dataInput", "model", "earth", "PREM.psv.model"))
dir = joinpath(flexopt_root, "data", "dev", "new_Paul_models")
file = isempty(ARGS) ? joinpath(dir, "opt5_PREM_north_f5e26d19.jld2") : ARGS[1]
r = JLD2.load(file); t = r["time"]; dxkm = get(r, "dx", 0) / 1e3
depth = 200.0                                         # km, as in opt5_theory_times.jl
Δsta(i) = 2.0 * (i - 1)                               # station i at 2(i − 1)° from station 0
stations = [i for i in 1:size(r["uVert"], 2) if 4 <= Δsta(i) <= 180 && round(Int, Δsta(i)) % 4 == 0]
phases = [("P", :firebrick), ("PcP", :darkorange), ("S", :royalblue), ("ScS", :seagreen)]
curve(ph) = (Δs = Float64[]; Ts = Float64[];
    for Δ in 1.0:0.5:180.0
        a = try taupArrivals(prem, ph, depth, Δ) catch; [] end
        isempty(a) && continue; push!(Δs, Δ); push!(Ts, a[1].time)
    end; (Δs, Ts))
curves = Dict(ph => curve(ph) for (ph, _) in phases)

fig = Figure(size = (1500, 1150))
for (col, (comp, lab)) in enumerate((("uVert", "vertical"), ("uHoriz", "horizontal")))
    U = r[comp][:, stations]
    gain = 3.2 / maximum(abs, U[:, [k for (k, i) in enumerate(stations) if Δsta(i) >= 20]])   # one gain, set at ≥ 20°
    ax = Axis(fig[1, col]; xlabel = "time (s)", ylabel = "epicentral distance (°)",
        title = @sprintf("OPT5 PREM, dx %.0f km, %s: raw traces (one gain), PREM ray times", dxkm, lab))
    for (k, i) in enumerate(stations)
        lines!(ax, t, Δsta(i) .+ gain .* U[:, k]; color = :black, linewidth = 0.6)
    end
    for (ph, c) in phases
        Δs, Ts = curves[ph]
        isempty(Δs) || lines!(ax, Ts, Δs; color = (c, 0.85), linewidth = 1.6, label = ph)
    end
    xlims!(ax, 0, t[end]); ylims!(ax, 0, 184)
    col == 1 && axislegend(ax; position = :rb)
end
Label(fig[0, :], "Source at 200 km depth (north pole of the disk); black: OPT5 displacement, raw, one gain per component " *
      "(set on the traces beyond 20°); colour: PREM τ–p times (great-circle plane)"; fontsize = 13)
out = joinpath(@__DIR__, "outputs", "synthetics_opt5", @sprintf("opt5_PREM_theory_section_dx%.0f", dxkm))
save(out * ".png", fig; px_per_unit = 2); save(out * ".pdf", fig)
println("saved ", out, ".png/.pdf")
