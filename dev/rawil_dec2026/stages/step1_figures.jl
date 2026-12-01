# dev/rawil_dec2026/stages/step1_figures.jl -- check figures of the input:
# rock-top map + stations + source, Vs sections through the source, source time function.

isrc = clamp(round(Int, (srcE - xKm[1]) / dxKm) + 1, 1, Nx)
jsrc = clamp(round(Int, (srcN - yKm[1]) / dxKm) + 1, 1, Ny)
vsPlot = copy(vsKm); vsPlot[.!solidMask] .= NaN

fig = Figure(size=(1500, 1000))
axM = Axis(fig[1, 1]; aspect=DataAspect(), xlabel="E (km, LV95)", ylabel="N (km, LV95)",
    title=@sprintf("rock top (km), dx = %.2f km", dxKm))
hm = heatmap!(axM, xKm, yKm, surfaceElevationKm; colormap=:terrain)
Colorbar(fig[1, 2], hm)
scatter!(axM, stationE, stationN; color=:black, marker=:utriangle, markersize=9)
text!(axM, stationE, stationN; text=stationNames, fontsize=8, offset=(4, 2))
scatter!(axM, [srcE], [srcN]; color=:red, marker=:star5, markersize=18)
hlines!(axM, [yKm[jsrc]]; color=:red, linestyle=:dash); vlines!(axM, [xKm[isrc]]; color=:red, linestyle=:dash)

axT = Axis(fig[1, 3]; xlabel="time (s)", ylabel="fraction", title="source: moment rate stf (×0.3) and Mt = ∫stf")
lines!(axT, stfT, 0.3 .* stfV ./ maximum(stfV); color=:gray, label="stf (scaled)")
lines!(axT, stfT, momentFraction; color=:black, label="Mt")
axislegend(axT; position=:rb)

vsRange = (minimum(vsKm[solidMask]), maximum(vsKm[solidMask]))
axE = Axis(fig[2, 1:3]; xlabel="E (km)", ylabel="z (km)", title=@sprintf("Vs (km/s) along N = %.1f km (through the source)", yKm[jsrc]))
hE = heatmap!(axE, xKm, zKm, vsPlot[:, jsrc, :]; colormap=:viridis, colorrange=vsRange, nan_color=:white)
scatter!(axE, [srcE], [srcZ]; color=:red, marker=:star5, markersize=16)
axN = Axis(fig[3, 1:3]; xlabel="N (km)", ylabel="z (km)", title=@sprintf("Vs (km/s) along E = %.1f km (through the source)", xKm[isrc]))
heatmap!(axN, yKm, zKm, vsPlot[isrc, :, :]; colormap=:viridis, colorrange=vsRange, nan_color=:white)
scatter!(axN, [srcN], [srcZ]; color=:red, marker=:star5, markersize=16)
Colorbar(fig[2:3, 4], hE; label="Vs (km/s)")
devSave(fig, "model_overview_$(rawilCase)")
