# dev/asama_dec2026/stages/model_figures.jl -- figures of STEP 1 (outputs/model_<case>/)
#   model_map        topography h(x, y) in the box frame, CRUST1.0 Moho, NIED coverage
#   model_sections   Vp and Vs along the E-W line through the summit, models A, B, C
#   model_slices     Vs at 1, 3, 6 km below sea level, models A, B, C
#   model_profiles   1-D Vp, Vs, ρ under the summit, models A, B, C (+ the clamp of the waves)

xKm, yKm, zKm = xBox ./ 1e3, yBox ./ 1e3, zBox ./ 1e3
hBox = [surfaceAt(x, y) for x in xBox, y in yBox]
masked(f) = (g = Float64.(f); g[airModel] .= NaN; g)
"Piecewise-constant profile: node k holds v[k] over z[k] ± dz/2 (x = value, y = z)."
function stepCurve(v, z)
    h = (z[2] - z[1]) / 2
    xs = Float64[]; ys = Float64[]
    for k in eachindex(v)
        isfinite(v[k]) || continue
        push!(xs, v[k], v[k]); push!(ys, z[k] - h, z[k] + h)
    end
    xs, ys
end

# ---- map
let
fig = Figure(size=(1500, 520))
ax = Axis(fig[1, 1]; title="surface h(x, y) in the box frame (m)", xlabel="x east (km)", ylabel="y north (km)", aspect=DataAspect())
hm = heatmap!(ax, xKm, yKm, hBox; colormap=:terrain); Colorbar(fig[2, 1], hm; vertical=false)
contour!(ax, xKm, yKm, hBox; levels=0:250:3000, color=(:black, 0.4), linewidth=0.5)
scatter!(ax, [0.0], [0.0]; marker=:utriangle, color=:red, markersize=14)
ax = Axis(fig[1, 2]; title="CRUST1.0 Moho depth (km), bilinear between 1° cells", xlabel="x east (km)", aspect=DataAspect())
hm = heatmap!(ax, xKm, yKm, modelResult["mohoKm"]; colormap=:viridis); Colorbar(fig[2, 2], hm; vertical=false)
niedFrac = [count(@view(niedMask[i, j, :])) / max(1, count(@view(solidModel[i, j, :]))) for i in 1:Nx, j in 1:Ny]
ax = Axis(fig[1, 3]; title="fraction of the solid column taken from NIED", xlabel="x east (km)", aspect=DataAspect())
hm = heatmap!(ax, xKm, yKm, niedFrac; colormap=:grays, colorrange=(0, 1)); Colorbar(fig[2, 3], hm; vertical=false)
devSave(fig, "model_map")
end

# ---- E-W sections through the summit (y = 0)
let
fig = Figure(size=(1400, 1000))
for (r, name) in enumerate(("A", "B", "C")), (c, (field, cr)) in enumerate((("Vp", (3.0, 7.0)), ("Vs", (1.5, 4.0))))
    ax = Axis(fig[r, c]; title="$(MODEL_TITLES[name]) — $field (km/s), y = 0", xlabel=r == 3 ? "x east (km)" : "",
        ylabel="z (km)", aspect=DataAspect())
    ylims!(ax, zKm[1], zKm[end])
    hm = heatmap!(ax, xKm, zKm, masked(models[name][field])[:, jc, :]; colormap=:turbo, colorrange=cr)
    lines!(ax, xKm, hBox[:, jc] ./ 1e3; color=:black, linewidth=1.5)
    hlines!(ax, [-modelResult["mohoKm"][ic, jc]]; color=:white, linestyle=:dash)
    r == 3 && Colorbar(fig[4, c], hm; vertical=false)
end
devSave(fig, "model_sections")
end

# ---- depth slices of Vs
let
depths = [1.0, 3.0, 6.0]
fig = Figure(size=(1300, 1250))
for (r, name) in enumerate(("A", "B", "C")), (c, d) in enumerate(depths)
    k = argmin(abs.(zBox .+ d * 1e3))
    ax = Axis(fig[r, c]; title="$(MODEL_TITLES[name]), Vs at $(d) km below sea level", aspect=DataAspect(),
        xlabel=r == 3 ? "x east (km)" : "", ylabel=c == 1 ? "y north (km)" : "")
    hm = heatmap!(ax, xKm, yKm, masked(models[name]["Vs"])[:, :, k]; colormap=:turbo, colorrange=(2.0, 4.0))
    contour!(ax, xKm, yKm, hBox; levels=0:500:3000, color=(:black, 0.4), linewidth=0.5)
    r == 3 && c == 2 && Colorbar(fig[4, 1:3], hm; vertical=false, label="Vs (km/s)")
end
devSave(fig, "model_slices")
end

# ---- 1-D profiles under the summit
let
fig = Figure(size=(1200, 650))
colors = Dict("A" => :gray40, "B" => :dodgerblue, "C" => :crimson)
for (c, (field, label)) in enumerate((("Vp", "Vp (km/s)"), ("Vs", "Vs (km/s)"), ("ρ", "ρ (g/cm³)")))
    ax = Axis(fig[1, c]; xlabel=label, ylabel=c == 1 ? "z (km)" : "", title="under the summit (x = y = 0)")
    for name in ("A", "B", "C")
        v = masked(models[name][field])[ic, jc, :]
        lines!(ax, stepCurve(v, zKm)...; color=colors[name], linewidth=2, label=MODEL_TITLES[name])
    end
    field == "Vs" && lines!(ax, stepCurve(vsW[ic, jc, 1:topSolid[ic, jc]], zKm[1:topSolid[ic, jc]])...;
        color=:black, linestyle=:dot, label="waves (clamped Vs ≥ $(VS_MIN_SOLID))")
    hlines!(ax, [surfaceAt(0.0, 0.0) / 1e3]; color=:green, linestyle=:dash)
    c == 1 && axislegend(ax; position=:lb, framevisible=false, labelsize=10)
end
devSave(fig, "model_profiles")
end
