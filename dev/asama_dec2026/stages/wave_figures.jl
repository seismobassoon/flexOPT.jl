# dev/asama_dec2026/stages/wave_figures.jl -- figures of STEP 4 (outputs/wave_<case>/)
#   wave_<P|S>_lines       record sections (raw wiggles, one scale) on the E-W and N-S lines, 3 components
#   wave_hinet             Z, N, E at the Hi-net sensors in the box, P and S plane waves
#   wave_<P|S>_surface     vertical and east displacement on the free surface at 6 times
#   wave_<P|S>_section     u_x and u_z on the E-W section through the summit at 6 times (topography in black)

include(joinpath(ASAMA_STAGES, "wiggles.jl"))
kEW = [k for (k, r) in enumerate(receivers) if r.kind === :lineEW]
kNS = [k for (k, r) in enumerate(receivers) if r.kind === :lineNS]
kHi = [k for (k, r) in enumerate(receivers) if r.kind === :hinet]
compNames = ("vertical (z)", "north (y)", "east (x)")

for pw in PLANE_WAVES
    res = waveResult[pw.name]
    t = res["times"]
    U = res["recU"]
    # ---- record sections on the two lines, one scale for the whole figure
    let
    secs = [receiverComponent(U, ks, c) for ks in (kEW, kNS) for c in 1:3]
    sc = wiggleScale(cfg.lineStep / 1e3, secs...)
    fig = Figure(size=(1500, 950))
    Label(fig[0, 1:3], @sprintf("%s plane wave, incidence %.0f°, azimuth %.0f° — OPT3 cut cells (%s), raw displacement, one scale (%.2e m per km of offset)",
        pw.name, pw.incidence, pw.azimuth, GEOMETRY, 1 / sc); fontsize=16)
    for (row, (ks, lab, coord)) in enumerate(((kEW, "E-W line (y = 0)", r -> r.x), (kNS, "N-S line (x = 0)", r -> r.y)))
        offs = [coord(receivers[k]) / 1e3 for k in ks]
        for c in 1:3
            ax = Axis(fig[row, c]; title="$lab, $(compNames[c])", xlabel="time (s)",
                ylabel=(c == 1 ? (row == 1 ? "x east (km)" : "y north (km)") : ""))
            wiggles!(ax, t, receiverComponent(U, ks, c), offs; scale=sc)
            xlims!(ax, 0, cfg.duration)
        end
    end
    devSave(fig, "wave_$(pw.name)_lines")
    end
    # ---- surface snapshots
    let
    st = res["surfTimes"]
    tSnap = range(0.3cfg.duration, 0.9cfg.duration; length=6)
    iSnap = [argmin(abs.(st .- τ)) for τ in tSnap]
    fig = Figure(size=(1700, 650))
    Label(fig[0, 1:6], "$(pw.name) plane wave: displacement on the free surface (m), box frame"; fontsize=16)
    for (row, c, nm) in ((1, 3, "u_z"), (2, 1, "u_x"))
        lim = maximum(abs, res["surfU"][c, :, :, iSnap]) + eps()
        local hm
        for (col, n) in enumerate(iSnap)
            ax = Axis(fig[row, col]; title=@sprintf("%s, t = %.1f s", nm, st[n]), aspect=DataAspect(),
                xlabel=(row == 2 ? "x east (km)" : ""), ylabel=(col == 1 ? "y north (km)" : ""))
            hm = heatmap!(ax, xBox ./ 1e3, yBox ./ 1e3, res["surfU"][c, :, :, n]; colormap=:balance, colorrange=(-lim, lim))
            contour!(ax, xBox ./ 1e3, yBox ./ 1e3, [surfaceAt(x, y) for x in xBox, y in yBox]; levels=500:500:2500,
                color=(:black, 0.35), linewidth=0.5)
            scatter!(ax, [receivers[k].x / 1e3 for k in kHi], [receivers[k].y / 1e3 for k in kHi]; marker=:utriangle,
                color=:black, markersize=9)
        end
        Colorbar(fig[row, 7], hm)
    end
    devSave(fig, "wave_$(pw.name)_surface")
    end
    # ---- E-W section snapshots
    let
    zt = waveResult["zw"][1:size(res["sectU"], 3)]
    st = res["sectTimes"]
    tSnap = range(0.15cfg.duration, 0.9cfg.duration; length=6)
    iSnap = unique([argmin(abs.(st .- τ)) for τ in tSnap])
    topo = [surfaceAt(x, yBox[jc]) / 1e3 for x in xBox]
    fig = Figure(size=(1700, 600))
    Label(fig[0, 1:length(iSnap)], "$(pw.name) plane wave: E-W section through the summit (y = $(yBox[jc] / 1e3) km), displacement (m); below z = $(round(zBox[1] / 1e3; digits=1)) km: Cerjan layer"; fontsize=16)
    for (row, c, nm) in ((1, 3, "u_z"), (2, 1, "u_x"))
        lim = maximum(abs, res["sectU"][c, :, :, iSnap]) + eps()
        local hm
        for (col, n) in enumerate(iSnap)
            ax = Axis(fig[row, col]; title=@sprintf("%s, t = %.0f s", nm, st[n]), aspect=DataAspect(),
                xlabel=(row == 2 ? "x east (km)" : ""), ylabel=(col == 1 ? "z (km)" : ""))
            hm = heatmap!(ax, xBox ./ 1e3, zt ./ 1e3, res["sectU"][c, :, :, n]; colormap=:balance, colorrange=(-lim, lim))
            lines!(ax, xBox ./ 1e3, topo; color=:black, linewidth=1.5)
            hlines!(ax, [res["sheet"].z0 / 1e3]; color=:green, linestyle=:dash, linewidth=1)
            ylims!(ax, zt[1] / 1e3, 4)
        end
        Colorbar(fig[row, length(iSnap)+1], hm)
    end
    devSave(fig, "wave_$(pw.name)_section")
    end
end

# ---- Hi-net, Z N E, P and S (one scale per plane wave)
let
fig = Figure(size=(1500, 800))
for (row, pw) in enumerate(PLANE_WAVES)
    res = waveResult[pw.name]
    secs = [receiverComponent(res["recU"], kHi, c) for c in 1:3]
    sc = wiggleScale(1.0, secs...)
    for c in 1:3
        ax = Axis(fig[row, c]; title="$(pw.name) plane wave, $(("Z (up)", "N", "E")[c])", xlabel="time (s)",
            yticks=(1:length(kHi), [receivers[k].name for k in kHi]))
        wiggles!(ax, res["times"], secs[c], 1:length(kHi); scale=sc)
        xlims!(ax, 0, cfg.duration)
    end
end
Label(fig[0, 1:3], "Hi-net sensors in the box (at depth): ZNE = R_ZNE · u_box (geodetic up, north, east at each station), raw displacement"; fontsize=16)
devSave(fig, "wave_hinet")
end
