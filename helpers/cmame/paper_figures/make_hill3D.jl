#!/usr/bin/env julia
#
# helpers/cmame/paper_figures/make_hill3D.jl   (Claude-authored, 16 Dec 2026; reads outputs only)
#
# Illustration figure of the paper (replaces OPT.png): 3-D elastic wavefield under a curved free
# surface (Gaussian hill), OPT3 cut cells. Each panel, one time: the free surface coloured by the
# vertical displacement of the top material node, and the vertical section through the hill crest
# (y = 2 km) coloured by u_z: the P and S wavefronts, their reflection and the conversion at the
# curved surface. Raw amplitudes, one colour scale for the four panels.
# Input: data/hill3D/hill3D_field.jld2 (hill3DField.jl).
#
# Usage (repository root):  julia --project=. helpers/cmame/paper_figures/make_hill3D.jl

import Pkg
Pkg.activate(normpath(joinpath(@__DIR__, "..", "..", "..")); io=devnull)
using CairoMakie, Printf, JLD2
CairoMakie.activate!()

const HERE = @__DIR__
const CM = 72 / 2.54
const W2 = 17.5CM
const FS = 8
set_theme!(Theme(fontsize=FS, font="Helvetica"))

function fig_hill3D()
    d = load(joinpath(HERE, "data", "hill3D", "hill3D_field.jld2"))
    xw, yw, zw = d["xw"] ./ 1e3, d["yw"] ./ 1e3, d["zw"] ./ 1e3
    solid = d["solid"]
    hp = d["hillParams"]
    # model box only (no Cerjan padding)
    ix = findall(v -> -8.0 - 1e-9 <= v <= 8.0 + 1e-9, xw)
    iy = findall(v -> -8.0 - 1e-9 <= v <= 8.0 + 1e-9, yw)
    iz = findall(v -> v >= -14.0 - 1e-9, zw)
    jy = argmin(abs.(yw .- hp.centre[2] / 1e3))            # section through the hill crest
    surfaceZ(x, y) = hp.height / 1e3 * exp(-((x - hp.centre[1] / 1e3)^2 + (y - hp.centre[2] / 1e3)^2) / (2 * (hp.width / 1e3)^2))

    # fine surface for the topography; colour = u_z of the top material node of the column
    iy = filter(j -> j >= jy, iy)                        # cutaway: surface behind the section only
    xs, ys = xw[ix], yw[iy]
    Zs = [surfaceZ(x, y) for x in xs, y in ys]
    top = [findlast(k -> solid[i, j, k], 1:size(solid, 3)) for i in ix, j in iy]

    times = d["times"]
    snaps = d["snaps"]
    vmax = 0.5 * maximum(maximum(abs, s[ix, iy, iz, 3]) for s in snaps[end-1:end])
    cmap = Reverse(:RdBu)

    fig = Figure(size=(W2, 0.72W2))
    for (n, (t, u)) in enumerate(zip(times, snaps))
        r, c = fldmod1(n, 2)
        ax = Axis3(fig[r, c]; aspect=(16, 6 * 1.6, 17), azimuth=-0.6π, elevation=0.12π,
            xlabel="x (km)", ylabel="y (km)", zlabel="z (km)", limits=(-8, 8, yw[jy], 8, -14, 3),
            xlabelsize=FS, ylabelsize=FS, zlabelsize=FS, xticklabelsize=FS - 1, yticklabelsize=FS - 1,
            zticklabelsize=FS - 1, xticks=-8:4:8, yticks=2:3:8, zticks=-12:4:0,
            protrusions=(18, 4, 4, 4), xlabeloffset=18, ylabeloffset=18, zlabeloffset=24)
        uz = u[:, :, :, 3]
        # free surface coloured by u_z at the top material node
        Cs = [clamp(uz[ix[a], iy[b], top[a, b]], -vmax, vmax) for a in eachindex(ix), b in eachindex(iy)]
        surface!(ax, xs, ys, Zs; color=Cs, colormap=cmap, colorrange=(-vmax, vmax), shading=NoShading)
        wireframe!(ax, xs[1:4:end], ys[1:4:end], Zs[1:4:end, 1:4:end]; color=(:black, 0.25), linewidth=0.3)
        # vertical section y = crest, material part only
        xz = xw[ix]; zz = zw[iz]
        Xsec = [x for x in xz, z in zz]
        Ysec = fill(yw[jy], size(Xsec))
        Zsec = [min(z, surfaceZ(x, yw[jy])) for x in xz, z in zz]
        Csec = [solid[ix[a], jy, iz[b]] ? clamp(uz[ix[a], jy, iz[b]], -vmax, vmax) : NaN
                for a in eachindex(ix), b in eachindex(iz)]
        surface!(ax, Xsec, Ysec, Zsec; color=Csec, colormap=cmap, colorrange=(-vmax, vmax),
            shading=NoShading, nan_color=:transparent)
        lines!(ax, xz, fill(yw[jy], length(xz)), [surfaceZ(x, yw[jy]) for x in xz]; color=:black, linewidth=0.6)
        scatter!(ax, [0.0], [yw[jy]], [d["source"][3] / 1e3]; marker=:star5, markersize=8, color=:black)
        text!(ax, -7.5, 8.0, 3.0; text=@sprintf("t = %.1f s", t), fontsize=FS, align=(:left, :top))
        Label(fig[r, c, TopLeft()], "($('a' + n - 1))"; fontsize=FS + 1, font=:bold, padding=(0, 0, 0, 0), halign=:left)
    end
    Colorbar(fig[1:2, 3]; colormap=cmap, limits=(-vmax, vmax), label="vertical displacement (m), clipped",
        labelsize=FS, ticklabelsize=FS - 1, width=6, tickformat=v -> [@sprintf("%.0e", x) for x in v])
    colgap!(fig.layout, 2); rowgap!(fig.layout, 2)
    save(joinpath(HERE, "fig_hill3D.pdf"), fig; pt_per_unit=1)
    save(joinpath(HERE, "fig_hill3D.png"), fig; px_per_unit=600 / 72)
    println("saved fig_hill3D")
end

fig_hill3D()
