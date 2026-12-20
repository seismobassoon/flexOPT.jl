# dev/asama_dec2026/stages/cutcells.jl -- STEP 3: OPT3 and OPT5 cut cells on Asama's topography
#
# What the wave step builds before any operator (src/cutCells, see its README):
#   1. level set  φ(x, y, z) = z − h(x, y) on the grid nodes (solid where φ ≤ 0):
#                 flexOPT.levelSetFromHeight(surfaceAt, (x, y, z)) -- or, equivalently, from
#                 surface points + normals (levelSetFromPointsNormals);
#   2. geometry   CutCellGeometry(ls; maxDegree): for every cell the solid volume fraction
#                 and, for the cut cells, the exact moments ∫ x^a y^b z^c over the solid part
#                 up to the degree the scheme's test functions need (maxDegree);
#                 zigzag = true gives the classical staircase on the same grid;
#   3. nodes      cutNodes: the nodes whose test-function support is cut (their OPT row is
#                 recomputed with the moments); sliverAggregation: void nodes that a cut row
#                 reads are EXTENDED from the solid (u_I = Lagrange extrapolation along the
#                 inward normal; linear for OPT3, cubic for OPT5), and void nodes whose support
#                 only grazes the solid (slivers) are MERGED into a solid neighbour.
# OPT5 reads two nodes on each side (reach 2) instead of one: more cut rows, more extended
# void nodes, higher-degree moments. This step only builds the geometry (seconds); the
# rows themselves are computed in `wave` (helpers/cutCellElastic3D.jl).

schemes = Dict{String,Any}()
flexOPT.set_default_form!(:weak)
for name in ("OPT3", "OPT5")
    p = Dict{String,Any}("famousEquationType" => "3DsismoTimeIsoHeteroForce",
        "Δ" => (1.0, 1.0, 1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1,
        "pointsInSpace" => name == "OPT3" ? 3 : 5, "pointsInTime" => 3, "supplementaryOrder" => 2,
        "variationalForm" => flexOPT.DEFAULT_FORM[], "taylor_inverse_mode" => :weak_operator_optimized,
        "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=name == "OPT3" ? 1.0 : 2.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
        "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=name == "OPT3" ? 1.0 : 2.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1))
    # the scheme (symbolic, 1-5 min) only tells the geometry how many moments it needs: cache that number
    sRes = myProduceOrLoad(Dict{String,Any}("stage" => "cutscheme", "scheme" => name, "params" => string(sort!(collect(p); by=first))),
            ASAMA_CACHE_DIR, "cutscheme_$(name)") do c
        t = @elapsed sch = flexOPT.CutCellScheme(p)
        Dict{String,Any}("maxDegree" => sch.maxDegree, "seconds" => t)
    end
    schemes[name] = (scheme=(maxDegree=sRes["maxDegree"],), reach=name == "OPT3" ? 1 : 2, extension=name == "OPT3" ? :linear : :cubic)
    @printf("%s cut-cell scheme: moments up to degree %d per axis (built in %.0f s, cached)\n", name, sRes["maxDegree"], sRes["seconds"])
end

# ---- 1. level set on the box nodes
ls = flexOPT.levelSetFromHeight((x, y) -> surfaceAt(x, y), (xBox, yBox, zBox))
solidNodes = flexOPT.sideMask(ls)

# ---- 2-3. geometry, cut nodes, aggregation for OPT3, OPT5 and the zigzag staircase
geoms = Dict{String,Any}()
for (label, name, zig) in (("OPT3", "OPT3", false), ("OPT5", "OPT5", false), ("zigzag (OPT3)", "OPT3", true))
    s = schemes[name]
    # cached: the OPT5 moments (degree 13) take ~35 min on the tiny box
    gParams = Dict{String,Any}("stage" => "cutgeom", "codeVersion" => CODE_VERSION["surface"], "case" => asamaCase,
        "surface" => string(hash(surfH); base=16), "label" => label, "maxDegree" => s.scheme.maxDegree,
        "zigzag" => zig, "extension" => string(s.extension), "reach" => s.reach)
    gPrefix = "cutgeom_$(asamaCase)_$(replace(label, r"[^A-Za-z0-9]" => ""))"
    devRedo!("cutcells", gParams, ASAMA_CACHE_DIR, gPrefix)
    gRes = myProduceOrLoad(gParams, ASAMA_CACHE_DIR, gPrefix) do c
        t = @elapsed begin
            geom = flexOPT.CutCellGeometry(ls; maxDegree=s.scheme.maxDegree, zigzag=zig)
            cut = flexOPT.cutNodes(geom)
            agg = flexOPT.legacyCutCells().sliverAggregation(geom; extension=s.extension, reach=s.reach, maxSteps=s.reach + 3)
        end
        Dict{String,Any}("geom" => geom, "cut" => cut, "agg" => agg, "seconds" => t)
    end
    geom, cut, agg, t = gRes["geom"], gRes["cut"], gRes["agg"], gRes["seconds"]
    solid = flexOPT.sideMask(geom.levelSet)
    cls = zeros(Int8, size(solid))           # 0 void (pinned), 1 solid interior, 2 solid cut, 3 void extended, 4 void merged
    cls[solid] .= 1
    for I in cut
        solid[I] && (cls[I] = 2)
    end
    for a in agg
        cls[a.node] = a.aggregate ? 4 : 3
    end
    fr = [geom.fraction[c] for c in keys(geom.moments)]
    geoms[label] = (geom=geom, cut=cut, agg=agg, cls=cls, fractions=fr, seconds=t)
    @printf("%-14s %.1f s: %6d cut cells (smallest solid fraction %.1e), %6d cut nodes (%d solid), %5d void merged, %5d void extended\n",
        label, t, length(geom.moments), isempty(fr) ? NaN : minimum(fr), length(cut), count(I -> solid[I], cut),
        count(a -> a.aggregate, agg), count(a -> !a.aggregate, agg))
end

# ---- the normal the cut cells see at the Hi-net stations (level set at the grid scale) vs the DEM
for r in stationRows
    p = SVector(r.ground[1], r.ground[2], surfaceAt(r.ground[1], r.ground[2]))
    nls = flexOPT.levelSetNormal(ls, p)
    @printf("  %-7s level-set normal (%.3f, %.3f, %.3f): %.1f° from the 90 m DEM normal, %.1f° from the %.0f m one\n",
        r.code, nls..., acosd(clamp(dot(nls, r.nBox[1]), -1, 1)),
        acosd(clamp(dot(nls, r.nBox[argmin(abs.(NORMAL_SCALES .- dx))]), -1, 1)), NORMAL_SCALES[argmin(abs.(NORMAL_SCALES .- dx))])
end

# ---------------------------------------------------------------- figures
xKm, yKm, zKm = xBox ./ 1e3, yBox ./ 1e3, zBox ./ 1e3
CLASS_STYLE = [(1, "solid", :gray60, 5), (2, "solid, cut row", :dodgerblue, 9),
               (3, "void, extended", :orange, 9), (4, "void, merged (sliver)", :red, 9)]
let
    fig = Figure(size=(1500, 1150))
    hLine = [surfaceAt(x * 1e3, SECTION_Y) / 1e3 for x in range(xKm[1], xKm[end]; length=800)]
    win = (x=(-9, 9), z=(-2, 4.5))
    for (r, label) in enumerate(("OPT3", "OPT5", "zigzag (OPT3)"))
        g = geoms[label]
        ax = Axis(fig[r, 1]; title="$label — E-W section y = $(SECTION_Y / 1e3) km: node classes", ylabel="z (km)",
            xlabel=r == 3 ? "x east (km)" : "", aspect=DataAspect())
        # solid fraction of the cells between y_jc and y_jc+1 (background)
        frac = g.geom.fraction[:, jc, :]
        heatmap!(ax, xKm[1:end-1] .+ dx / 2e3, zKm[1:end-1] .+ dx / 2e3, frac; colormap=:grays, colorrange=(0, 1.6))
        for (c, lab, col, ms) in CLASS_STYLE
            idx = findall(==(c), g.cls[:, jc, :])
            isempty(idx) && continue
            scatter!(ax, [xKm[I[1]] for I in idx], [zKm[I[2]] for I in idx]; color=col, markersize=ms, label=lab)
        end
        lines!(ax, range(xKm[1], xKm[end]; length=800), hLine; color=:black, linewidth=2, label="true surface")
        xlims!(ax, win.x...); ylims!(ax, win.z...)
        r == 1 && axislegend(ax; position=:rt, framevisible=true, labelsize=11)
    end
    ax = Axis(fig[1, 2]; title="solid volume fraction of the cut cells", xlabel="fraction", ylabel="cells")
    for (label, col) in (("OPT3", :dodgerblue), ("OPT5", :crimson))
        hist!(ax, geoms[label].fractions; bins=40, color=(col, 0.4), label=label)
    end
    axislegend(ax; position=:rt)
    ax = Axis(fig[2:3, 2]; title="rows to recompute / void nodes to extend", xticks=(1:3, ["OPT3", "OPT5", "zigzag"]))
    for (k, label) in enumerate(("OPT3", "OPT5", "zigzag (OPT3)"))
        g = geoms[label]
        barplot!(ax, [k - 0.2, k, k + 0.2], [count(==(2), g.cls), count(==(3), g.cls), count(==(4), g.cls)];
            color=[:dodgerblue, :orange, :red], width=0.18)
    end
    colsize!(fig.layout, 2, Relative(0.28))
    devSave(fig, "cutcells_section")
end
let
    fig = Figure(size=(1500, 650))
    for (c, label) in enumerate(("OPT3", "OPT5"))
        g = geoms[label]
        nCutCol = [count(==(2), @view g.cls[i, j, :]) + count(>=(3), @view g.cls[i, j, :]) for i in 1:Nx, j in 1:Ny]
        ax = Axis(fig[1, 2c-1]; title="$label: special nodes per column (cut rows + extended/merged void)",
            xlabel="x east (km)", ylabel="y north (km)", aspect=DataAspect())
        hm = heatmap!(ax, xKm, yKm, nCutCol; colormap=:viridis, colorrange=(0, 8))
        contour!(ax, xKm, yKm, [surfaceAt(x, y) for x in xBox, y in yBox]; levels=0:250:3000, color=(:white, 0.4), linewidth=0.5)
        scatter!(ax, [r.ground[1] / 1e3 for r in stationRows], [r.ground[2] / 1e3 for r in stationRows];
            marker=:utriangle, color=:white, strokecolor=:black, strokewidth=1, markersize=14)
        Colorbar(fig[1, 2c], hm)
    end
    devSave(fig, "cutcells_map")
end
let
    fig = Figure(size=(1300, 900))
    ax = Axis3(fig[1, 1]; title="Asama: true surface and the OPT3 cut-row nodes (blue) / extended void nodes (orange)",
        xlabel="x (km)", ylabel="y (km)", zlabel="z (km)", aspect=(1, 1, 0.35), azimuth=-0.6π, elevation=0.18π)
    sx = range(-10e3, 10e3; length=161)
    surface!(ax, sx ./ 1e3, sx ./ 1e3, [surfaceAt(x, y) / 1e3 for x in sx, y in sx]; colormap=:terrain, alpha=0.85)
    g = geoms["OPT3"]
    for (c, col) in ((2, :dodgerblue), (3, :orange), (4, :red))
        idx = [I for I in findall(==(c), g.cls) if abs(xBox[I[1]]) <= 10e3 && abs(yBox[I[2]]) <= 10e3]
        scatter!(ax, [xKm[I[1]] for I in idx], [yKm[I[2]] for I in idx], [zKm[I[3]] for I in idx]; color=col, markersize=4)
    end
    devSave(fig, "cutcells_3d")
end
