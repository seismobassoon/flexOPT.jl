#!/usr/bin/env julia
#
# helpers/cmame/paper_figures/make_illustrations.jl   (Claude-authored, Dec 2026; reads outputs only)
#
# Illustration figures for the CMAME paper, same style as make.jl (17.5 cm double column, 8 pt,
# panel letters, no titles, PDF + 600 dpi PNG). Waveforms are wiggles; every scale factor is shared
# by all codes of a trace (no normalisation between methods). Spherical record sections: one gain
# per trace (max of the reference), 16 Dec 2026, owner: the raw amplitudes were too weak.
#   fig_elastic2D_illustration  <- data/hill/hill_field.jld2 (hillField.jl) + data/hill/specfem_hill_el500m.jld2
#   fig_spherical1D_illustration <- data/spherical/spherical_traces.jld2 (sphericalData.jl)
#   fig_cost_split              <- table_cost_split.csv (costSplit.jl)
#
# Usage (repository root):  julia --project=. helpers/cmame/paper_figures/make_illustrations.jl

import Pkg
Pkg.activate(normpath(joinpath(@__DIR__, "..", "..", "..")))
using CairoMakie, Printf, Statistics, JLD2
CairoMakie.activate!()

const HERE = @__DIR__
const DATA = joinpath(HERE, "data")
const CM = 72 / 2.54
const W2 = 17.5CM
const FS = 8
const C_REF = colorant"#000000"
const C_OPT5 = colorant"#0072B2"
const C_ZZ = colorant"#D55E00"
const C_OPT3 = colorant"#009E73"

set_theme!(Theme(fontsize=FS, font="Helvetica",
    Axis=(xgridvisible=false, ygridvisible=false, xticklabelsize=FS, yticklabelsize=FS,
          xlabelsize=FS, ylabelsize=FS, spinewidth=0.6, xtickwidth=0.6, ytickwidth=0.6),
    Lines=(linewidth=0.8,), Scatter=(markersize=4,), Legend=(framevisible=false, labelsize=FS,
          patchsize=(14, 6), rowgap=0, padding=(2, 2, 2, 2))))

function savefig(fig, name)
    save(joinpath(HERE, "$(name).pdf"), fig; pt_per_unit=1)
    save(joinpath(HERE, "$(name).png"), fig; px_per_unit=600 / 72)
    println("saved ", name)
end
letter!(fig, pos, s) = Label(fig[pos..., TopLeft()], "($s)"; fontsize=FS + 1, font=:bold,
    padding=(0, 4, 2, 0), halign=:left)

# ======================================================================= 2-D elastic, Gaussian hill
function fig_elastic2D_illustration()
    f = joinpath(DATA, "hill", "hill_field.jld2")
    isfile(f) || (println("missing ", f, " (run hillField.jl)"); return)
    d = load(f)["field"]
    x = d["x"] ./ 1e3; z = d["z"] ./ 1e3
    hs(xx) = 3.0 * exp(-xx^2 / (2 * 5.0^2))                    # z_s(x), km (dev/cutCells README §2.2)
    xs = range(-62, 52; length=800)
    src = d["source"] ./ 1e3
    recD = [p ./ 1e3 for p in d["receivers"]["deep"]]; recS = [p ./ 1e3 for p in d["receivers"]["shallow"]]
    ref = load(joinpath(DATA, "hill", "specfem_hill_el500m.jld2"))

    fig = Figure(size=(W2, 1.02W2))
    # (a) model: homogeneous half-space below the hill, source, receivers
    gA = fig[1, 1:2] = GridLayout()
    axA = Axis(gA[1, 1]; xlabel="x (km)", ylabel="z (km)", aspect=DataAspect(), limits=(-45, 25, -26, 5))
    band!(axA, collect(xs), fill(-80.0, length(xs)), hs.(xs); color=(:gray80, 1.0))
    lines!(axA, collect(xs), hs.(xs); color=:black, linewidth=0.9)
    scatter!(axA, [src[1]], [src[2]]; marker=:star5, markersize=9, color=:red)
    scatter!(axA, first.(recD), last.(recD); marker=:dtriangle, markersize=6, color=:black)
    scatter!(axA, first.(recS), last.(recS); marker=:dtriangle, markersize=6, color=:white, strokewidth=0.7)
    lines!(axA, [-6.5, 6.5, 6.5, -6.5, -6.5], [-1.5, -1.5, 4.0, 4.0, -1.5]; color=:black, linewidth=0.5, linestyle=:dash)
    text!(axA, -44, -25; text=@sprintf("vₚ = %.0f m/s, vₛ = %.0f m/s, ρ = %.0f kg/m³", d["vp"], d["vs"], d["rho"]),
        fontsize=FS - 1, align=(:left, :bottom))
    letter!(gA, (1, 1), 'a')
    # (b) the grid near the surface: node classes of the cut-cell scheme
    axB = Axis(gA[1, 2]; xlabel="x (km)", ylabel="z (km)", aspect=DataAspect(), limits=(-6.5, 6.5, -1.5, 4.0))
    band!(axB, collect(xs), fill(-80.0, length(xs)), hs.(xs); color=(:gray88, 1.0))
    lines!(axB, collect(xs), hs.(xs); color=:black, linewidth=0.9)
    win = [(i, k) for i in eachindex(x), k in eachindex(z) if -6.5 <= x[i] <= 6.5 && -1.5 <= z[k] <= 4.0]
    cls(i, k) = d["cut"][i, k] ? (d["solid"][i, k] ? 1 : 2) : d["extended"][i, k] ? 3 : d["pinned"][i, k] ? 4 : 0
    styles = [(0, :circle, :black, 2.2, "interior node"), (1, :circle, C_OPT5, 3.5, "cut cell, material node"),
              (2, :circle, C_ZZ, 3.5, "cut cell, void node"), (3, :diamond, C_OPT3, 3.5, "ghost node (σ·n = 0)"),
              (4, :xcross, :gray55, 3.0, "unused void node")]
    for (c, mk, col, ms, lab) in styles
        p = [(x[i], z[k]) for (i, k) in win if cls(i, k) == c]
        isempty(p) || scatter!(axB, first.(p), last.(p); marker=mk, color=col, markersize=ms, label=lab)
    end
    Legend(gA[1, 3], axB; labelsize=FS - 1, patchsize=(6, 6), framevisible=false)
    letter!(gA, (1, 2), 'b')
    colsize!(gA, 1, Relative(0.50))

    # (c-e) snapshots of u_z, one symmetric colour scale for the three panels
    times = d["snapTimes"]
    want = [4.5, 6.5, 8.5]
    isel = [argmin(abs.(times .- t)) for t in want]
    U = d["snapUz"]
    solid = d["solid"] .| (d["cut"] .& d["solid"])
    vmax = 0.5 * maximum(abs, U[:, :, isel])
    gC = fig[2, 1:2] = GridLayout()
    local hm
    for (j, is) in enumerate(isel)
        ax = Axis(gC[1, j]; xlabel="x (km)", ylabel=j == 1 ? "z (km)" : "", aspect=DataAspect(),
            limits=(-45, 25, -30, 5), yticklabelsvisible=j == 1)
        u = Float64.(U[:, :, is]); u[.!solid] .= NaN
        hm = heatmap!(ax, x, z, u; colormap=:RdBu, colorrange=(-vmax, vmax), nan_color=:white)
        lines!(ax, collect(xs), hs.(xs); color=:black, linewidth=0.6)
        scatter!(ax, [src[1]], [src[2]]; marker=:star5, markersize=6, color=:black)
        text!(ax, -44, -29; text=@sprintf("t = %.1f s", times[is]), fontsize=FS, align=(:left, :bottom))
        letter!(gC, (1, j), 'c' + j - 1)
    end
    Colorbar(gC[1, 4], hm; label="vertical displacement (m), clipped at ±$(@sprintf("%.1e", vmax))", width=6, ticklabelsize=FS - 1,
        labelsize=FS - 1)
    colgap!(gC, 4)

    # (f-i) wiggles: SPECFEM2D 0.5 km (reference), OPT5 cut cell, OPT5 zigzag; raw, one scale per line
    gD = fig[3, 1:2] = GridLayout()
    flexT = d["times"]; zz = get(d, "zigzag", nothing)
    xr = [-30, -20, -10, 0, 10]
    panel = 0
    for (il, line) in enumerate(("deep", "shallow")), (ic, (comp, cname)) in enumerate(((:ut, "u_x"), (:un, "u_z")))
        panel += 1
        ax = Axis(gD[1, panel]; xlabel="time (s)", ylabel=panel == 1 ? "receiver x (km)" : "",
            yticks=xr, yticklabelsvisible=panel == 1, limits=(0, 9, -37, 21))
        amax = maximum(maximum(abs, getproperty(ref["traces"]["$(line)_$(i)"], :ut)) for i in 1:5)
        amax = max(amax, maximum(maximum(abs, getproperty(ref["traces"]["$(line)_$(i)"], :un)) for i in 1:5))
        g = 7.0 / amax                         # 10 km spacing; the largest motion of the line = 7 km
        for i in 1:5
            k = "$(line)_$(i)"
            lines!(ax, ref["times"], xr[i] .+ g .* getproperty(ref["traces"][k], comp); color=C_REF, linewidth=1.4)
            isnothing(zz) || lines!(ax, zz["times"], xr[i] .+ g .* getproperty(zz["traces"][k], comp);
                color=C_ZZ, linewidth=0.7, linestyle=:dash)
            lines!(ax, flexT, xr[i] .+ g .* getproperty(d["traces"][k], comp); color=C_OPT5, linewidth=0.8)
        end
        text!(ax, 0.2, 19.5; text="$(line), $(cname)", fontsize=FS - 1, align=(:left, :center))
        letter!(gD, (1, panel), 'f' + panel - 1)
    end
    elems = [LineElement(color=C_REF, linewidth=1.4), LineElement(color=C_OPT5),
             LineElement(color=C_ZZ, linestyle=:dash)]
    labs = ["SPECFEM2D 0.5 km el. (reference)",
            "OPT5 cut cell, Δx = 500 m" * (d["march"] == "lumped" ? " (lumped, k = $(d["corrections"]))" : ""),
            "OPT5 zigzag, Δx = 500 m"]
    Legend(fig[4, 1:2], elems[isnothing(zz) ? (1:2) : (1:3)], labs[isnothing(zz) ? (1:2) : (1:3)]; orientation=:horizontal)
    colgap!(gD, 6)
    rowsize!(fig.layout, 1, Relative(0.30)); rowsize!(fig.layout, 2, Relative(0.27))
    rowgap!(fig.layout, 4)
    savefig(fig, "fig_elastic2D_illustration")
end

# ======================================================================= 1-D spherical, PREM
function fig_spherical1D_illustration()
    f = joinpath(DATA, "spherical", "spherical_traces.jld2")
    isfile(f) || (println("missing ", f, " (run sphericalData.jl)"); return)
    s = load(f)["data"]
    p = s["prem"]
    fig = Figure(size=(W2, 0.95W2))
    gT = fig[1, 1] = GridLayout()
    # (a) PREM
    axA = Axis(gT[1, 1]; xlabel="velocity (km/s), density (g/cm³)", ylabel="radius (km)", limits=(0, 14, 0, 6371))
    hlines!(axA, filter(r -> 0 < r < 6371, p["discontinuities"]); color=(:gray60, 0.8), linewidth=0.4, linestyle=:dot)
    lines!(axA, p["vp"], p["r"]; color=C_OPT5, label="vₚ")
    lines!(axA, p["vs"], p["r"]; color=C_ZZ, label="vₛ")
    lines!(axA, p["rho"], p["r"]; color=:black, linestyle=:dash, label="ρ")
    axislegend(axA; position=:lb)
    letter!(gT, (1, 1), 'a')
    # (b) radial spacing of the grids (flexOPT h = 10 and 5 km: every zone split into equal intervals)
    axB = Axis(gT[1, 2]; xlabel="radial spacing (km)", xscale=log10, limits=(0.1, 20, 0, 6371),
        xticks=([0.1, 1, 10], ["0.1", "1", "10"]), yticklabelsvisible=false)
    for (key, col, lab) in (("nodes_h10", C_OPT5, "h = 10 km"), ("nodes_h5", C_OPT3, "h = 5 km"))
        r = p[key]; Δ = diff(r); rm = (r[1:end-1] .+ r[2:end]) ./ 2
        stairs!(axB, Δ, rm; color=col, label=lab, step=:center)
    end
    g = s["grid_classic"]["1e-3"]
    vlines!(axB, [g["psv"]]; color=:black, linestyle=:dash, linewidth=0.7, label=@sprintf("tipsv 10⁻³\n(mean %.2f km)", g["psv"]))
    hlines!(axB, filter(r -> 0 < r < 6371, p["discontinuities"]); color=(:gray60, 0.8), linewidth=0.4, linestyle=:dot)
    axislegend(axB; position=(0.02, 0.35), labelsize=FS - 1, backgroundcolor=(:white, 0.9), framevisible=false)
    letter!(gT, (1, 2), 'b')
    # (c) zero frequency: classic codes as distributed (ω = 0 skipped) vs with ω = 0, Z and R at 10°
    zf = s["zeroFrequency"]
    axC = Axis(gT[1, 3]; xlabel="time (s)", ylabel="displacement at 10° (m)", limits=((0, 3000), nothing))
    # one scale per component (max of the reference within the plotted window), shared by both curves
    axC.ylabel = "displacement at 10° (scaled)"
    axC.yticklabelsvisible = false
    for (comp, off) in (("Z", 0.0), ("R", 1.0))
        a = zf["with"][comp]; b = zf["without"][comp]
        w = a.t .<= 3000
        sc = maximum(abs, a.traces[w, 1])
        lines!(axC, a.t, -off * 2.4 .+ a.traces[:, 1] ./ sc; color=C_REF, linewidth=0.9)
        lines!(axC, b.t, -off * 2.4 .+ b.traces[:, 1] ./ sc; color=C_ZZ, linewidth=0.7, linestyle=:dash)
        text!(axC, 50, -off * 2.4 + 0.8; text=@sprintf("%s (×%.1e m)", comp, sc), fontsize=FS, align=(:left, :center))
    end
    ylims!(axC, -3.8, 1.3)
    axislegend(axC, [LineElement(color=C_REF), LineElement(color=C_ZZ, linestyle=:dash)],
        ["tipsv + tish with ω = 0", "as distributed (ω = 0 skipped)"]; position=:rb, labelsize=FS - 1)
    letter!(gT, (1, 3), 'c')
    colsize!(gT, 1, Relative(0.26)); colsize!(gT, 2, Relative(0.26))

    # (d-f) 3-component record sections, OPT5 h = 10 km vs tipsv/tish re = 1e-3, raw
    gR = fig[2, 1] = GridLayout()
    θ = s["θdeg"]
    A = s["classic_re1e-3"]; B = s["OPT5_h10.0"]
    tmax = 2400.0
    for (j, comp) in enumerate(("Z", "R", "T"))
        ax = Axis(gR[1, j]; xlabel="time (s)", ylabel=j == 1 ? "epicentral distance (°)" : "",
            yticks=0:30:180, xticks=0:600:2400, yticklabelsvisible=j == 1, limits=(0, tmax, 0, 180))
        t = A[comp].t; keep = t .<= tmax
        amax = [maximum(abs, A[comp].traces[keep, i]) for i in eachindex(θ)]
        # one gain PER TRACE (max of the reference trace -> 8°, neighbours may overlap), the same factor for both codes:
        # amplitudes between codes stay raw, only the decay with distance is taken out
        for i in eachindex(θ)
            gsc = 8.0 / amax[i]
            lines!(ax, t[keep], θ[i] .+ gsc .* A[comp].traces[keep, i]; color=C_REF, linewidth=0.8)
            lines!(ax, B[comp].t[keep], θ[i] .+ gsc .* B[comp].traces[keep, i]; color=C_OPT5, linewidth=0.45)
        end
        text!(ax, 40, 175; text=comp, fontsize=FS, font=:bold, align=(:left, :top))
        letter!(gR, (1, j), 'd' + j - 1)
    end
    mo = s["misfit_OPT5_h10.0"]; mc = s["misfit_classic_re1e-3"]
    Legend(fig[3, 1], [LineElement(color=C_REF, linewidth=1.2), LineElement(color=C_OPT5)],
        [@sprintf("tipsv + tish, re = 10⁻³ (P-SV misfit %.1e)", mc["psv"]),
         @sprintf("flexOPT OPT5, h = 10 km (P-SV misfit %.1e)", mo["psv"])]; orientation=:horizontal)
    colgap!(gR, 6)
    rowsize!(fig.layout, 1, Relative(0.40))
    rowgap!(fig.layout, 4)
    savefig(fig, "fig_spherical1D_illustration")
end

# ======================================================================= cost: construction vs march
function readcsv(path)
    lines = readlines(path)
    head = Symbol.(split(lines[1], ","))
    pv(s) = (v = tryparse(Float64, s); v === nothing ? String(s) : v)
    [NamedTuple{Tuple(head)}(Tuple(pv.(split(l, ",")))) for l in lines[2:end] if !isempty(l)]
end
function fig_cost_split()
    f = joinpath(HERE, "table_cost_split.csv")
    isfile(f) || (println("missing ", f, " (run costSplit.jl)"); return)
    rows = readcsv(f)
    pick(case, code, march, h, cfl) = only(filter(r -> r.case == case && startswith(r.code, code) && r.march == march &&
        r.resolution == h && (isnan(cfl) || (r.cfl isa Float64 && abs(r.cfl - cfl) < 1e-3)), rows))
    sel = [("SPECFEM2D, el. 2 km", pick("tilt0", "SPECFEM", "explicit", "element 2.0 km", NaN)),
           ("SPECFEM2D, el. 1 km", pick("tilt0", "SPECFEM", "explicit", "element 1.0 km", NaN)),
           ("SPECFEM2D, el. 0.5 km", pick("tilt0", "SPECFEM", "explicit", "element 0.5 km", NaN)),
           ("OPT3 500 m, LU", pick("tilt0", "flexOPT OPT3", "lu", "Δx = 500 m", 0.0707)),
           ("OPT3 500 m, lumped CFL 0.9", pick("tilt0", "flexOPT OPT3", "lumped2", "Δx = 500 m", 0.9)),
           ("OPT5 500 m, LU", pick("tilt0", "flexOPT OPT5", "lu", "Δx = 500 m", 0.0707)),
           ("OPT5 500 m, lumped CFL 0.3", pick("tilt0", "flexOPT OPT5", "lumped2", "Δx = 500 m", 0.3)),
           ("OPT5 250 m, LU", pick("tilt0", "flexOPT OPT5", "lu", "Δx = 250 m", 0.0707)),
           ("OPT5 250 m, lumped CFL 0.6", pick("tilt0", "flexOPT OPT5", "lumped2", "Δx = 250 m", 0.6))]
    n = length(sel)
    fig = Figure(size=(W2, 0.42W2))
    ax = Axis(fig[1, 1]; xlabel="wall time (s)", yticks=(1:n, [s[1] for s in sel]), yreversed=true,
        limits=((0, 2150), (0.4, n + 0.6)))
    nz(x) = x isa Float64 && isfinite(x) ? x : 0.0
    comps = [(r -> startswith(r.code, "SPECFEM") ? nz(r.mesher_s) + nz(r.prepare_s) : nz(r.recipe_s), colorant"#999999",
              "recipe + JIT (flexOPT) / mesher + set-up (SPECFEM2D)"),
             (r -> nz(r.rows_s) + nz(r.assembly_s), colorant"#E69F00", "operator assembly, cut rows, LU / condensation"),
             (r -> r.march_s, colorant"#0072B2", "time marching")]
    for (i, (_, r)) in enumerate(sel)
        x0 = 0.0
        for (fn, col, _) in comps
            w = fn(r)
            w > 0 && barplot!(ax, [i], [w]; offset=x0, direction=:x, color=col, width=0.7)
            x0 += w
        end
        text!(ax, x0 + 12, i; text=@sprintf("%.2f %% / %.2f %%", 100r.err_deep, 100r.err_shallow),
            fontsize=FS - 1, align=(:left, :center))
    end
    Legend(fig[2, 1], [PolyElement(color=c[2]) for c in comps], [c[3] for c in comps]; orientation=:horizontal, nbanks=2)
    text!(ax, 2120, 0.6; text="flat free surface; error vs SPECFEM2D 0.5 km (deep / shallow);\nflexOPT 8 threads, SPECFEM2D 1 core",
        fontsize=FS - 1, align=(:right, :top))
    rowgap!(fig.layout, 2)
    savefig(fig, "fig_cost_split")
end

fig_cost_split()
fig_spherical1D_illustration()
fig_elastic2D_illustration()
