# helpers/cmame/paper_figures/make_waves3D.jl   (Claude-authored, 20 Dec 2026)
# 3-D cost/error table and waveforms (replaces the cost plots of make_cost3D.jl in the paper, N. Fuji 20 Dec 2026).
#   table_cost3D.tex : flat3D and layer3D, SPECFEM3D (NGLL 5) and flexOPT OPT3/OPT5 cut cells with σ·n = 0 ghosts,
#                      matrix-free, GPU march, CFL 0.3 (rows of cost3D_table*.csv, cost3DAnalysis.jl)
#   fig_waves3D.pdf, fig_waves3D_layer3D.pdf : raw wiggles, (a,b) u_n on the deep and shallow lines (9 receivers),
#                      (c,d) the horizontal and normal components of one receiver per line with the differences to the reference ×10.
# One gain per line (a,b) or per receiver (c,d), the same for every code; no normalisation.
import Pkg
const ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
Pkg.activate(ROOT)
using CairoMakie, Printf, JLD2, LaTeXStrings
CairoMakie.activate!()
const HERE = @__DIR__
const CM = 72 / 2.54
const W2 = 17.5CM
const FS = 8
set_theme!(Theme(fontsize=FS, font="Helvetica",
    Axis=(xgridvisible=false, ygridvisible=false, xticklabelsize=FS, yticklabelsize=FS,
          xlabelsize=FS, ylabelsize=FS, spinewidth=0.6),
    Lines=(linewidth=0.9,), Legend=(framevisible=false, labelsize=FS, patchsize=(14, 6))))
const OUT = joinpath(ROOT, "helpers", "cmame", "outputs", "cost3D")
const REFS = joinpath(ROOT, "dev", "cutCells", "outputs", "references")
readTab(tag) = let L = readlines(joinpath(OUT, "cost3D_table$(tag).csv")); h = split(L[1], ","); [Dict(zip(h, split(l, ","))) for l in L[2:end]] end
num(r, k) = parse(Float64, r[k])
keep(r, case) = occursin("[matrix-free/metal]", r["code"]) && occursin("ghosts", r["code"]) &&
    (case == "layer3D" ? occursin("(harmonic)", r["code"]) : !occursin("(", r["code"]))
flexRows(case) = sort(filter(r -> startswith(r["code"], "flexOPT") && keep(r, case), readTab(case == "flat3D" ? "" : "_$(case)"));
    by=r -> (r["code"][1:12], -num(r, "h_m")))
specRows(case) = sort(filter(r -> startswith(r["code"], "SPECFEM"), readTab(case == "flat3D" ? "" : "_$(case)")); by=r -> -num(r, "h_m"))

# ---------------- table ----------------
fmt(x) = x >= 100 ? @sprintf("%.0f", x) : x >= 10 ? @sprintf("%.0f", x) : @sprintf("%.1f", x)
pc(x) = x < 1e-4 ? "\$<0.01\$" : x < 0.01 ? @sprintf("%.2f", 100x) : @sprintf("%.1f", 100x)
grp(n) = replace(string(round(Int, n)), r"(?<=\d)(?=(\d{3})+$)" => "\\,")
io = IOBuffer()
println(io, "% helpers/cmame/paper_figures/make_waves3D.jl (", "20 Dec 2026)")
println(io, raw"\begin{tabular}{llrrrrrrr}\toprule")
println(io, raw" & & & & \multicolumn{2}{c}{wall time (s)} & memory & \multicolumn{2}{c}{error (\%)}\\\cmidrule(lr){5-6}\cmidrule(lr){8-9}")
println(io, raw"code & resolution & unknowns & steps & constr. & march & (GB) & deep & shallow\\\midrule")
for (case, name) in (("flat3D", "Homogeneous half-space"), ("layer3D", "Low-velocity layer over the half-space"))
    println(io, "\\multicolumn{9}{l}{\\emph{$(name)}}\\\\")
    for r in specRows(case)
        h = replace(r["resolution"], "element " => "")
        el = h == "0.5 km" ? "SPECFEM3D, 8 proc." : "SPECFEM3D, 1 core"
        println(io, "$el & $h el. & $(grp(num(r, "dof"))) & $(round(Int, num(r, "steps"))) & $(fmt(num(r, "prep_s"))) & $(fmt(num(r, "march_s"))) & -- & ",
            h == "0.5 km" ? "\\multicolumn{2}{c}{reference}" : "$(pc(num(r, "err_deep"))) & $(pc(num(r, "err_shallow")))", "\\\\")
    end
    for r in flexRows(case)
        s = occursin("OPT3", r["code"]) ? "OPT3" : "OPT5"
        println(io, "flexOPT $s, GPU & \$\\Delta x=$(round(Int, num(r, "h_m")))\$ m & $(grp(num(r, "dof"))) & $(round(Int, num(r, "steps"))) & $(fmt(num(r, "prep_s"))) & $(fmt(num(r, "march_s"))) & $(fmt(num(r, "maxrss_GB"))) & $(pc(num(r, "err_deep"))) & $(pc(num(r, "err_shallow")))\\\\")
    end
    case == "flat3D" && println(io, raw"\midrule")
end
println(io, raw"\bottomrule\end{tabular}")
write(joinpath(HERE, "table_cost3D.tex"), String(take!(io)))
println("saved table_cost3D.tex")

# ---------------- waveforms ----------------
loadRun(f) = (d = load(joinpath(ROOT, "data", "dev", "cutCells", f)); haskey(d, "traces") ? d : first(values(d)))
interp(t, u, tq) = [begin i = clamp(searchsortedlast(t, x), 1, length(t) - 1); w = (x - t[i]) / (t[i+1] - t[i]); (1 - w) * u[i] + w * u[i+1] end for x in tq]
include(joinpath(ROOT, "dev", "cutCells", "geometryCases3D.jl"))
# end of the comparison window: first possible return from the absorbing layers of flexOPT (as in make_cost3D.jl)
function windowEnd(case, key)
    g = case3DGrid(case); s = case3DSource(case)
    line, i = split(key, "_")
    r = case3DReceivers(case)[Symbol(line)][parse(Int, i)].r
    mirrors = [[2g.x[1] - r[1], r[2], r[3]], [2g.x[end] - r[1], r[2], r[3]],
               [r[1], 2g.y[1] - r[2], r[3]], [r[1], 2g.y[end] - r[2], r[3]], [r[1], r[2], 2g.z[1] - r[3]]]
    min(GC3.duration, minimum(sqrt(sum(abs2, m .- s)) for m in mirrors) / GC3.vp + gc3Delay() - 1 / gc3Frequency())
end
const GREEN = colorant"#009E73"; const BLUE = colorant"#0072B2"; const RED = colorant"#D55E00"
for case in ("flat3D", "layer3D")
    R = load(joinpath(REFS, "specfem3d_$(case)_el500m_np8.jld2")); S = load(joinpath(REFS, "specfem3d_$(case)_el2000m.jld2"))
    fr = flexRows(case)
    pick(s, h) = (i = findfirst(r -> occursin(s, r["code"]) && num(r, "h_m") == h, fr); i === nothing ? nothing : loadRun(fr[i]["file"]))
    o3c = pick("OPT3", 250.0) === nothing ? 375.0 : 250.0
    runs = [(S, "SPECFEM3D 2 km elements", :gray60, :solid), (pick("OPT3", 500.0), "flexOPT OPT3, 500 m", GREEN, :solid),
            (pick("OPT3", o3c), "flexOPT OPT3, $(round(Int, o3c)) m", GREEN, :dash),
            (pick("OPT5", 500.0), "flexOPT OPT5, 500 m", BLUE, :solid), (pick("OPT5", 375.0), "flexOPT OPT5, 375 m", RED, :dash)]
    tmax = maximum(R["times"])
    fig = Figure(size=(W2, 1.25W2))
    for (j, line) in enumerate(("deep", "shallow"))
        ks = ["$(line)_$(k)" for k in 1:9]
        gain = 0.45 / maximum(maximum(abs, R["traces"][k].un) for k in ks)
        ax = Axis(fig[1, j]; xlabel="time (s)", ylabel=j == 1 ? "receiver" : "", yreversed=true, yticks=1:9,
            title="normal displacement, $(line) line ($(line == "deep" ? 3 : 1) km depth)", titlesize=FS, titlefont=:regular)
        for (y, k) in enumerate(ks)
            te = windowEnd(case, k)
            te < tmax && poly!(ax, Rect(te, y - 0.5, tmax - te, 1.0); color=(:gray, 0.15))
            lines!(ax, R["times"], y .- gain .* R["traces"][k].un; color=:black, linewidth=1.6, label=y == 1 ? "SPECFEM3D 0.5 km elements (reference)" : nothing)
            for (D, lab, c, ls) in runs
                lines!(ax, D["times"], y .- gain .* D["traces"][k].un; color=c, linestyle=ls, label=y == 1 ? lab : nothing)
            end
        end
        xlims!(ax, 0, tmax)
        j == 1 && Legend(fig[3, 1:2], ax; orientation=:horizontal, tellwidth=false, nbanks=2)
        Label(fig[1, j, TopLeft()], "($('a' + j - 1))"; fontsize=FS + 1, font=:bold, padding=(0, 4, 2, 0), halign=:left)
        # one receiver: the one with the largest horizontal motion
        hmax(q) = (w = R["times"] .<= windowEnd(case, q); max(maximum(abs, R["traces"][q].u1[w]), maximum(abs, R["traces"][q].u2[w])))
        k = ks[argmax(hmax.(ks))]   # the receiver with the largest horizontal motion within the window
        te = windowEnd(case, k)
        ch = maximum(abs, R["traces"][k].u1) >= maximum(abs, R["traces"][k].u2) ? (:u1, "x") : (:u2, "y")
        comps = [ch, (:un, "n")]
        g = 0.42 / maximum(maximum(abs, getproperty(R["traces"][k], c)) for (c, _) in comps)
        tq = collect(runs[2][1]["times"])
        az = Axis(fig[2, j]; xlabel="time (s)", yreversed=true, yticks=(1:4, [latexstring("u_$(ch[2])"), L"u_n", latexstring("\\Delta u_$(ch[2]) \\times 10"), L"\Delta u_n \times 10"]),
            title="receiver $(split(k, "_")[2]) of the $(line) line", titlesize=FS, titlefont=:regular)
        te < tmax && poly!(az, Rect(te, 0.4, tmax - te, 4.2); color=(:gray, 0.15))
        tq = filter(<=(te), tq)
        for (m, (c, _)) in enumerate(comps)
            ur = getproperty(R["traces"][k], c)
            lines!(az, R["times"], m .- g .* ur; color=:black, linewidth=1.6)
            urq = interp(R["times"], ur, tq)
            hlines!(az, [2 + m]; color=:black, linewidth=0.4)
            for (D, lab, col, ls) in runs
                u = getproperty(D["traces"][k], c)
                lines!(az, D["times"], m .- g .* u; color=col, linestyle=ls)
                lines!(az, tq, (2 + m) .- 10g .* (interp(D["times"], u, tq) .- urq); color=col, linestyle=ls)
            end
        end
        xlims!(az, 0, tmax)
        Label(fig[2, j, TopLeft()], "($('c' + j - 1))"; fontsize=FS + 1, font=:bold, padding=(0, 4, 2, 0), halign=:left)
    end
    rowsize!(fig.layout, 2, Relative(0.42)); rowgap!(fig.layout, 6); colgap!(fig.layout, 8)
    tag = case == "flat3D" ? "" : "_$(case)"
    save(joinpath(HERE, "fig_waves3D$(tag).pdf"), fig; pt_per_unit=1)
    save(joinpath(HERE, "fig_waves3D$(tag).png"), fig; px_per_unit=600 / 72)
    println("saved fig_waves3D$(tag)")
end
