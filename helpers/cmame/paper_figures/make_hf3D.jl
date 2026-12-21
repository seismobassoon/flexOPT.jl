# helpers/cmame/paper_figures/make_hf3D.jl   (Claude-authored, 20 Dec 2026 evening)
# 3-D benchmark v2 (CMAME_3D_SET=hf: Ricker 1 Hz, σ = 375 m, source at 3 km depth, box ±12 km, 4 s; runs of
# helpers/cmame/runHF3D.sh): cost/error table (flat and Gaussian hill) and raw waveforms.
#   table_hf3D.tex; fig_hf3D_flat3D.pdf, fig_hf3D_hill3D.pdf
# Reference: SPECFEM3D with 0.5 km elements (8 MPI). Errors: mean relative L2 misfit over the receivers of a line,
# three components, window up to the first possible return from the absorbing layers of flexOPT (as cost3DAnalysis.jl).
ENV["CMAME_3D_SET"] = "hf"
import Pkg
const ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
Pkg.activate(ROOT)
using CairoMakie, Printf, JLD2, LaTeXStrings, Statistics
CairoMakie.activate!()
include(joinpath(ROOT, "dev", "cutCells", "geometryCases3D.jl"))
const HERE = @__DIR__
const CM = 72 / 2.54; const W2 = 17.5CM; const FS = 8
set_theme!(Theme(fontsize=FS, font="Helvetica",
    Axis=(xgridvisible=false, ygridvisible=false, xticklabelsize=FS, yticklabelsize=FS, xlabelsize=FS, ylabelsize=FS, spinewidth=0.6),
    Lines=(linewidth=0.9,), Legend=(framevisible=false, labelsize=FS, patchsize=(14, 6))))
const LOG = joinpath(ROOT, "helpers", "cmame", "outputs", "hf3D")
const REFS = joinpath(ROOT, "dev", "cutCells", "outputs", "references")
const SFD = joinpath(ROOT, "data", "specfem3d_benchmarks")
# reference: SPECFEM3D with 0.5 km elements. The 375 m elements are not used: their DT (0.00046875 s) is written
# rounded to 0.000469 in the Par_file while the source time function is sampled at the exact DT, a 0.05 % time
# stretch that shows as 0.4 % misfit; the 0.5 and 1 km elements (exact DT) agree to 0.05 %.
const REF_EL = 500

function windowEnd(case, key)
    g = case3DGrid(case); s = case3DSource(case)
    line, i = split(key, "_")
    r = case3DReceivers(case)[Symbol(line)][parse(Int, i)].r
    mirrors = [[2g.x[1] - r[1], r[2], r[3]], [2g.x[end] - r[1], r[2], r[3]],
               [r[1], 2g.y[1] - r[2], r[3]], [r[1], 2g.y[end] - r[2], r[3]], [r[1], r[2], 2g.z[1] - r[3]]]
    min(GC3.duration, minimum(sqrt(sum(abs2, m .- s)) for m in mirrors) / GC3.vp + gc3Delay() - 1 / gc3Frequency())
end
at(t, v, x) = (x < t[1] || x > t[end]) ? 0.0 : (k = clamp(searchsortedlast(t, x), 1, length(t) - 1);
    w = (x - t[k]) / (t[k+1] - t[k]); (1 - w) * v[k] + w * v[k+1])
function lineErrors(case, D, R)
    out = Dict{String,Float64}()
    for line in ("deep", "shallow")
        errs = Float64[]
        for ir in 1:9
            key = "$(line)_$(ir)"; tt = filter(<=(min(windowEnd(case, key), R["times"][end])), D["times"])
            num = 0.0; den = 0.0
            for c in (:u1, :u2, :un)
                r = [at(R["times"], getproperty(R["traces"][key], c), t) for t in tt]
                d = [at(D["times"], getproperty(D["traces"][key], c), t) for t in tt]
                num += sum(abs2, d .- r); den += sum(abs2, r)
            end
            push!(errs, sqrt(num / den))
        end
        out[line] = mean(errs)
    end
    out
end
sfTag(el, np) = "_el$(el)m" * (np > 1 ? "_np$(np)" : "") * "_hf"
sfRef(case, el, np) = (f = joinpath(REFS, "specfem3d_$(case)$(sfTag(el, np)).jld2"); isfile(f) ? load(f) : nothing)
function sfInfo(case, el, np)
    out = joinpath(SFD, "cutcells3d_$(case)$(sfTag(el, np))", "OUTPUT_FILES")
    rd(f) = isfile(joinpath(out, f)) ? read(joinpath(out, f), String) : ""
    num(s, r) = (m = match(r, s); m === nothing ? NaN : parse(Float64, m.captures[1]))
    loop = num(rd("output_solver.txt"), r"Total elapsed time in seconds =\s*([0-9.]+)")
    nstep = num(rd("output_solver.txt"), r"Total number of simulation steps \(NSTEP\)\s*=\s*([0-9]+)")
    npts = num(rd("output_meshfem3D.txt"), r"total number of points in entire mesh[^:]*:\s*([0-9]+)")
    mesh = num(rd("output_meshfem3D.txt"), r"Elapsed time for mesh generation and buffer creation in seconds =\s*([0-9.]+)") +
           num(rd("output_generate_databases.txt"), r"Elapsed time for mesh generation and buffer creation in seconds =\s*([0-9.]+)")
    (; loop, nstep, npts, mesh)
end
function fxRun(case, sch, dx, march)
    f = joinpath(LOG, "$(case)_$(sch)_dx$(dx)_$(march).log"); isfile(f) || return nothing
    s = read(f, String); m = match(r"-> (\S+run3D_[0-9a-f]+\.jld2)", s); m === nothing && return nothing
    d = load(m.captures[1]); d = haskey(d, "traces") ? d : first(values(d))
    r = match(r"([0-9]+)\s+maximum resident set size", s); u = match(r"\(([0-9.]+) M nodes, ([0-9.]+) M unknowns\)", s)
    (d=d, rss=r === nothing ? NaN : parse(Float64, r.captures[1]) / 1e9,
     prep=d["volumeTime"] + d["geometryTime"] + d["rowsTime"] + get(d, "mfSetupTime", 0.0) + get(d, "ghostTime", 0.0),
     march=d["marchTime"], steps=d["steps"], dof=u === nothing ? NaN : 1e6parse(Float64, u.captures[2]))
end

# ---------------- table ----------------
fmt(x) = !isfinite(x) ? "--" : x >= 10 ? @sprintf("%.0f", x) : @sprintf("%.1f", x)
pc(x) = !isfinite(x) ? "--" : x < 1e-4 ? "\$<0.01\$" : x < 0.01 ? @sprintf("%.2f", 100x) : @sprintf("%.1f", 100x)
grp(n) = isfinite(n) ? replace(string(round(Int, n)), r"(?<=\d)(?=(\d{3})+$)" => "\\,") : "--"
io = IOBuffer()
println(io, "% helpers/cmame/paper_figures/make_hf3D.jl (20 Dec 2026)")
println(io, raw"\begin{tabular}{llrrrrrrr}\toprule")
println(io, raw" & & & & \multicolumn{2}{c}{wall time (s)} & memory & \multicolumn{2}{c}{error (\%)}\\\cmidrule(lr){5-6}\cmidrule(lr){8-9}")
println(io, raw"code & resolution & unknowns & steps & constr. & march & (GB) & deep & shallow\\\midrule")
results = Dict{String,Any}()
for (case, name) in (("flat3D", "Flat free surface"), ("layer3D", "Flat free surface, 2.5 km low-velocity layer"), ("hill3D", "Gaussian hill"))
    R = sfRef(case, REF_EL, 8); R === nothing && continue
    println(io, "\\multicolumn{9}{l}{\\emph{$(name)}}\\\\")
    for (el, np) in ((1500, 1), (1000, 1), (500, 8))
        S = sfRef(case, el, np); S === nothing && continue
        inf = sfInfo(case, el, np)
        e = el == REF_EL ? nothing : lineErrors(case, S, R)
        lab = np > 1 ? "SPECFEM3D, 8 proc." : "SPECFEM3D, 1 core"
        println(io, "$lab & $(el/1000) km el. & $(grp(3inf.npts)) & $(fmt(inf.nstep)) & $(np > 1 ? "--" : fmt(inf.mesh)) & $(np > 1 ? "--" : fmt(inf.loop)) & -- & ",
            e === nothing ? "\\multicolumn{2}{c}{reference}" : "$(pc(e["deep"])) & $(pc(e["shallow"]))", "\\\\")
    end
    for (sch, dx, march) in (("OPT3", 500, "lumped"), ("OPT3", 375, "lumped"), ("OPT3", 250, "lumped"),
                             ("OPT5", 500, "lumped"), ("OPT5", 375, "lumped"),
                             ("OPT3", 500, "bicgstab"), ("OPT3", 375, "bicgstab"), ("OPT3", 250, "bicgstab"),
                             ("OPT5", 500, "bicgstab"), ("OPT5", 375, "bicgstab"))
        (case != "hill3D" && march == "bicgstab") && continue
        (case == "hill3D" && march == "lumped") && continue
        F = fxRun(case, sch, dx, march); F === nothing && continue
        e = lineErrors(case, F.d, R); results["$(case)_$(sch)_$(dx)"] = (F..., e=e)
        println(io, "flexOPT $sch, $(march == "lumped" ? "GPU" : "implicit") & \$\\Delta x=$(dx)\$ m & $(grp(F.dof)) & $(F.steps) & $(fmt(F.prep)) & $(fmt(F.march)) & $(fmt(F.rss)) & $(pc(e["deep"])) & $(pc(e["shallow"]))\\\\")
    end
    case != "hill3D" && println(io, raw"\midrule")
end
println(io, raw"\bottomrule\end{tabular}")
tab = String(take!(io)); write(joinpath(HERE, "table_hf3D.tex"), tab); println(tab)

# ---------------- waveforms ----------------
const GREEN = colorant"#009E73"; const BLUE = colorant"#0072B2"; const RED = colorant"#D55E00"
for case in ("flat3D", "layer3D", "hill3D")
    R = sfRef(case, REF_EL, 8); R === nothing && continue
    march = case == "hill3D" ? "bicgstab" : "lumped"
    cand = [(sfRef(case, 1000, 1), "SPECFEM3D 1 km elements", :gray60, :solid),
            (let F = fxRun(case, "OPT3", 375, march); F === nothing ? nothing : F.d end, "flexOPT OPT3, 375 m", GREEN, :solid),
            (let F = fxRun(case, "OPT3", 250, march); F === nothing ? nothing : F.d end, "flexOPT OPT3, 250 m", GREEN, :dash),
            (let F = fxRun(case, "OPT5", 500, march); F === nothing ? nothing : F.d end, "flexOPT OPT5, 500 m", BLUE, :solid),
            (let F = fxRun(case, "OPT5", 375, march); F === nothing ? nothing : F.d end, "flexOPT OPT5, 375 m", RED, :dash)]
    runs = filter(r -> r[1] !== nothing, cand)
    tmax = GC3.duration
    fig = Figure(size=(W2, 1.25W2))
    for (j, line) in enumerate(("deep", "shallow"))
        ks = ["$(line)_$(k)" for k in 1:9]
        for (row, comp, clab) in ((1, :un, "vertical"), (2, :u1, "horizontal (x)"))
            gain = 0.45 / maximum(maximum(abs, getproperty(R["traces"][k], comp)) for k in ks)
            ax = Axis(fig[row, j]; xlabel="time (s)", ylabel=j == 1 ? "receiver" : "", yreversed=true, yticks=1:9,
                title="$(clab) displacement, $(line) line ($(line == "deep" ? 2 : 1) km depth)", titlesize=FS, titlefont=:regular)
            for (y, k) in enumerate(ks)
                te = windowEnd(case, k)
                te < tmax && poly!(ax, Rect(te, y - 0.5, tmax - te, 1.0); color=(:gray, 0.15))
                lines!(ax, R["times"], y .- gain .* getproperty(R["traces"][k], comp); color=:black, linewidth=1.6,
                    label=y == 1 ? "SPECFEM3D 0.5 km elements (reference)" : nothing)
                for (D, lab, c, ls) in runs
                    lines!(ax, D["times"], y .- gain .* getproperty(D["traces"][k], comp); color=c, linestyle=ls, label=y == 1 ? lab : nothing)
                end
            end
            xlims!(ax, 0, tmax)
            (row, j) == (1, 1) && Legend(fig[3, 1:2], ax; orientation=:horizontal, tellwidth=false, nbanks=2)
            Label(fig[row, j, TopLeft()], "($('a' + 2(row - 1) + j - 1))"; fontsize=FS + 1, font=:bold, padding=(0, 4, 2, 0), halign=:left)
        end
    end
    rowgap!(fig.layout, 6); colgap!(fig.layout, 8)
    save(joinpath(HERE, "fig_hf3D_$(case).pdf"), fig; pt_per_unit=1)
    save(joinpath(HERE, "fig_hf3D_$(case).png"), fig; px_per_unit=600 / 72)
    println("saved fig_hf3D_$(case)")
end
