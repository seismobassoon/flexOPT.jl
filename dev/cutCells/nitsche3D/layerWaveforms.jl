# dev/cutCells/nitsche3D/layerWaveforms.jl (Claude, 21 Dec 2026): raw traces of the 3-D layer against SPECFEM3D 0.5 km -> outputs/nitsche3D/layer_waveforms.png
# helpers/cmame/paper_figures/make_ph3D.jl   (Claude-authored, 20 Dec 2026 evening)
# 3-D benchmark with separated phases (CMAME_3D_SET=ph: Ricker 1 Hz, σ = 375 m, force at 45° at 3 km depth, nine
# receivers at offsets 3-9 km, 5 s; runs of helpers/cmame/runPh3D.sh): cost/error table and raw record sections with
# ray-theoretical times. table_ph3D.tex; fig_ph3D_{flat3D,layer3D,hill3D}.pdf
# Errors: mean relative L2 misfit over the receivers of a line, three components, window up to the first possible
# return from the absorbing layers of flexOPT (as make_hf3D.jl). Reference: SPECFEM3D, 0.5 km elements.
ENV["CMAME_3D_SET"] = "ph"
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
const LOG = joinpath(ROOT, "helpers", "cmame", "outputs", "ph3D")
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
sfTag(el, np) = "_el$(el)m" * (np > 1 ? "_np$(np)" : "") * "_ph"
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

# ---------------- record sections ----------------
const GREEN = colorant"#009E73"; const BLUE = colorant"#0072B2"; const RED = colorant"#D55E00"
const OFF = GC3.lineOffsets ./ 1e3; const ZS = GC3.sourceDepth / 1e3
# travel times (s, + delay of the Ricker peak) of the rays drawn on the sections; X offset, zr receiver depth (km).
# flat: direct, surface-reflected, Rayleigh; layer: direct rays through the interface (Fermat); hill: direct.
golden(f, a, b) = (g = (sqrt(5) - 1) / 2; for _ in 1:80; c = b - g * (b - a); d = a + g * (b - a); f(c) < f(d) ? (b = d) : (a = c); end; f((a + b) / 2))
function phases(case, X, zr)
    vp, vs = GC3.vp / 1e3, GC3.vs / 1e3
    if case == "layer3D" && zr < GL3.depth / 1e3
        h = GL3.depth / 1e3
        dir(a, b) = golden(x -> hypot(x, ZS - h) / a + hypot(X - x, h - zr) / b, 0.0, X)
        return ["P" => dir(vp, GL3.vp / 1e3), "S" => dir(vs, GL3.vs / 1e3)]
    end
    out = ["P" => hypot(X, ZS - zr) / vp, "S" => hypot(X, ZS - zr) / vs]
    case == "flat3D" && zr > ZS && append!(out, ["pP" => hypot(X, ZS + zr) / vp, "sS" => hypot(X, ZS + zr) / vs])
    case == "flat3D" && zr < ZS && push!(out, "R" => X / (0.919 * vs))
    out
end

rdlog(f) = (m = match(r"-> (\S+run3D_[0-9a-f]+\.jld2)", read(joinpath(LOG, f), String)); m === nothing ? nothing : (d = load(m[1]); haskey(d, "traces") ? d : first(values(d))))
case = "layer3D"; R = sfRef(case, REF_EL, 8)
runs = filter(r -> r[1] !== nothing, [(rdlog("layer3D_OPT3_dx500_lumped.log"), "OPT3 500 m", GREEN, :solid), (rdlog("layer3D_OPT5_dx500_lumped.log"), "OPT5 500 m, harmonic average", BLUE, :solid),
    (rdlog("nitsche_layer3D_OPT5_500_implicit.log"), "OPT5 500 m, Nitsche", colorant"#CC79A7", :dash), (rdlog("layer3D_OPT5_dx375_lumped.log"), "OPT5 375 m, harmonic average", RED, :solid)])
# error per receiver
for (D, lab, _, _) in runs, line in ("deep", "shallow")
    v = [(k = "$(line)_$i"; tt = filter(<=(min(windowEnd(case, k), R["times"][end])), D["times"]);
        sqrt(sum(sum(abs2, [at(R["times"], getproperty(R["traces"][k], c), t) - at(D["times"], getproperty(D["traces"][k], c), t) for t in tt]) for c in (:u1, :u2, :un)) /
             sum(sum(abs2, [at(R["times"], getproperty(R["traces"][k], c), t) for t in tt]) for c in (:u1, :u2, :un)))) for i in 1:9]
    println(rpad(lab, 32), rpad(line, 8), join([@sprintf("%5.1f", 100x) for x in v], " "), "  mean ", @sprintf("%.1f", 100mean(v)))
    # best time shift (diagnosis only, not used in the errors): phase error at the last receiver
    k = "$(line)_9"; tt = filter(<=(min(windowEnd(case, k), R["times"][end]) - 0.1), D["times"]); mis(s) = sum(sum(abs2, [at(R["times"], getproperty(R["traces"][k], c), t) - at(D["times"], getproperty(D["traces"][k], c), t + s) for t in tt]) for c in (:u1, :u2, :un))
    ss = -0.1:0.002:0.1; s = ss[argmin(mis.(ss))]; println("      best shift at 9 km: ", round(1000s), " ms, misfit left ", @sprintf("%.1f %%", 100sqrt(mis(s) / mis(NaN === 0 ? 0 : 0.0)) * v[9]))
end
fig = Figure(size=(W2, 1.45W2)); firstAx = nothing
for (j, (line, zr)) in enumerate((("deep", 4.0), ("shallow", 1.0))), (row, comp, clab) in ((1, :un, "vertical"), (2, :u1, "horizontal"))
    ks = ["$(line)_$(k)" for k in 1:9]; gain = 0.95 / maximum(maximum(abs, getproperty(R["traces"][k], comp)) for k in ks)
    ax = Axis(fig[row, j]; xlabel="time (s)", ylabel=j == 1 ? "offset (km)" : "", yticks=3:9, title="$(clab), receivers at $(round(Int, zr)) km depth", titlesize=FS, titlefont=:regular)
    global firstAx = firstAx === nothing ? ax : firstAx
    for (X, k) in zip(OFF, ks)
        te = windowEnd(case, k); y(D) = X .+ gain .* getproperty(D["traces"][k], comp); tp(D) = D["times"] .<= te
        lines!(ax, R["times"][tp(R)], y(R)[tp(R)]; color=:black, linewidth=2.0, label=k == ks[1] ? "SPECFEM3D 0.5 km (reference)" : nothing)
        for (D, lab, c, ls) in runs; lines!(ax, D["times"][tp(D)], y(D)[tp(D)]; color=c, linestyle=ls, linewidth=0.9, label=k == ks[1] ? lab : nothing); end
    end
    xlims!(ax, 0.5, 5.0); ylims!(ax, 1.9, 10.5)
end
for (j, line) in enumerate(("deep", "shallow"))
    k = "$(line)_9"; ax = Axis(fig[3, j]; xlabel="time (s)", ylabel=j == 1 ? "displacement (m)" : "", title="vertical, offset 9 km (raw)", titlesize=FS, titlefont=:regular); te = windowEnd(case, k); tp(D) = D["times"] .<= te
    lines!(ax, R["times"][tp(R)], R["traces"][k].un[tp(R)]; color=:black, linewidth=2.2)
    for (D, lab, c, ls) in runs; lines!(ax, D["times"][tp(D)], D["traces"][k].un[tp(D)]; color=c, linestyle=ls, linewidth=1.1); end
    xlims!(ax, 1.5, 5.0)
end
Legend(fig[4, 1:2], firstAx; orientation=:horizontal, tellwidth=false, nbanks=2)
mkpath(joinpath(ROOT, "dev/cutCells/outputs/nitsche3D")); save(joinpath(ROOT, "dev/cutCells/outputs/nitsche3D/layer_waveforms.png"), fig; px_per_unit=300 / 72); println("saved")
