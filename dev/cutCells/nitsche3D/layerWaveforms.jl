# dev/cutCells/nitsche3D/layerWaveforms.jl (Claude, 21 Dec 2026): raw traces of the 3-D layer against SPECFEM3D 0.5 km -> outputs/nitsche3D/layer_waveforms_500_375.png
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

case = "layer3D"; R = sfRef(case, REF_EL, 8); const VS = 2771.0                      # S velocity of the layer (m/s)
have(f) = isfile(joinpath(LOG, f)) ? rdlog(f) : nothing
curves(dx, nit5) = [("OPT3, harmonic average", have("layer3D_OPT3_dx$(dx)_lumped.log"), GREEN, :solid),
    ("OPT5, harmonic average", have("layer3D_OPT5_dx$(dx)_lumped.log"), RED, :solid), ("OPT5, Nitsche", have(nit5), BLUE, :dash)]
grids = [(500, curves(500, "nitsche_layer3D_OPT5_500_implicit.log")), (375, curves(375, "nitsche_layer3D_OPT5_375_implicit.log"))]
function misfit(D, line)
    100mean(map(1:9) do i
        k = "$(line)_$i"; tt = filter(<=(min(windowEnd(case, k), R["times"][end])), D["times"]); cs = (:u1, :u2, :un)
        r(c) = [at(R["times"], getproperty(R["traces"][k], c), t) for t in tt]; d(c) = [at(D["times"], getproperty(D["traces"][k], c), t) for t in tt]
        sqrt(sum(sum(abs2, r(c) .- d(c)) for c in cs) / sum(sum(abs2, r(c)) for c in cs))
    end)
end
fig = Figure(size=(1.25W2, 2.15W2)); ax1 = nothing
for (j, (dx, cs)) in enumerate(grids)
    Label(fig[1, j], "Δx = $dx m: $(@sprintf("%.1f", VS / dx)) points per S wavelength in the layer at 1 Hz, $(@sprintf("%.1f", VS / 2 / dx)) at 2 Hz"; fontsize=FS, font=:bold, tellwidth=false)
    for (r, (line, depth, comp, clab)) in enumerate((("deep", 4, :un, "vertical"), ("shallow", 1, :un, "vertical"), ("deep", 4, :u1, "horizontal"), ("shallow", 1, :u1, "horizontal")))
        ks = ["$(line)_$k" for k in 1:9]; gain = 0.95 / maximum(maximum(abs, getproperty(R["traces"][k], comp)) for k in ks)
        ax = Axis(fig[r+1, j]; xlabel=r == 4 ? "time (s)" : "", ylabel=j == 1 ? "offset (km)" : "", yticks=3:9, title="$clab, $depth km depth", titlesize=FS, titlefont=:regular)
        global ax1 = ax1 === nothing ? ax : ax1
        for (X, k) in zip(OFF, ks)
            te = windowEnd(case, k); draw(D; kw...) = (m = D["times"] .<= te; lines!(ax, D["times"][m], X .+ gain .* getproperty(D["traces"][k], comp)[m]; kw...))
            draw(R; color=:black, linewidth=2.2, label=k == ks[1] ? "SPECFEM3D, 0.5 km elements" : nothing)
            for (lab, D, c, ls) in cs; D === nothing || draw(D; color=c, linestyle=ls, linewidth=0.9, label=k == ks[1] ? lab : nothing); end
        end
        xlims!(ax, 0.5, 5.0); ylims!(ax, 1.9, 10.5)
    end
    for (lab, D, _, _) in cs; println("$dx m  ", rpad(lab, 26), D === nothing ? "no run" : @sprintf("4 km %.1f %%   1 km %.1f %%", misfit(D, "deep"), misfit(D, "shallow"))); end
end
Legend(fig[6, 1:2], ax1; orientation=:horizontal, tellwidth=false, nbanks=2)
mkpath(joinpath(ROOT, "dev/cutCells/outputs/nitsche3D")); save(joinpath(ROOT, "dev/cutCells/outputs/nitsche3D/layer_waveforms_500_375.png"), fig; px_per_unit=300 / 72); println("saved")
